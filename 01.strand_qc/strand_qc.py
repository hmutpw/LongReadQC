#!/usr/bin/env python3
"""strand_qc.py - are the reads of a long-read RNA BAM in transcript (sense) orientation?

Many long-read RNA pipelines take a read's transcript strand from its alignment (SAM FLAG 0x10). That is right only when every read was
in RNA (sense) orientation when it went into the aligner: PacBio FLNC after lima / isoseq refine, ONT direct RNA, or ONT cDNA after primer
orientation (e.g. pychopper). strand_qc counts, for each BAM, how many primary alignments agree with that assumption. It needs no annotation.

Principle. SAM stores SEQ on the genome forward strand, so two features of an alignment show the GENE strand whatever the read
orientation was, while FLAG 0x10 shows how the read was written relative to the genome:
  motif  splice motif of each intron (CIGAR N > --min-intron), read on the genome forward strand:
         GT-AG, GC-AG, AT-AC -> gene on '+';  CT-AC, CT-GC, GT-AT (their reverse complements) -> gene on '-'.
  tail   untrimmed poly(A) left in a soft clip: an A-run in the RIGHT soft clip -> gene on '+'; a T-run in the LEFT soft clip -> gene on '-'.
  ts     minimap2's ts:A tag, used only when the BAM's @PG line shows minimap2 searched both strands (-u b; the default of the splice
         presets). With -u f minimap2 only tries the read strand and ts is always '+', so it carries no information and is ignored.
Read strand implied by the alignment = '-' if FLAG 0x10 is set, else '+'.
  consistent  implied strand == gene strand  (the read was in sense orientation)
  reversed    implied strand != gene strand  (the read was written antisense)
Combined vote per read: tail if decisive, else ts, else motif. The tail goes first because with minimap2 -u f the aligner places the
junctions of a reverse-complemented noisy read on motifs that fit the read strand, which biases the motif vote towards 'consistent'
(positive control: 50% reversed ONT direct RNA reads gave 0.28 motif-first, 0.42 tail-first). A read with no evidence is counted as
'none', never guessed.
Optional --gtf adds an annotation vote (the RSeQC infer_experiment idea). It is a cross-check only: real antisense transcription counts as
'reversed' there.

Verdict per BAM (per mate for paired-end data), from s = reversed / (consistent + reversed) of the combined vote (defaults 0.02 / 0.30):
  unknown     fewer than --min-votes decisive reads
  pass        s <= --pass-max                         reads are in sense orientation
  antisense   s >= 1 - --pass-max                     (almost) every read is reverse-complemented
  unoriented  --unoriented-min <= s <= 1 - --unoriented-min   orientation is random (an unoriented library sits near 0.5)
  mixed       anything else, e.g. part of the library unoriented
The BAM is only read; no read is filtered or changed.
"""
import argparse, bisect, collections, gzip, math, os, re, shlex, sys, time, zlib
from concurrent.futures import ProcessPoolExecutor

import pysam

__version__ = "1.1.0"

PLUS_MOTIFS = frozenset(("GT-AG", "GC-AG", "AT-AC"))
MINUS_MOTIFS = frozenset(("CT-AC", "CT-GC", "GT-AT"))
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
VOTES = ("consistent", "reversed", "conflict", "none")
METHODS = ("motif", "ts", "tail", "combined", "annotation")
PAIRS = (("motif", "tail"), ("motif", "ts"), ("ts", "tail"), ("combined", "annotation"))
SKIP_FLAGS = 0x4 | 0x100 | 0x800          # unmapped, secondary, supplementary
CHUNK_BP = 10_000_000
SHARE_POSITIONS, SHARE_PER_POSITION = 40, 500   # probes that estimate the primary share of the index counts (for --max-reads)
LIBRARY = {                              # verdict -> (library column, explanation printed with it)
    "pass": ("forward", "forward-stranded (+): reads are in RNA (sense) orientation, as strand-aware tools assume. Nothing to do."),
    "antisense": ("reverse", "reverse-stranded (-): (almost) every read is the reverse complement of its RNA. Reverse-complement the reads "
                             "and re-align, or tell strand-aware tools the library is reverse-stranded."),
    "unoriented": ("unoriented", "not oriented: about half of the reads are reverse-complemented at random. Orient the reads before "
                                 "alignment (ONT cDNA: pychopper or dorado primer trimming; PacBio: FLNC from lima + isoseq refine, not "
                                 "CCS reads) and re-align. Transcript strands from this BAM are not reliable."),
    "mixed": ("mixed", "partly oriented: more reads are reverse-complemented than in a correctly oriented library. Find the cause (e.g. "
                       "one run, barcode or file not oriented) before strand-aware analysis."),
    "unknown": ("unknown", "not enough evidence (spliced reads or untrimmed poly(A) tails) for a verdict."),
}


# ----------------------------------------------------------------------------------------------------------------------------- evidence
def polya_len(clip, start_max, penalty, need):
    """Tail length as LIRATE extract tail_len: the best-scoring A run (A +1, other base `penalty`, maximum-score segment) that starts
    within the first start_max bases of the clip (read from the alignment outward, A-orientation); value = bases from the clip point to
    the last A of that run; 0 = none. Only 'value >= need' is used, so the scan stops as soon as that is certain.
    Why this is exact:
    - A start right after an A is skipped. Its running score is the previous start's minus 1 at every base, so it can never set a new,
      strictly higher maximum.
    - best_end never decreases. A later start st2 can beat the best score of an earlier start st1 only at a position at or beyond
      st1's best end (if st1's scan was still positive at st2, every earlier position of st2 scores less than st1 did there; if it had
      stopped, its best end lies before st2). So once best_end >= need, the final value is >= need."""
    best_sc, best_end = 0, 0
    n = len(clip)
    for st in range(min(start_max, n)):
        if clip[st] != "A" or (st > 0 and clip[st - 1] == "A"):
            continue
        sc = 0
        for i in range(st, n):
            sc += 1 if clip[i] == "A" else penalty
            if sc <= 0:
                break
            if sc > best_sc:
                best_sc, best_end = sc, i + 1
                if best_end >= need:
                    return best_end
    return best_end


def vote(n_cons, n_rev):
    if n_cons > n_rev:
        return "consistent"
    if n_rev > n_cons:
        return "reversed"
    return "conflict" if n_cons else "none"


MM2_ARG_OPTS = set("wkKtrfvgGIdTsxpMnzABOEmNuRFCoeUJjb")     # minimap2 short options that take a value (getopt string of 2.2x)


def minimap2_options(cl):
    """(-u value, -x value) from a minimap2 command line, parsed like getopt: bundled flags (-ax splice, -axsplice, -auf, -ub)."""
    try:
        tok = shlex.split(cl)
    except ValueError:
        tok = cl.split()
    got = {}
    i = 1
    while i < len(tok):
        t = tok[i]
        if t == "--":
            break
        if t.startswith("-") and not t.startswith("--") and len(t) > 1:
            j = 1
            while j < len(t):
                ch = t[j]
                if ch in MM2_ARG_OPTS:
                    if j + 1 < len(t):
                        val = t[j + 1:]
                    elif i + 1 < len(tok):
                        i += 1
                        val = tok[i]
                    else:
                        val = ""
                    got[ch] = val
                    break
                j += 1
        i += 1
    return got.get("u"), got.get("x")


def minimap2_strand_search(header):
    """'b' when every minimap2 @PG line shows both strands were searched for splice motifs (so ts:A is informative); otherwise the first
    other mode ('f' / 'r', or 'n' = not a splice run / not stated); None when there is no minimap2 @PG line. The splice presets imply
    -u b unless -u is given."""
    modes = []
    for pg in header.to_dict().get("PG", []):
        if pg.get("PN") != "minimap2" and not str(pg.get("ID", "")).startswith("minimap2"):
            continue
        u, x = minimap2_options(pg.get("CL", ""))
        mode = u[:1] if u else None
        if mode is None and x and x.startswith("splice"):
            mode = "b"
        modes.append(mode or "n")
    if not modes:
        return None
    return "b" if all(m == "b" for m in modes) else next(m for m in modes if m != "b")


# ----------------------------------------------------------------------------------------------------------------------------- GTF
def load_gtf_exons(gtf, keep):
    """contig -> strand -> (starts, ends) of merged exon intervals (0-based half-open). GTF or GFF3 (column 3 'exon')."""
    raw = collections.defaultdict(list)
    op = gzip.open if gtf.endswith(".gz") else open
    with op(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if len(p) < 8 or p[2] != "exon" or p[6] not in ("+", "-") or not keep(p[0]):
                continue
            raw[(p[0], p[6])].append((int(p[3]) - 1, int(p[4])))
    out = collections.defaultdict(dict)
    for (c, s), iv in raw.items():
        iv.sort()
        st, en = [], []
        for a, b in iv:
            if st and a <= en[-1]:
                en[-1] = max(en[-1], b)
            else:
                st.append(a); en.append(b)
        out[c][s] = (st, en)
    return out


def slice_exons(ex, a):
    """merged intervals of one contig that end after a. A unit only examines reads that start at or after its start a, and every block
    of such a read lies at or after a, however far the read reaches (exact for any intron length). A contig without exons gives {}."""
    out = {}
    for s, (st, en) in (ex or {}).items():
        lo = bisect.bisect_right(en, a)
        out[s] = (st[lo:], en[lo:])
    return out


def overlaps(iv, blocks):
    if not iv:
        return False
    st, en = iv
    for a, b in blocks:
        i = bisect.bisect_right(st, b - 1) - 1
        if i >= 0 and en[i] > a:
            return True
    return False


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


# ----------------------------------------------------------------------------------------------------------------------------- worker
def scan_unit(job):
    """One work unit = one BAM x (contig, start, end) region, or the whole BAM when it has no index (region None).
    A read belongs to the unit whose region contains its alignment start, so no read is counted twice."""
    (k_bam, bam_path, unit_id, region, frac, a, exons, use_ts, per_read_path) = job
    spike = re.compile(a.spikein_regex) if a.spikein_regex else None
    inc, exc = re.compile(a.contig_regex), re.compile(a.exclude_regex)
    bam = pysam.AlignmentFile(bam_path, reference_filename=a.genome)
    fa = pysam.FastaFile(a.genome)
    cnt = collections.Counter()           # (group, mate, method, vote)
    pair = collections.Counter()          # (group, mate, pair, 'both' | 'agree')
    junc = collections.Counter()          # (group, mate, class)
    other = collections.Counter()
    pr = gzip.open(per_read_path, "wt", compresslevel=1) if per_read_path else None
    motif_cache = {}
    keep_cache = {}
    cur_contig = None
    if region is None:
        it = bam.fetch(until_eof=True)
        lo = hi = None
    else:
        c0, lo, hi = region
        it = bam.fetch(c0, lo, hi)
    poly_need, smax, pen = a.tail_min, a.polya_start_max, a.polya_penalty
    for r in it:
        fl = r.flag
        if fl & SKIP_FLAGS:
            continue
        if region is not None and r.reference_start < lo:     # counted by the unit holding its start
            continue
        c = r.reference_name
        if region is None:
            ok = keep_cache.get(c)
            if ok is None:
                ok = keep_cache[c] = bool(inc.search(c)) and not exc.search(c)
            if not ok:
                continue
        if fl & 0x200 and not a.keep_qcfail:
            other["skipped_qcfail"] += 1
            continue
        if fl & 0x400 and not a.keep_duplicates:
            other["skipped_duplicate"] += 1
            continue
        if r.mapping_quality < a.min_mapq:
            other["skipped_mapq"] += 1
            continue
        other["primary_seen"] += 1
        if frac < 1.0 and (zlib.crc32(r.query_name.encode()) / 4294967296.0) >= frac:
            continue
        other["primary_examined"] += 1
        if c != cur_contig:
            cur_contig, motif_cache = c, {}
        grp = "spikein" if spike is not None and spike.search(c) else "genome"
        mate = ("mate1" if fl & 0x40 else "mate2") if fl & 0x1 else "single"
        s = "-" if fl & 0x10 else "+"
        cig = r.cigartuples
        # motif
        npl = nmi = noth = 0
        pos = r.reference_start
        for op, L in cig:
            if op == 3 and L > a.min_intron:
                key = (pos, L)
                m = motif_cache.get(key)
                if m is None:
                    m = (fa.fetch(c, pos, pos + 2) + "-" + fa.fetch(c, pos + L - 2, pos + L)).upper()
                    motif_cache[key] = m
                if m in PLUS_MOTIFS:
                    npl += 1
                elif m in MINUS_MOTIFS:
                    nmi += 1
                else:
                    noth += 1
            if op in (0, 2, 3, 7, 8):
                pos += L
        mv = vote(npl, nmi) if s == "+" else vote(nmi, npl)
        junc[(grp, mate, "canonical_same_as_implied")] += npl if s == "+" else nmi
        junc[(grp, mate, "canonical_opposite_to_implied")] += nmi if s == "+" else npl
        junc[(grp, mate, "non_canonical")] += noth
        # ts
        if use_ts:
            try:
                t = r.get_tag("ts")
                tv = "consistent" if t == "+" else ("reversed" if t == "-" else "none")
            except KeyError:
                tv = "none"
        else:
            tv = "na"
        # tail: only soft clips at the very ends (a hard clip outside them means the read end is not in SEQ)
        q = r.query_sequence
        lt = ra = False
        if q:
            if cig[0][0] == 4:
                L = cig[0][1]
                lt = polya_len(q[:L][::-1].upper().translate(COMP), smax, pen, poly_need) >= poly_need
            if cig[-1][0] == 4:
                L = cig[-1][1]
                ra = polya_len(q[len(q) - L:].upper(), smax, pen, poly_need) >= poly_need
        else:
            other["no_seq"] += 1
        if ra and lt:
            av_t = "conflict"
        elif ra or lt:
            av_t = "consistent" if ("+" if ra else "-") == s else "reversed"
        else:
            av_t = "none"
        # combined: tail > ts > motif (O5; see the module docstring)
        dec = [v for v in (av_t, tv, mv) if v in ("consistent", "reversed")]
        cv = dec[0] if dec else ("conflict" if "conflict" in (av_t, tv, mv) else "none")
        # annotation
        if exons is not None:
            ex = exons.get(c) if region is None else exons
            if ex is None:
                gv = "none"
            else:
                bl = r.get_blocks()
                op_, om_ = overlaps(ex.get("+"), bl), overlaps(ex.get("-"), bl)
                gv = "conflict" if (op_ and om_) else (("consistent" if ("+" if op_ else "-") == s else "reversed") if (op_ or om_) else "none")
        else:
            gv = "na"
        v = {"motif": mv, "ts": tv, "tail": av_t, "combined": cv, "annotation": gv}
        for g in ("all", grp):
            for m, x in v.items():
                if x != "na":
                    cnt[(g, mate, m, x)] += 1
            for p1, p2 in PAIRS:
                if v[p1] in ("consistent", "reversed") and v[p2] in ("consistent", "reversed"):
                    pair[(g, mate, f"{p1}~{p2}", "both")] += 1
                    pair[(g, mate, f"{p1}~{p2}", "agree")] += int(v[p1] == v[p2])
        if pr:
            pr.write(f"{r.query_name}\t{c}\t{r.reference_start}\t{fl}\t{grp}\t{mate}\t{mv}\t{tv}\t{av_t}\t{cv}\t{gv}\t{npl}\t{nmi}\t{noth}"
                     f"\t{int(lt)}\t{int(ra)}\n")
    if pr:
        pr.close()
    bam.close(); fa.close()
    return k_bam, unit_id, cnt, pair, junc, other


# ----------------------------------------------------------------------------------------------------------------------------- main
def fatal(msg):
    sys.stderr.write(f"strand_qc FATAL: {msg}\n")
    sys.exit(2)


def primary_share(bam, st, contigs, hdr_len, a):
    """share of the mapped records (what the index counts: secondary and supplementary included) that are primary alignments this run
    would examine (QC-fail / duplicate / MAPQ filters applied). SHARE_POSITIONS probe positions are given to the contigs in proportion to
    their mapped counts (a contig whose share rounds to 0 gets none) and spread evenly along each contig; each probe reads up to
    SHARE_PER_POSITION records starting at its position and before the next one (no record is counted twice). The probes of a contig
    give two estimates of the contig's share: pooled (examinable records / records over all its probes; under-weights dense loci, so it
    tends to under-estimate) and density-weighted (each probe weighted by its local record density, records / bases it covered; tends to
    over-estimate). Each estimate is averaged over the contigs weighted by their mapped counts, and the share returned is the geometric
    mean of the two (test 228 runs 2-3 on 14 BAMs, estimate / true count: pooled 0.78-1.11, density 0.93-1.60, geometric mean 0.88-1.26).
    A single region (e.g. the pseudo-autosomal start of chrX, full of secondary alignments) cannot dominate.
    Returns (share, records probed, positions probed)."""
    tot = sum(st[c] for c in contigs)
    alloc = {c: int(round(SHARE_POSITIONS * st[c] / tot)) for c in contigs}
    if not any(alloc.values()):
        alloc[max(contigs, key=lambda c: st[c])] = 1
    wsum = wshare = wpool = 0.0
    seen_all = npos = 0
    for c, n in alloc.items():
        if n == 0:
            continue
        L = hdr_len[c]
        starts = [int((j + 0.5) * L / n) for j in range(n)] if n > 1 else [0]
        dens = dens_ok = 0.0                        # sum over probes of records / span and examinable records / span
        seen = seen_ok = 0                          # pooled records and examinable records over the contig's probes
        for j, lo in enumerate(starts):
            hi = starts[j + 1] if j + 1 < len(starts) else L
            k = ok = 0
            last = lo
            npos += 1
            for r in bam.fetch(c, lo, hi):
                if r.reference_start < lo:
                    continue
                fl = r.flag
                if fl & 0x4:
                    continue
                k += 1
                last = r.reference_start
                if not (fl & 0x900) and (a.keep_qcfail or not fl & 0x200) and (a.keep_duplicates or not fl & 0x400) \
                        and r.mapping_quality >= a.min_mapq:
                    ok += 1
                if k >= SHARE_PER_POSITION:
                    break
            if k:
                span = (last - lo + 1) if k >= SHARE_PER_POSITION else (hi - lo)     # bases the probe's records stand for
                dens += k / span; dens_ok += ok / span
                seen += k; seen_ok += ok
        seen_all += seen
        if dens > 0:
            wsum += st[c]; wshare += st[c] * dens_ok / dens; wpool += st[c] * seen_ok / seen
    return (math.sqrt((wshare / wsum) * (wpool / wsum)) if wsum else 0.0), seen_all, npos


def verdict_of(cons, rev, a):
    dec = cons + rev
    if dec < a.min_votes:
        return "unknown", float("nan"), dec
    s = rev / dec
    if s <= a.pass_max:
        return "pass", s, dec
    if s >= 1 - a.pass_max:
        return "antisense", s, dec
    if a.unoriented_min <= s <= 1 - a.unoriented_min:
        return "unoriented", s, dec
    return "mixed", s, dec


def main():
    ap = argparse.ArgumentParser(prog="strand_qc.py", description=__doc__.split("\n\n")[0],
                                 epilog=__doc__.split("\n\n", 1)[1], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bams", nargs="+", help="BAM or CRAM files (indexed recommended: enables region parallelism and sampling)")
    ap.add_argument("-g", "--genome", required=True, help="FASTA of the alignment reference, indexed (.fai); also the CRAM reference")
    ap.add_argument("-o", "--out", required=True, help="output prefix")
    ap.add_argument("--labels", default="", help="comma list of names, one per BAM (default: file names)")
    ap.add_argument("--gtf", default=None, help="optional GTF / GFF3 (.gz ok) for the annotation cross-check")
    ap.add_argument("--contig-regex", default=".", help="only contigs whose name matches (default: all)")
    ap.add_argument("--exclude-regex", default="^$", help="never contigs whose name matches")
    ap.add_argument("--spikein-regex", default=r"^(ERCC-|SIRV|chrIS|Sequin|R\d_\d)",
                    help="contigs reported as the group 'spikein' (empty string = none)")
    ap.add_argument("--max-reads", type=int, default=200000, help="sample about this many primary alignments per BAM (hash of the read name, "
                    "reproducible, independent of --threads); 0 = every read. Needs a BAM index; without one, and for CRAM, every read "
                    "is examined")
    ap.add_argument("--min-mapq", type=int, default=0, help="skip primary alignments below this MAPQ (default 0 = keep all)")
    ap.add_argument("--keep-duplicates", action="store_true", help="also count reads flagged as duplicates (0x400)")
    ap.add_argument("--keep-qcfail", action="store_true", help="also count reads flagged QC-fail (0x200)")
    ap.add_argument("--ts", choices=["auto", "on", "off"], default="auto",
                    help="use minimap2 ts:A: auto = only when @PG shows -u b (default); on = always; off = never")
    ap.add_argument("--min-intron", type=int, default=60, help="CIGAR N longer than this is an intron (default 60)")
    ap.add_argument("--tail-min", type=int, default=10, help="A-run length that counts as a poly(A) tail (default 10, >= 1)")
    ap.add_argument("--polya-start-max", type=int, default=6, help="the A-run must start within this many clip bases (default 6)")
    ap.add_argument("--polya-penalty", type=int, default=-3, help="score of a non-A base inside the A-run (default -3, < 0)")
    ap.add_argument("--min-votes", type=int, default=1000, help="fewer decisive reads -> verdict unknown (default 1000)")
    ap.add_argument("--pass-max", type=float, default=0.02, help="reversed share <= this -> pass; >= 1 - this -> antisense (default 0.02)")
    ap.add_argument("--unoriented-min", type=float, default=0.30, help="reversed share in [this, 1 - this] -> unoriented (default 0.30)")
    ap.add_argument("--fail-on", choices=["never", "unoriented", "mixed"], default="never",
                    help="exit code 3 when a BAM is unoriented / antisense ('unoriented') or also mixed ('mixed'); default never")
    ap.add_argument("--per-read", action="store_true", help="also write PREFIX.<label>.per_read.tsv.gz (one line per examined read)")
    ap.add_argument("-t", "--threads", type=int, default=1, help="worker processes (default 1)")
    ap.add_argument("--version", action="version", version=f"strand_qc {__version__}")
    a = ap.parse_args()

    t0 = time.time()
    if not (0 <= a.pass_max < a.unoriented_min <= 0.5):
        fatal("need 0 <= --pass-max < --unoriented-min <= 0.5")
    for name, val, lo in (("--max-reads", a.max_reads, 0), ("--min-mapq", a.min_mapq, 0), ("--min-intron", a.min_intron, 0),
                          ("--tail-min", a.tail_min, 1), ("--polya-start-max", a.polya_start_max, 1), ("--min-votes", a.min_votes, 1),
                          ("--threads", a.threads, 1)):
        if val < lo:
            fatal(f"{name} must be >= {lo} (got {val})")
    if a.polya_penalty >= 0:
        fatal(f"--polya-penalty must be < 0 (got {a.polya_penalty})")
    out_dir = os.path.dirname(a.out) or "."
    if not os.path.isdir(out_dir):
        fatal(f"output folder {out_dir} does not exist (-o {a.out}); create it first")
    if not os.access(out_dir, os.W_OK):
        fatal(f"output folder {out_dir} is not writable")
    if a.gtf and not os.path.isfile(a.gtf):
        fatal(f"--gtf {a.gtf} not found")
    labels = a.labels.split(",") if a.labels else [os.path.basename(b) for b in a.bams]
    if len(labels) != len(a.bams) or len(set(labels)) != len(labels):
        fatal("--labels must give one unique name per BAM (and file names must be unique when --labels is not given)")
    if any(re.search(r"[\s/]", x) for x in labels):
        fatal("labels must not contain white space or '/'")
    if not os.path.exists(a.genome + ".fai"):
        fatal(f"{a.genome}.fai not found: index the FASTA first (samtools faidx)")
    try:
        inc, exc = re.compile(a.contig_regex), re.compile(a.exclude_regex)
        if a.spikein_regex:
            re.compile(a.spikein_regex)
    except re.error as e:
        fatal(f"bad regular expression: {e}")
    keep = lambda c: bool(inc.search(c)) and not exc.search(c)
    try:
        fa = pysam.FastaFile(a.genome)
        fa_len = dict(zip(fa.references, fa.lengths))
        fa.close()
    except (OSError, ValueError) as e:
        fatal(f"cannot open the FASTA {a.genome}: {e} (a compressed FASTA must be bgzip-compressed, with .fai and .gzi)")
    try:
        exons = load_gtf_exons(a.gtf, keep) if a.gtf else None
    except (OSError, UnicodeDecodeError, ValueError) as e:
        fatal(f"cannot read --gtf {a.gtf}: {e}")
    if a.gtf and not exons:
        sys.stderr.write("strand_qc WARNING: no exon line of the GTF is on an examined contig; the annotation vote will be 'none'\n")

    jobs, meta, job_weight = [], [], []
    for k, (b, lab) in enumerate(zip(a.bams, labels)):
        if not os.path.exists(b):
            fatal(f"{b} not found")
        try:
            bam = pysam.AlignmentFile(b, reference_filename=a.genome)
        except (ValueError, OSError) as e:
            fatal(f"cannot open {b}: {e}")
        hdr_len = dict(zip(bam.references, bam.lengths))
        kept = [c for c in bam.references if keep(c)]
        if not kept:
            fatal(f"{lab}: no contig of the BAM header matches --contig-regex / --exclude-regex")
        missing = [c for c in kept if c not in fa_len]
        if missing:
            fatal(f"{lab}: {len(missing)} examined contig(s) are not in the FASTA (e.g. {missing[:3]}); wrong genome or naming "
                  "(chr1 vs 1)? Restrict with --contig-regex / --exclude-regex")
        badlen = [c for c in kept if fa_len[c] != hdr_len[c]]
        if badlen:
            fatal(f"{lab}: contig length differs between BAM header and FASTA for {badlen[:3]}; the FASTA is not the alignment reference")
        mm = minimap2_strand_search(bam.header)
        use_ts = a.ts == "on" or (a.ts == "auto" and mm == "b")
        indexed = bam.has_index()
        share, probed, npos = None, 0, 0
        if indexed:
            st = {s.contig: s.mapped for s in bam.get_index_statistics()}
            mapped = sum(st.get(c, 0) for c in kept)
            counted = mapped > 0 and not bam.is_cram          # CRAM indexes carry no read counts (all 0)
            if not counted:
                frac, mapped = 1.0, None
                if bam.is_cram and a.max_reads:
                    sys.stderr.write(f"strand_qc WARNING: {lab} is a CRAM: its index has no read counts, so every read is examined "
                                     "(--max-reads has no effect)\n")
            elif a.max_reads == 0:
                frac = 1.0
            else:
                share, probed, npos = primary_share(bam, st, [c for c in kept if st.get(c, 0)], hdr_len, a)
                est = mapped * share
                frac = 1.0 if est <= a.max_reads else a.max_reads / est
            units, weight = [], []
            for c in kept:
                if counted and st.get(c, 0) == 0:
                    continue
                for lo in range(0, hdr_len[c], CHUNK_BP):
                    hi = min(hdr_len[c], lo + CHUNK_BP)
                    units.append((c, lo, hi))
                    weight.append(st.get(c, 0) * (hi - lo) / hdr_len[c] if counted else hi - lo)
        else:
            frac, units, weight, mapped = 1.0, [None], [float("inf")], None
            sys.stderr.write(f"strand_qc WARNING: {lab} has no index: one worker reads the whole file and every read is examined\n")
        bam.close()
        meta.append(dict(label=lab, bam=b, frac=frac, mapped=mapped, share=share, probed=probed, npos=npos, indexed=indexed, minimap2_u=mm,
                         ts_used=use_ts, n_units=len(units)))
        for u, reg in enumerate(units):
            ex_u = slice_exons(exons.get(reg[0]), reg[1]) if (exons is not None and reg is not None) else exons
            prp = f"{a.out}.{lab}.per_read.part{u:05d}.tsv.gz" if a.per_read else None
            jobs.append((k, b, u, reg, frac, a, ex_u, use_ts, prp))
            job_weight.append(weight[u])

    res = collections.defaultdict(lambda: [collections.Counter() for _ in range(4)])
    order = sorted(range(len(jobs)), key=lambda i: -job_weight[i])       # largest units first; totals do not depend on the order
    with ProcessPoolExecutor(max_workers=a.threads) as ex:
        for k, u, cnt, pair, junc, other in ex.map(scan_unit, [jobs[i] for i in order], chunksize=1):
            for acc, x in zip(res[k], (cnt, pair, junc, other)):
                acc.update(x)
    if a.per_read:                      # gzip members concatenate into one valid .gz; parts are this run's own temporary files
        for k, m in enumerate(meta):
            dst = f"{a.out}.{m['label']}.per_read.tsv.gz"
            with open(dst, "wb") as o:
                o.write(gzip.compress(b"read_id\tcontig\tstart0\tflag\tgroup\tmate\tmotif\tts\ttail\tcombined\tannotation\t"
                                      b"n_junc_plus\tn_junc_minus\tn_junc_other\tleft_T_tail\tright_A_tail\n"))
                for j in jobs:
                    if j[0] == k:
                        with open(j[8], "rb") as f:
                            o.write(f.read())
                        os.remove(j[8])

    srows, vrows, failing = [], [], []
    print(f"strand_qc {__version__}: are the reads in transcript (sense) orientation?")
    print("consistent = the FLAG strand agrees with the gene strand the read itself shows; reversed = it does not")
    print("combined vote per read: tail if decisive, else ts:A (when used), else splice motif")
    print(f"verdict thresholds: min_votes {a.min_votes}, pass <= {a.pass_max}, unoriented in [{a.unoriented_min}, {1 - a.unoriented_min:g}], "
          f"antisense >= {1 - a.pass_max:g}\n")
    for k, m in enumerate(meta):
        cnt, pair, junc, other = res[k]
        lab = m["label"]
        print(f"== {lab}  ({m['bam']})")
        print(f"   primary alignments on examined contigs (after QC-fail / duplicate / MAPQ filters): {other['primary_seen']:,}; examined "
              f"{other['primary_examined']:,} (sampling fraction {m['frac']:.4g}); minimap2 strand search from @PG: {m['minimap2_u']}; "
              f"ts:A used: {m['ts_used']}")
        if m["share"] is not None:
            print(f"   sampling: {m['mapped']:,} mapped records in the index; {m['share']:.4f} of {m['probed']:,} records probed at {m['npos']} "
                  f"positions are examinable primary alignments -> about {m['mapped'] * m['share']:,.0f}")
        sk = {x: other[x] for x in ("skipped_qcfail", "skipped_duplicate", "skipped_mapq", "no_seq") if other[x]}
        if sk:
            print(f"   not examined / no SEQ: {sk}")
        mates = sorted({key[1] for key in cnt})
        if not mates:                    # S1: still one verdict line per BAM
            sys.stderr.write(f"strand_qc WARNING: {lab}: no primary alignment was examined (filters, contig selection or an empty BAM); "
                             "verdict unknown\n")
        for mate in mates or ["single"]:
            for g in ("all", "genome", "spikein"):
                rows = {mm_: {vv: cnt.get((g, mate, mm_, vv), 0) for vv in VOTES} for mm_ in METHODS}
                if not sum(rows["combined"].values()):
                    continue
                print(f"   [{g}{'' if mate == 'single' else ' ' + mate}]")
                for mm_ in METHODS:
                    n = rows[mm_]
                    tot = sum(n.values())
                    if tot == 0:
                        continue
                    dec = n["consistent"] + n["reversed"]
                    lo, hi = wilson(n["reversed"], dec)
                    sh = f"{n['reversed'] / dec:.4%} (95% CI {lo:.4%}-{hi:.4%})" if dec else "NA"
                    print(f"     {mm_:<10} reads {tot:>11,}  decisive {dec:>11,} ({dec / tot:6.1%})  consistent {n['consistent']:>11,}  "
                          f"reversed {n['reversed']:>9,}  conflict {n['conflict']:>8,}  reversed share {sh}")
                    srows.append([lab, g, mate, mm_, tot, n["consistent"], n["reversed"], n["conflict"], n["none"], dec,
                                  f"{n['reversed'] / dec:.6g}" if dec else "NA", f"{lo:.6g}" if dec else "NA", f"{hi:.6g}" if dec else "NA"])
                jt = sum(junc[(g, mate, x)] for x in ("canonical_same_as_implied", "canonical_opposite_to_implied", "non_canonical"))
                if jt:
                    print(f"     junctions {jt:,}: canonical on the implied strand {junc[(g, mate, 'canonical_same_as_implied')]:,}; "
                          f"canonical on the opposite strand {junc[(g, mate, 'canonical_opposite_to_implied')]:,}; "
                          f"non-canonical {junc[(g, mate, 'non_canonical')]:,}")
                for p1, p2 in PAIRS:
                    both = pair[(g, mate, f"{p1}~{p2}", "both")]
                    if both:
                        ag = pair[(g, mate, f"{p1}~{p2}", "agree")]
                        print(f"     agreement {p1} vs {p2}: {ag:,} of {both:,} reads with both decisive ({ag / both:.4%})")
            n = {vv: cnt.get(("all", mate, "combined", vv), 0) for vv in VOTES}
            vd, s, dec = verdict_of(n["consistent"], n["reversed"], a)
            lo, hi = wilson(n["reversed"], dec)
            tag = "" if mate == "single" else f" {mate}"
            print(f"   VERDICT {lab}{tag}: {vd}  (combined vote: reversed {n['reversed']:,} of {dec:,} decisive reads"
                  + (f" = {s:.4%}, 95% CI {lo:.4%}-{hi:.4%})" if dec else ")"))
            tot = sum(n.values())
            und = n["conflict"] + n["none"]
            fr = (lambda x: f"{x / tot:.6g}") if tot else (lambda x: "NA")
            lib, why = LIBRARY[vd]
            if tot:
                print(f"   fractions of the {tot:,} examined reads: sense {n['consistent'] / tot:.4f}, antisense {n['reversed'] / tot:.4f}, "
                      f"undetermined {und / tot:.4f} (no or conflicting evidence)")
            print(f"   LIBRARY ORIENTATION {lab}{tag}: {why}")
            vrows.append([lab, mate, vd, n["consistent"], n["reversed"], dec, f"{s:.6g}" if dec else "NA", other["primary_seen"],
                          other["primary_examined"], m["minimap2_u"], m["ts_used"], tot, fr(n["consistent"]), fr(n["reversed"]), fr(und),
                          lib])
            if (a.fail_on == "unoriented" and vd in ("unoriented", "antisense")) or \
               (a.fail_on == "mixed" and vd in ("mixed", "unoriented", "antisense")):
                failing.append(f"{lab}{tag}")
        print()
    with open(a.out + ".summary.tsv", "w") as o:
        o.write("label\tgroup\tmate\tmethod\treads\tconsistent\treversed\tconflict\tnone\tdecisive\treversed_share\tci95_lo\tci95_hi\n")
        for r in srows:
            o.write("\t".join(map(str, r)) + "\n")
    with open(a.out + ".verdict.tsv", "w") as o:
        o.write("label\tmate\tverdict\tconsistent\treversed\tdecisive\treversed_share\tprimary_seen\tprimary_examined\tminimap2_u\tts_used"
                "\treads\tsense_fraction\tantisense_fraction\tundetermined_fraction\tlibrary\n")
        for r in vrows:
            o.write("\t".join(map(str, r)) + "\n")
    print(f"written: {a.out}.summary.tsv, {a.out}.verdict.tsv" + (" and per-read tables" if a.per_read else "")
          + f"; {time.time() - t0:.1f} s")
    if failing:
        sys.stderr.write(f"strand_qc: --fail-on {a.fail_on}: {', '.join(failing)}\n")
        sys.exit(3)


if __name__ == "__main__":
    main()
