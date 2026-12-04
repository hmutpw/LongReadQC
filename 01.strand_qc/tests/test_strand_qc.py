#!/usr/bin/env python3
"""Synthetic tests for strand_qc.py (no pytest needed).

    python tests/test_strand_qc.py [path/to/strand_qc.py] [--keep] [-v]

Builds a tiny genome (plus one contig > 10 Mb to cross a work-unit boundary), BAM / CRAM files with pysam, runs strand_qc.py and checks
exact counts: every examined read's votes (per-read table) and every summary row. Exit code 0 = all checks passed, 1 = some failed.
Each failing check prints one line starting with FAIL. --keep leaves the temporary folder in place.

Expectations follow README.md (the contract) and are written per read by hand, not computed with the tool's own code.
Version 1.1.0 contract: combined vote = tail, else ts:A, else motif; pass <= 0.02, unoriented 0.30-0.70, antisense >= 0.98.
"""
import gzip, os, shutil, subprocess, sys, tempfile, zlib, random
import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
ARGS = [x for x in sys.argv[1:] if not x.startswith("-")]
TOOL = os.path.abspath(ARGS[0]) if ARGS else os.path.join(os.path.dirname(HERE), "strand_qc.py")
KEEP = "--keep" in sys.argv
VERBOSE = "-v" in sys.argv
PY = sys.executable

N_PASS, FAILS = 0, []


def check(cond, msg):
    global N_PASS
    if cond:
        N_PASS += 1
        if VERBOSE:
            print("ok   ", msg)
    else:
        FAILS.append(msg)
        print("FAIL ", msg)


def run(args, expect_rc=None, name=""):
    p = subprocess.run([PY, "-B", TOOL] + args, capture_output=True, text=True)
    if expect_rc is not None:
        check(p.returncode == expect_rc, f"{name}: exit code {p.returncode}, expected {expect_rc}"
              + (f" (stderr: {p.stderr.strip().splitlines()[-1] if p.stderr.strip() else ''})" if p.returncode != expect_rc else ""))
    return p


def read_tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        lines = f.read().splitlines()
    head = lines[0].split("\t")
    return head, [dict(zip(head, l.split("\t"))) for l in lines[1:]]


# ----------------------------------------------------------------------------------------------------------------------------- genome
def background(n, seed):
    """C/G only: no A or T, so no accidental A/T run, AG acceptor or GT donor can appear."""
    tab = bytes((67 if b & 1 else 71) for b in range(256))
    return bytearray(random.Random(seed).getrandbits(8 * n).to_bytes(n, "little").translate(tab))     # Python 3.8: no randbytes


CONTIG_LEN = {"chr1": 60000, "chr2": 5000, "ERCC-00002": 3000, "chrIS": 3000, "chrBig": 10_005_000}
SEQ = {c: background(n, i) for i, (c, n) in enumerate(CONTIG_LEN.items())}


def plant(contig, intron_start, L, motif):
    d, a = motif.split("-")
    s = SEQ[contig]
    assert L >= 4 and intron_start >= 0
    s[intron_start:intron_start + 2] = d.encode()
    s[intron_start + L - 2:intron_start + L] = a.encode()


def write_fasta(path, names=None, seqs=None):
    seqs = seqs or SEQ
    with open(path, "w") as o:
        for c in (names or seqs):
            o.write(f">{c}\n")
            s = seqs[c].decode()
            for i in range(0, len(s), 80):
                o.write(s[i:i + 80] + "\n")
    pysam.faidx(path)


# ----------------------------------------------------------------------------------------------------------------------------- GTF
EXONS = [("chr1", 500, 27000, "+"), ("chr1", 27000, 29000, "-"), ("chr1", 29000, 31000, "+"), ("chr1", 29000, 31000, "-"),
         ("chr1", 31170, 31230, "+"), ("ERCC-00002", 0, 3000, "+"), ("chrIS", 0, 3000, "+")]


def write_gtf(path, gff3=False):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt") as o:
        o.write("##gff-version 3\n" if gff3 else "# test\n")
        for i, (c, a, b, s) in enumerate(EXONS):
            o.write(f"{c}\ttest\tgene\t{a + 1}\t{b}\t.\t{s}\t.\t" + (f"ID=g{i}\n" if gff3 else f'gene_id "g{i}";\n'))
            attr = f"ID=e{i};Parent=t{i}" if gff3 else f'gene_id "g{i}"; transcript_id "t{i}";'
            o.write(f"{c}\ttest\texon\t{a + 1}\t{b}\t.\t{s}\t.\t{attr}\n")


def expect_annotation(contig, blocks, flag):
    plus = any(c == contig and s == "+" and a < be and b > bs for (c, a, b, s) in EXONS for (bs, be) in blocks)
    minus = any(c == contig and s == "-" and a < be and b > bs for (c, a, b, s) in EXONS for (bs, be) in blocks)
    if plus and minus:
        return "conflict"
    if not (plus or minus):
        return "none"
    gene = "+" if plus else "-"
    return "consistent" if gene == ("-" if flag & 0x10 else "+") else "reversed"


# ----------------------------------------------------------------------------------------------------------------------------- reads
class R:
    """one BAM record. ops: list of (op_char, length) for the aligned part; clips / hard clips added around it."""

    def __init__(self, name, contig, pos, ops, flag=0, lclip="", rclip="", lhard=0, rhard=0, mapq=60, introns=(), noseq=False,
                 tags=(), exp=None, group=None, mate="single"):
        self.__dict__.update(locals())
        del self.__dict__["self"]
        for (ist, L, motif) in introns:
            plant(contig, ist, L, motif)

    def blocks(self):
        out, p = [], self.pos
        for op, L in self.ops:
            if op in "M=X":
                out.append((p, p + L))
            if op in "MDN=X":
                p += L
        return out

    def segment(self, header):
        a = pysam.AlignedSegment(header)
        a.query_name = self.name
        a.flag = self.flag
        if self.contig is None:
            a.reference_id, a.reference_start, a.mapping_quality = -1, -1, 0
            a.query_sequence = "ACGTACGTAC"
            return a
        a.reference_name = self.contig
        a.reference_start = self.pos
        a.mapping_quality = self.mapq
        code = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5}
        cig = []
        if self.lhard:
            cig.append((5, self.lhard))
        if self.lclip:
            cig.append((4, len(self.lclip)))
        cig += [(code[o], L) for o, L in self.ops]
        if self.rclip:
            cig.append((4, len(self.rclip)))
        if self.rhard:
            cig.append((5, self.rhard))
        a.cigartuples = cig
        if not self.noseq:
            s, p = [self.lclip], self.pos
            ref = SEQ[self.contig]
            for o, L in self.ops:
                if o == "M":
                    s.append(ref[p:p + L].decode().upper())
                elif o == "I":
                    s.append("C" * L)
                if o in "MDN":
                    p += L
            s.append(self.rclip)
            a.query_sequence = "".join(s)
        for t, v, typ in self.tags:
            a.set_tag(t, v, typ)
        return a


def header(contigs=None, lengths=None, pg=()):
    contigs = contigs or list(CONTIG_LEN)
    lengths = lengths or {}
    h = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": lengths.get(c, CONTIG_LEN[c])} for c in contigs]}
    if pg:
        h["PG"] = [dict(x) for x in pg]
    return h


def write_bam(path, reads, hdr=None, index=True):
    hdr = pysam.AlignmentHeader.from_dict(hdr or header())
    tmp = path + ".unsorted.bam"
    with pysam.AlignmentFile(tmp, "wb", header=hdr) as o:
        for r in reads:
            o.write(r.segment(hdr))
    pysam.sort("-o", path, tmp)
    os.remove(tmp)
    if index:
        pysam.index(path)


# ----------------------------------------------------------------------------------------------------------------------------- cases
A15, T15, G15 = "A" * 15, "T" * 15, "G" * 15
EX, IN = 50, 100            # exon block, intron length


def spliced(name, contig, pos, motifs, flag=0, **kw):
    """exon blocks of 50 with an intron of 100 (or the length in motifs as (motif, L)) between each."""
    ops, introns, p = [("M", EX)], [], pos + EX
    for m in motifs:
        m, L = (m, IN) if isinstance(m, str) else m
        ops += [("N", L), ("M", EX)]
        introns.append((p, L, m))
        p += L + EX
    return R(name, contig, pos, ops, flag=flag, introns=introns, **kw)


def unspliced(name, contig, pos, flag=0, L=100, **kw):
    return R(name, contig, pos, [("M", L)], flag=flag, **kw)


def E(motif, tail, combined, junc=(0, 0, 0), lr=(0, 0), ts="na"):
    return dict(motif=motif, ts=ts, tail=tail, combined=combined, n_junc_plus=str(junc[0]), n_junc_minus=str(junc[1]),
                n_junc_other=str(junc[2]), left_T_tail=str(lr[0]), right_A_tail=str(lr[1]))


def main_cases():
    cs = []
    slot = iter(range(1000, 26000, 500))
    S = lambda: next(slot)
    c, r, n, cf = "consistent", "reversed", "none", "conflict"
    P1, M1 = (1, 0, 0), (0, 1, 0)
    # gene strand x read orientation x evidence (README tables)
    cs += [spliced("gP_sense_motif", "chr1", S(), ["GT-AG"], 0, exp=E(c, n, c, P1)),
           spliced("gP_anti_motif", "chr1", S(), ["GT-AG"], 16, exp=E(r, n, r, P1)),
           spliced("gM_sense_motif", "chr1", S(), ["CT-AC"], 16, exp=E(c, n, c, M1)),
           spliced("gM_anti_motif", "chr1", S(), ["CT-AC"], 0, exp=E(r, n, r, M1)),
           unspliced("gP_sense_tail", "chr1", S(), 0, rclip=A15, exp=E(n, c, c, lr=(0, 1))),
           unspliced("gP_anti_tail", "chr1", S(), 16, rclip=A15, exp=E(n, r, r, lr=(0, 1))),
           unspliced("gM_sense_tail", "chr1", S(), 16, lclip=T15, exp=E(n, c, c, lr=(1, 0))),
           unspliced("gM_anti_tail", "chr1", S(), 0, lclip=T15, exp=E(n, r, r, lr=(1, 0))),
           spliced("gP_sense_both", "chr1", S(), ["GT-AG"], 0, rclip=A15, exp=E(c, c, c, P1, (0, 1))),
           spliced("gP_anti_both", "chr1", S(), ["GT-AG"], 16, rclip=A15, exp=E(r, r, r, P1, (0, 1))),
           spliced("gM_sense_both", "chr1", S(), ["CT-AC"], 16, lclip=T15, exp=E(c, c, c, M1, (1, 0))),
           spliced("gM_anti_both", "chr1", S(), ["CT-AC"], 0, lclip=T15, exp=E(r, r, r, M1, (1, 0))),
           unspliced("no_evidence", "chr1", S(), 0, exp=E(n, n, n)),
           unspliced("clip_not_tail", "chr1", S(), 0, rclip=G15, exp=E(n, n, n))]
    # six canonical motifs, non-canonical, intron length at / above --min-intron, soft-masked and N bases
    for m in ("GT-AG", "GC-AG", "AT-AC"):
        cs.append(spliced(f"motif_{m}", "chr1", S(), [m], 0, exp=E(c, n, c, P1)))
    for m in ("CT-AC", "CT-GC", "GT-AT"):
        cs.append(spliced(f"motif_{m}", "chr1", S(), [m], 0, exp=E(r, n, r, M1)))
    cs += [spliced("motif_noncanon_GG-CC", "chr1", S(), ["GG-CC"], 0, exp=E(n, n, n, (0, 0, 1))),
           spliced("intron_eq_min_60", "chr1", S(), [("GT-AG", 60)], 0, exp=E(n, n, n)),
           spliced("intron_61", "chr1", S(), [("GT-AG", 61)], 0, exp=E(c, n, c, P1)),
           spliced("motif_softmasked_gt-ag", "chr1", S(), ["gt-ag"], 0, exp=E(c, n, c, P1)),
           spliced("motif_softmasked_ct-ac", "chr1", S(), ["ct-ac"], 16, exp=E(c, n, c, M1)),
           spliced("motif_with_N", "chr1", S(), ["NT-AG"], 0, exp=E(n, n, n, (0, 0, 1))),
           spliced("motif_conflict_tail", "chr1", S(), ["GT-AG", "CT-AC"], 0, rclip=A15, exp=E(cf, c, c, (1, 1, 0), (0, 1))),
           spliced("motif_conflict_only", "chr1", S(), ["GT-AG", "CT-AC"], 0, exp=E(cf, n, cf, (1, 1, 0))),
           spliced("motif_2_vs_1", "chr1", S(), ["GT-AG", "GC-AG", "CT-AC"], 16, exp=E(r, n, r, (2, 1, 0))),
           spliced("tail_beats_motif", "chr1", S(), ["GT-AG"], 0, lclip=T15, exp=E(c, r, r, P1, (1, 0))),
           unspliced("tail_conflict", "chr1", S(), 0, lclip=T15, rclip=A15, exp=E(n, cf, cf, lr=(1, 1))),
           unspliced("tail_tolerant_mismatch", "chr1", S(), 0, rclip="AAAAACAAAAAAAAAA", exp=E(n, c, c, lr=(0, 1))),
           unspliced("tail_start_at_5", "chr1", S(), 0, rclip="GGGGG" + A15, exp=E(n, c, c, lr=(0, 1))),
           unspliced("tail_start_at_6", "chr1", S(), 0, rclip="GGGGGG" + A15, exp=E(n, n, n)),
           unspliced("tail_len_9", "chr1", S(), 0, rclip="A" * 9 + "G" * 6, exp=E(n, n, n)),
           unspliced("tail_len_10", "chr1", S(), 0, rclip="A" * 10 + "G" * 6, exp=E(n, c, c, lr=(0, 1))),
           unspliced("tail_long_clip_400", "chr1", S(), 0, rclip="A" * 400, exp=E(n, c, c, lr=(0, 1))),
           unspliced("right_hard_outside_soft", "chr1", S(), 0, rclip=A15, rhard=7, exp=E(n, n, n)),
           unspliced("left_hard_outside_soft", "chr1", S(), 16, lclip=T15, lhard=7, exp=E(n, n, n)),
           unspliced("left_hard_right_soft", "chr1", S(), 0, rclip=A15, lhard=7, exp=E(n, c, c, lr=(0, 1))),
           spliced("seq_star_spliced", "chr1", S(), ["GT-AG"], 0, rclip=A15, noseq=True, exp=E(c, n, c, P1)),
           unspliced("mapq0", "chr1", S(), 0, rclip=A15, mapq=0, exp=E(n, c, c, lr=(0, 1))),
           R("with_ins_del", "chr1", S(), [("M", 30), ("I", 5), ("M", 20), ("D", 4), ("M", 10), ("N", 100), ("M", 50)], 0,
             exp=None)]
    # fix the last case: plant its intron where it really is (after 30 + 20 + 4 + 10 reference bases)
    w = cs[-1]
    ist = w.pos + 30 + 20 + 4 + 10
    plant("chr1", ist, 100, "GT-AG")
    w.introns, w.exp = [(ist, 100, "GT-AG")], E(c, n, c, P1)
    # annotation regions on chr1 ('-' only, both strands, none, an exon inside an intron only) and an unannotated contig
    cs += [unspliced("ann_minus_f0", "chr1", 27100, 0, exp=E(n, n, n)),
           unspliced("ann_minus_f16", "chr1", 27500, 16, exp=E(n, n, n)),
           unspliced("ann_both", "chr1", 29100, 0, exp=E(n, n, n)),
           spliced("ann_exon_in_intron_only", "chr1", 31100, ["GT-AG"], 0, exp=E(c, n, c, P1)),
           unspliced("ann_none", "chr1", 32000, 0, exp=E(n, n, n)),
           unspliced("chr2_no_annotation", "chr2", 1000, 0, rclip=A15, exp=E(n, c, c, lr=(0, 1)))]
    # spike-ins
    cs += [unspliced("ercc_sense", "ERCC-00002", 500, 0, rclip=A15, exp=E(n, c, c, lr=(0, 1)), group="spikein"),
           unspliced("chrIS_anti", "chrIS", 500, 16, rclip=A15, exp=E(n, r, r, lr=(0, 1)), group="spikein")]
    # 10 Mb work-unit boundary on chrBig (units [0, 10M) and [10M, 10.005M))
    B = 10_000_000
    cs += [unspliced("big_at_0", "chrBig", 0, 0, exp=E(n, n, n)),
           unspliced("big_span_boundary", "chrBig", B - 100, 0, L=200, rclip=A15, exp=E(n, c, c, lr=(0, 1))),
           unspliced("big_last_base_before", "chrBig", B - 1, 16, L=50, exp=E(n, n, n)),
           unspliced("big_first_base_after", "chrBig", B, 0, L=50, exp=E(n, n, n)),
           spliced("big_intron_across", "chrBig", B - 1000, [("GT-AG", 2000)], 0, exp=E(c, n, c, P1)),
           unspliced("big_contig_end", "chrBig", CONTIG_LEN["chrBig"] - 100, 0, L=100, exp=E(n, n, n))]
    for x in cs:
        if x.group is None:
            x.group = "genome"
    return cs


def filtered_records():
    """records that must never be examined by default (expected skip reason in exp)."""
    return [unspliced("secondary", "chr1", 40000, 0x100, rclip=A15, exp="skip"),
            unspliced("supplementary", "chr1", 40200, 0x800, rclip=A15, exp="skip"),
            unspliced("unmapped_placed", "chr1", 40400, 0x4, exp="skip"),
            R("unmapped_unplaced", None, -1, [], 0x4, exp="skip"),
            unspliced("qcfail", "chr1", 40600, 0x200, rclip=A15, exp="qcfail"),
            unspliced("duplicate", "chr1", 40800, 0x400, rclip=A15, exp="duplicate")]


# ----------------------------------------------------------------------------------------------------------------------------- checks
def check_per_read(prefix, label, cases, name, gtf=True, ts_used=False):
    path = f"{prefix}.{label}.per_read.tsv.gz"
    if not os.path.exists(path):
        check(False, f"{name}: per-read table {path} missing")
        return
    head, rows = read_tsv(path)
    want = ("read_id contig start0 flag group mate motif ts tail combined annotation n_junc_plus n_junc_minus n_junc_other left_T_tail "
            "right_A_tail").split()
    check(head == want, f"{name}: per-read header {head}")
    by = {}
    for r in rows:
        by.setdefault(r["read_id"], []).append(r)
    check(len(rows) == len(cases), f"{name}: per-read rows {len(rows)}, expected {len(cases)}")
    for x in cases:
        got = by.get(x.name, [])
        if len(got) != 1:
            check(False, f"{name}: read {x.name} appears {len(got)} times in the per-read table (expected once)")
            continue
        g = got[0]
        exp = dict(x.exp)
        exp["annotation"] = expect_annotation(x.contig, x.blocks(), x.flag) if gtf else "na"
        if not ts_used:
            exp["ts"] = "na"
        exp.update(contig=x.contig, start0=str(x.pos), flag=str(x.flag), group=x.group, mate=x.mate)
        bad = {k: (g.get(k), v) for k, v in exp.items() if g.get(k) != v}
        check(not bad, f"{name}: read {x.name}: (observed, expected) {bad}")


def expected_summary(cases, gtf=True, ts_used=False):
    from collections import Counter
    cnt = Counter()
    for x in cases:
        v = dict(x.exp)
        v["annotation"] = expect_annotation(x.contig, x.blocks(), x.flag) if gtf else "na"
        if not ts_used:
            v["ts"] = "na"
        for g in ("all", x.group):
            for m in ("motif", "ts", "tail", "combined", "annotation"):
                if v[m] != "na":
                    cnt[(g, x.mate, m, v[m])] += 1
    return cnt


def check_summary(prefix, label, cases, name, gtf=True, ts_used=False):
    head, rows = read_tsv(prefix + ".summary.tsv")
    want = "label group mate method reads consistent reversed conflict none decisive reversed_share ci95_lo ci95_hi".split()
    check(head == want, f"{name}: summary header {head}")
    exp = expected_summary(cases, gtf, ts_used)
    keys = {(g, mt, m) for (g, mt, m, v) in exp}
    got = {(r["group"], r["mate"], r["method"]): r for r in rows if r["label"] == label}
    for k in sorted(keys):
        r = got.get(k)
        if r is None:
            check(False, f"{name}: summary row {k} missing")
            continue
        e = {v: exp.get(k + (v,), 0) for v in ("consistent", "reversed", "conflict", "none")}
        o = {v: int(r[v]) for v in e}
        check(o == e, f"{name}: summary {k}: observed {o}, expected {e}")
        check(int(r["reads"]) == sum(e.values()), f"{name}: summary {k} reads {r['reads']}, expected {sum(e.values())}")
        check(int(r["decisive"]) == e["consistent"] + e["reversed"], f"{name}: summary {k} decisive")
    extra = set(got) - keys
    check(not extra, f"{name}: unexpected summary rows {sorted(extra)}")


def verdict_rows(prefix):
    head, rows = read_tsv(prefix + ".verdict.tsv")
    want = ("label mate verdict consistent reversed decisive reversed_share primary_seen primary_examined minimap2_u ts_used reads "
            "sense_fraction antisense_fraction undetermined_fraction library").split()
    check(head == want, f"verdict header {head}")
    return rows


# ----------------------------------------------------------------------------------------------------------------------------- tests
def main():
    if not os.path.exists(TOOL):
        sys.exit(f"tool not found: {TOOL}")
    tmp = tempfile.mkdtemp(prefix="strand_qc_test_")
    print(f"strand_qc tests: tool {TOOL}; temp {tmp}")
    try:
        tests(tmp)
    finally:
        if not KEEP:
            shutil.rmtree(tmp, ignore_errors=True)
    print(f"\n{N_PASS} checks passed, {len(FAILS)} failed")
    sys.exit(1 if FAILS else 0)


def tests(d):
    J = lambda *p: os.path.join(d, *p)
    cases = main_cases()
    filt = filtered_records()
    fa = J("genome.fa")
    write_fasta(fa)
    gtf = J("genes.gtf")
    write_gtf(gtf)
    write_gtf(J("genes.gff3"), gff3=True)
    write_gtf(J("genes.gtf.gz"))
    bam = J("main.bam")
    write_bam(bam, cases + filt)
    examined = [x for x in cases]
    os.makedirs(J("out"))

    # 1. main run: indexed, 3 workers, every read, GTF, per-read
    p = run([bam, "-g", fa, "-o", J("out", "main"), "--labels", "S", "--gtf", gtf, "--max-reads", "0", "--per-read", "-t", "3"], 0, "main")
    check_per_read(J("out", "main"), "S", examined, "main")
    check_summary(J("out", "main"), "S", examined, "main")
    v = verdict_rows(J("out", "main"))
    check(len(v) == 1 and v[0]["primary_seen"] == str(len(examined)) and v[0]["primary_examined"] == str(len(examined)),
          f"main: primary_seen / examined {[(x['primary_seen'], x['primary_examined']) for x in v]}, expected {len(examined)}")
    nc = sum(1 for x in examined if x.exp["combined"] == "consistent")
    nr = sum(1 for x in examined if x.exp["combined"] == "reversed")
    check(v and v[0]["consistent"] == str(nc) and v[0]["reversed"] == str(nr) and v[0]["verdict"] == "unknown",
          f"main: verdict row {v}, expected consistent {nc} reversed {nr} unknown (< 1000 votes)")
    check(v and v[0]["minimap2_u"] == "None" and v[0]["ts_used"] == "False", "main: no minimap2 @PG -> ts not used")
    nt = len(examined)
    check(v and v[0]["reads"] == str(nt) and v[0]["library"] == "unknown"
          and abs(float(v[0]["sense_fraction"]) - nc / nt) < 1e-5 and abs(float(v[0]["antisense_fraction"]) - nr / nt) < 1e-5
          and abs(float(v[0]["undetermined_fraction"]) - (nt - nc - nr) / nt) < 1e-5, f"main: fractions / library {v}")
    check("LIBRARY ORIENTATION S: not enough evidence" in p.stdout, "main: stdout LIBRARY ORIENTATION line")
    check("skipped_qcfail': 1" in p.stdout and "skipped_duplicate': 1" in p.stdout, "main: stdout reports 1 QC-fail and 1 duplicate skipped")
    check("'no_seq': 1" in p.stdout, "main: stdout reports 1 read without SEQ")

    # 2. determinism: 1 worker, repeated
    run([bam, "-g", fa, "-o", J("out", "t1"), "--labels", "S", "--gtf", gtf, "--max-reads", "0", "--per-read", "-t", "1"], 0, "t1")
    for f in ("summary.tsv", "verdict.tsv", "S.per_read.tsv.gz"):
        a, b = J("out", f"main.{f}"), J("out", f"t1.{f}")
        if f.endswith(".gz"):
            check(gzip.open(a).read() == gzip.open(b).read(), f"threads 3 vs 1: {f} identical")
        else:
            check(open(a).read() == open(b).read(), f"threads 3 vs 1: {f} identical")

    # 3. GFF3 and gzipped GTF give the same annotation vote
    for g, n in ((J("genes.gff3"), "gff3"), (J("genes.gtf.gz"), "gtfgz")):
        run([bam, "-g", fa, "-o", J("out", n), "--labels", "S", "--gtf", g, "--max-reads", "0"], 0, n)
        check(open(J("out", f"{n}.summary.tsv")).read() == open(J("out", "main.summary.tsv")).read(), f"{n}: summary identical to GTF run")

    # 4. no GTF: no annotation rows
    run([bam, "-g", fa, "-o", J("out", "nogtf"), "--labels", "S", "--max-reads", "0", "--per-read"], 0, "nogtf")
    check_per_read(J("out", "nogtf"), "S", examined, "nogtf", gtf=False)
    check_summary(J("out", "nogtf"), "S", examined, "nogtf", gtf=False)

    # 5. unindexed BAM: same counts, every read examined even with --max-reads
    ub = J("unindexed.bam")
    shutil.copy(bam, ub)
    p = run([ub, "-g", fa, "-o", J("out", "unidx"), "--labels", "S", "--gtf", gtf, "--max-reads", "3", "--per-read", "-t", "3"], 0, "unindexed")
    check("no index" in p.stderr, "unindexed: warning on stderr")
    check_per_read(J("out", "unidx"), "S", examined, "unindexed")
    check_summary(J("out", "unidx"), "S", examined, "unindexed")

    # 6. CRAM (indexed), same counts
    cram = J("main.cram")
    pysam.view("-C", "-T", fa, "-o", cram, bam, catch_stdout=False)
    pysam.index(cram)
    run([cram, "-g", fa, "-o", J("out", "cram"), "--labels", "S", "--gtf", gtf, "--max-reads", "0", "--per-read", "-t", "2"], 0, "cram")
    check_per_read(J("out", "cram"), "S", [x for x in examined], "cram")
    check_summary(J("out", "cram"), "S", examined, "cram")

    # 7. filters: --keep-qcfail / --keep-duplicates / --min-mapq
    run([bam, "-g", fa, "-o", J("out", "keep"), "--labels", "S", "--max-reads", "0", "--keep-qcfail", "--keep-duplicates", "--per-read"],
        0, "keep")
    _, rows = read_tsv(J("out", "keep.S.per_read.tsv.gz"))
    ids = {r["read_id"] for r in rows}
    check({"qcfail", "duplicate"} <= ids and not ({"secondary", "supplementary", "unmapped_placed", "unmapped_unplaced"} & ids),
          f"keep: QC-fail and duplicate examined, secondary / supplementary / unmapped not")
    check(len(rows) == len(examined) + 2, f"keep: {len(rows)} reads examined, expected {len(examined) + 2}")
    run([bam, "-g", fa, "-o", J("out", "mapq"), "--labels", "S", "--max-reads", "0", "--min-mapq", "1", "--per-read"], 0, "mapq")
    _, rows = read_tsv(J("out", "mapq.S.per_read.tsv.gz"))
    check("mapq0" not in {r["read_id"] for r in rows} and len(rows) == len(examined) - 1, "min-mapq 1: the MAPQ-0 read is skipped")
    v = verdict_rows(J("out", "mapq"))
    check(v and v[0]["primary_examined"] == str(len(examined) - 1), "min-mapq 1: primary_examined")

    # 8. --min-intron 59 makes the 60-bp N an intron; --spikein-regex '' puts spike-ins into genome
    run([bam, "-g", fa, "-o", J("out", "mi59"), "--labels", "S", "--max-reads", "0", "--min-intron", "59", "--per-read"], 0, "min-intron")
    _, rows = read_tsv(J("out", "mi59.S.per_read.tsv.gz"))
    r60 = [r for r in rows if r["read_id"] == "intron_eq_min_60"]
    check(r60 and r60[0]["motif"] == "consistent" and r60[0]["n_junc_plus"] == "1", "min-intron 59: the 60-bp N votes")
    run([bam, "-g", fa, "-o", J("out", "nospike"), "--labels", "S", "--max-reads", "0", "--spikein-regex", ""], 0, "no spike-in")
    _, rows = read_tsv(J("out", "nospike.summary.tsv"))
    check(not any(r["group"] == "spikein" for r in rows), "spikein-regex '': no spikein group")

    # 9. paired-end mates: reported per mate
    pe = [spliced("frag1", "chr2", 2000, ["GT-AG"], 0x1 | 0x40 | 0x10, exp=E("reversed", "none", "reversed", (1, 0, 0)), mate="mate1"),
          spliced("frag1", "chr2", 2400, ["GT-AG"], 0x1 | 0x80, exp=E("consistent", "none", "consistent", (1, 0, 0)), mate="mate2"),
          spliced("frag2", "chr2", 2800, ["CT-AC"], 0x1 | 0x40, exp=E("reversed", "none", "reversed", (0, 1, 0)), mate="mate1"),
          spliced("frag2", "chr2", 3200, ["CT-AC"], 0x1 | 0x80 | 0x10, exp=E("consistent", "none", "consistent", (0, 1, 0)), mate="mate2")]
    for x in pe:
        x.group = "genome"
    write_fasta(fa)               # planted motifs of the PE reads
    pbam = J("pe.bam")
    write_bam(pbam, pe)
    run([pbam, "-g", fa, "-o", J("out", "pe"), "--labels", "PE", "--max-reads", "0", "--min-votes", "1"], 0, "paired")
    v = {r["mate"]: r for r in verdict_rows(J("out", "pe"))}
    check(set(v) == {"mate1", "mate2"}, f"paired: verdict rows per mate {sorted(v)}")
    check(v.get("mate1", {}).get("verdict") == "antisense" and v.get("mate2", {}).get("verdict") == "pass",
          f"paired: mate1 antisense, mate2 pass ({[(k, x['verdict']) for k, x in v.items()]})")
    check_summary(J("out", "pe"), "PE", pe, "paired", gtf=False)

    # 10. ts:A detection from @PG and the ts vote
    def mm(cl, i=""):
        return {"ID": f"minimap2{i}", "PN": "minimap2", "VN": "2.31", "CL": cl}
    pg_cases = [("u_f", [mm("minimap2 -ax splice -u f ref.mmi r.fq")], "f", "False"),
                ("uf", [mm("minimap2 -ax splice -uf ref.mmi r.fq")], "f", "False"),
                ("u_b", [mm("minimap2 -ax splice -u b ref.mmi r.fq")], "b", "True"),
                ("ub", [mm("minimap2 -ax splice:hq -ub ref.mmi r.fq")], "b", "True"),
                ("x_splice", [mm("minimap2 -a -x splice ref.mmi r.fq")], "b", "True"),
                ("ax_splicehq", [mm("minimap2 -ax splice:hq ref.mmi r.fq")], "b", "True"),
                ("xsplice_attached", [mm("minimap2 -a -xsplice ref.mmi r.fq")], "b", "True"),
                ("map_ont", [mm("minimap2 -ax map-ont ref.mmi r.fq")], "n", "False"),
                ("no_pg", [], "None", "False"),
                ("two_b_b", [mm("minimap2 -ax splice r1.fq"), mm("minimap2 -ax splice -ub r2.fq", ".1")], "b", "True"),
                ("two_b_f", [mm("minimap2 -ax splice r1.fq"), mm("minimap2 -ax splice -uf r2.fq", ".1")], "f", "False"),
                ("two_f_b", [mm("minimap2 -ax splice -uf r1.fq"), mm("minimap2 -ax splice r2.fq", ".1")], None, "False")]
    tsr = [spliced("ts_noncanon_minus", "chr2", 100, ["GG-CC"], 0, rclip=A15, tags=[("ts", "-", "A")],
                   exp=E("none", "consistent", "consistent", (0, 0, 1), (0, 1), ts="reversed")),
           spliced("ts_plus_motif", "chr2", 500, ["GT-AG"], 16, tags=[("ts", "+", "A")], exp=E("reversed", "none", "consistent", (1, 0, 0),
                                                                                                    ts="consistent")),
           unspliced("ts_missing", "chr2", 900, 0, exp=E("none", "none", "none", ts="none"))]
    # exp positional order is (motif, tail, combined): the tail decides before ts, ts before the motif
    for x in tsr:
        x.group = "genome"
    write_fasta(fa)
    for n, pg, want_u, want_ts in pg_cases:
        b = J(f"pg_{n}.bam")
        write_bam(b, tsr, hdr=header(pg=pg))
        run([b, "-g", fa, "-o", J("out", f"pg_{n}"), "--labels", "P", "--max-reads", "0", "--per-read"], 0, f"ts {n}")
        v = verdict_rows(J("out", f"pg_{n}"))
        if want_u is not None:
            check(v and v[0]["minimap2_u"] == want_u, f"ts {n}: minimap2_u {v[0]['minimap2_u'] if v else None}, expected {want_u}")
        check(v and v[0]["ts_used"] == want_ts, f"ts {n}: ts_used {v[0]['ts_used'] if v else None}, expected {want_ts}")
        if want_ts == "True":
            check_per_read(J("out", f"pg_{n}"), "P", tsr, f"ts {n}", gtf=False, ts_used=True)
    run([J("pg_u_f.bam"), "-g", fa, "-o", J("out", "ts_on"), "--labels", "P", "--max-reads", "0", "--ts", "on", "--per-read"], 0, "ts on")
    check_per_read(J("out", "ts_on"), "P", tsr, "ts on", gtf=False, ts_used=True)
    run([J("pg_u_b.bam"), "-g", fa, "-o", J("out", "ts_off"), "--labels", "P", "--max-reads", "0", "--ts", "off"], 0, "ts off")
    v = verdict_rows(J("out", "ts_off"))
    check(v and v[0]["ts_used"] == "False", "ts off on a -u b BAM: not used")

    # 11. verdict thresholds (boundaries) and --fail-on exit codes: 20 decisive tail reads, k reversed
    def share_bam(k, n=20, tag=""):
        rs = [unspliced(f"v{tag}{i}", "chr2", 100 + 40 * i, 16 if i < k else 0, rclip=A15) for i in range(n)]
        b = J(f"share_{k}{tag}.bam")
        write_bam(b, rs)
        return b
    LIB = {"pass": "forward", "antisense": "reverse", "unoriented": "unoriented", "mixed": "mixed", "unknown": "unknown"}
    for k, want in ((0, "pass"), (1, "mixed"), (5, "mixed"), (6, "unoriented"), (10, "unoriented"), (14, "unoriented"),
                    (15, "mixed"), (19, "mixed"), (20, "antisense")):
        b = share_bam(k)
        for fo in ("never", "unoriented", "mixed"):
            rc = 3 if (fo == "unoriented" and want in ("unoriented", "antisense")) or \
                      (fo == "mixed" and want in ("mixed", "unoriented", "antisense")) else 0
            run([b, "-g", fa, "-o", J("out", f"share_{k}_{fo}"), "--labels", "V", "--min-votes", "20", "--fail-on", fo], rc,
                f"share {k}/20 fail-on {fo}")
        v = verdict_rows(J("out", f"share_{k}_never"))
        check(v and v[0]["verdict"] == want, f"share {k}/20: verdict {v[0]['verdict'] if v else None}, expected {want}")
        check(v and v[0]["library"] == LIB[want], f"share {k}/20: library {v[0]['library'] if v else None}, expected {LIB[want]}")
        check(v and v[0]["reads"] == "20" and float(v[0]["antisense_fraction"]) == k / 20 and float(v[0]["sense_fraction"]) == (20 - k) / 20
              and float(v[0]["undetermined_fraction"]) == 0, f"share {k}/20: fractions {v[0] if v else None}")
    # exact boundaries of the 0.02 thresholds: 1 / 50 = 0.02 -> pass, 2 / 50 -> mixed, 49 / 50 = 0.98 -> antisense, 48 / 50 -> mixed
    for k, want in ((1, "pass"), (2, "mixed"), (48, "mixed"), (49, "antisense")):
        b = share_bam(k, 50, "f")
        run([b, "-g", fa, "-o", J("out", f"share50_{k}"), "--labels", "V", "--min-votes", "20"], 0, f"share {k}/50")
        v = verdict_rows(J("out", f"share50_{k}"))
        check(v and v[0]["verdict"] == want, f"share {k}/50: verdict {v[0]['verdict'] if v else None}, expected {want}")
    b = share_bam(10, 19, "u")
    run([b, "-g", fa, "-o", J("out", "few"), "--labels", "V", "--min-votes", "20", "--fail-on", "mixed"], 0, "19 votes < 20: unknown, exit 0")
    v = verdict_rows(J("out", "few"))
    check(v and v[0]["verdict"] == "unknown", "19 decisive reads with --min-votes 20: unknown")

    # 12. a BAM with no examined read still gets a verdict line (README: one line per BAM)
    run([share_bam(0), "-g", fa, "-o", J("out", "zero"), "--labels", "Z", "--min-mapq", "61"], 0, "zero examined")
    v = verdict_rows(J("out", "zero"))
    check(len(v) == 1 and v[0]["verdict"] == "unknown", f"zero examined reads: verdict rows {v}, expected one 'unknown' row")

    # 13. --max-reads: hash sample of about N primary alignments, the same reads for any --threads
    many = [unspliced(f"s{i:05d}", "chr1", 100 + 3 * i, 0, rclip=A15) for i in range(2000)]
    sec = [unspliced(f"s{i:05d}", "chr2", 100 + i, 0x100, rclip=A15) for i in range(2000)]
    sb = J("sample.bam")
    write_bam(sb, many + sec)
    sets = []
    for t in ("1", "4"):
        run([sb, "-g", fa, "-o", J("out", f"samp{t}"), "--labels", "M", "--max-reads", "500", "--per-read", "-t", t], 0, f"sample t{t}")
        _, rows = read_tsv(J("out", f"samp{t}.M.per_read.tsv.gz"))
        sets.append({r["read_id"] for r in rows})
    check(sets[0] == sets[1], "max-reads: same reads examined with 1 and 4 workers")
    n = len(sets[0])
    check(400 <= n <= 600, f"max-reads 500 on 2,000 primary (+2,000 secondary) records: {n} examined, README: about 500")

    # 14. input errors -> exit 2 with a message, before any work
    run([bam, "-g", fa, "-o", J("out", "e1"), "--labels", "A,A"], 2, "label count mismatch")
    run([bam, bam, "-g", fa, "-o", J("out", "e2"), "--labels", "A,A"], 2, "duplicate labels")
    run([bam, J("main.bam"), "-g", fa, "-o", J("out", "e3")], 2, "duplicate file names without labels")
    run([J("missing.bam"), "-g", fa, "-o", J("out", "e4")], 2, "missing BAM")
    with open(J("notbam.bam"), "w") as o:
        o.write("not a bam\n")
    run([J("notbam.bam"), "-g", fa, "-o", J("out", "e5")], 2, "not a BAM")
    fa2 = J("nofai.fa")
    shutil.copy(fa, fa2)
    run([bam, "-g", fa2, "-o", J("out", "e6")], 2, "FASTA without .fai")
    fa3 = J("renamed.fa")
    write_fasta(fa3, seqs={("1" if c == "chr1" else c): s for c, s in SEQ.items()})
    run([bam, "-g", fa3, "-o", J("out", "e7")], 2, "contig name missing from FASTA")
    p = run([bam, "-g", fa3, "-o", J("out", "e7b"), "--exclude-regex", "^chr1$"], 0, "contig name mismatch avoided by --exclude-regex")
    lb = J("badlen.bam")
    write_bam(lb, [unspliced("x", "chr2", 100, 0)], hdr=header(lengths={"chr2": 4999}))
    run([lb, "-g", fa, "-o", J("out", "e8")], 2, "contig length mismatch")
    run([bam, "-g", fa, "-o", J("out", "e9"), "--contig-regex", "^nothing$"], 2, "no contig matches")
    run([bam, "-g", fa, "-o", J("out", "e10"), "--contig-regex", "("], 2, "bad regular expression")
    run([bam, "-g", fa, "-o", J("out", "e11"), "--pass-max", "0.4"], 2, "pass-max >= unoriented-min")
    run([bam, "-g", fa, "-o", J("no_such_dir", "x")], 2, "output folder does not exist")
    run([bam, "-g", fa, "-o", J("out", "e12"), "--tail-min", "0"], 2, "--tail-min 0")
    run([bam, "-g", fa, "-o", J("out", "e13"), "--max-reads", "-5"], 2, "negative --max-reads")
    for opt, val in (("--polya-start-max", "0"), ("--polya-penalty", "0"), ("--min-votes", "-1"), ("--min-intron", "-5"),
                     ("--threads", "0"), ("--min-mapq", "-1")):
        run([bam, "-g", fa, "-o", J("out", "e14"), opt, val], 2, f"{opt} {val}")
    run([bam, "-g", fa, "-o", J("out", "e15"), "--gtf", J("no_such.gtf")], 2, "--gtf missing")
    gz = J("plain.fa.gz")
    with open(fa, "rb") as f, gzip.open(gz, "wb") as o:
        o.write(f.read())
    shutil.copy(fa + ".fai", gz + ".fai")
    run([bam, "-g", gz, "-o", J("out", "e16")], 2, "plain-gzip FASTA")
    p = run([bam, "-g", fa, "-o", J("out", "tailbig"), "--tail-min", "301", "--max-reads", "0"], 0, "--tail-min 301 accepted (no window)")
    p = run(["--version"], 0, "--version")
    check(p.stdout.strip().startswith("strand_qc "), f"--version prints 'strand_qc <version>': {p.stdout.strip()}")


if __name__ == "__main__":
    main()
