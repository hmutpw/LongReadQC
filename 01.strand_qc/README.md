# strand_qc — are your long reads in transcript orientation?

`strand_qc.py` checks whether the reads in a long-read RNA-seq alignment (BAM / CRAM) were in **sense (RNA) orientation** when they
were aligned. It needs only the alignment and the reference FASTA; no annotation is required.

It is one script of a QC series for long-read RNA-seq.

## Why this matters

Many long-read transcript tools take a read's transcript strand straight from its alignment, i.e. the SAM FLAG 0x10. That is correct
only if every read was written in RNA orientation before alignment:

| data | oriented by |
|---|---|
| PacBio Iso-Seq | `lima` + `isoseq refine` (5' / 3' primers) → FLNC reads are sense |
| ONT direct RNA | sequenced from the RNA itself → sense |
| ONT cDNA | **not oriented** until a tool such as pychopper / dorado primer trimming orients it |

If unoriented reads are used, about half of them are reverse-complemented. Every gene then gets a mirror copy on the opposite strand,
and **nothing fails**. Typical causes are CCS reads used instead of FLNC, ONT cDNA without primer orientation, or BAM files from an
unknown pipeline. The false antisense transcripts look like real antisense transcription, which is a genuine and studied phenomenon,
so they are easy to mistake for a finding.

## How to read the result

For every BAM (every mate of paired-end data) `strand_qc` prints, in the style of RSeQC `infer_experiment.py`, three fractions of
the examined reads, a verdict and one line on what the library is and what to do:

```
VERDICT H146_cDNA: pass  (combined vote: reversed 116 of 219,541 decisive reads = 0.0528%, 95% CI 0.0441%-0.0634%)
fractions of the 227,789 examined reads: sense 0.9633, antisense 0.0005, undetermined 0.0362 (no or conflicting evidence)
LIBRARY ORIENTATION H146_cDNA: forward-stranded (+): reads are in RNA (sense) orientation, as strand-aware tools assume. Nothing to do.
```

The same library with half of its reads reverse-complemented (positive control, see Validation):

```
VERDICT dRNA_0.50: unoriented  (combined vote: reversed 73,522 of 173,858 decisive reads = 42.2885%, 95% CI 42.0565%-42.5209%)
fractions of the 185,741 examined reads: sense 0.5402, antisense 0.3958, undetermined 0.0640 (no or conflicting evidence)
LIBRARY ORIENTATION dRNA_0.50: not oriented: about half of the reads are reverse-complemented at random. Orient the reads before alignment (...)
```

- **sense**: the read's own evidence (poly(A) tail, splice motif, `ts:A`) says the read is written like its RNA.
- **antisense**: the read is the reverse complement of its RNA.
- **undetermined**: no evidence (unspliced read without a tail) or conflicting evidence. It does not enter the verdict.

The verdict uses `s = antisense / (sense + antisense)`, i.e. only reads with evidence:

| verdict | `s` (default thresholds) | sense vs antisense | library | what to do |
|---|---|---|---|---|
| `pass` | ≤ 0.02 | sense ≫ antisense | **forward-stranded (+)** | nothing: this is what strand-aware tools assume |
| `antisense` | ≥ 0.98 | antisense ≫ sense | **reverse-stranded (−)** | reverse-complement the reads and re-align, or tell strand-aware tools the library is reverse-stranded |
| `unoriented` | 0.30 – 0.70 | sense ≈ antisense | not oriented | orient the reads before alignment (ONT cDNA: pychopper or dorado primer trimming; PacBio: FLNC from `lima` + `isoseq refine`, not CCS reads) and re-align. Transcript strands from this BAM are not reliable |
| `mixed` | between these classes | | partly oriented | find the cause (e.g. one run, barcode or file not oriented) before strand-aware analysis |
| `unknown` | fewer than 1,000 reads with evidence | | – | not enough evidence; see Limitations |

A correctly oriented library is far below the `pass` threshold: the 14 libraries of the validation have `s` = 0.025%-0.089%
(see Validation). A library with a few percent of unoriented reads is already `mixed`.

## How it works

SAM stores SEQ on the genome forward strand. Features of the alignment therefore show the **gene** strand, however the read was
written. The FLAG shows how the read was written relative to the genome. `strand_qc` compares the two.

| evidence | gene on `+` | gene on `−` | which reads |
|---|---|---|---|
| poly(A) tail left in a soft clip | A-run in the **right** clip | T-run in the **left** clip | reads whose tail was not trimmed |
| minimap2 `ts:A` tag | `+` = sense | `−` = antisense | only BAMs aligned with `-u b` (see below) |
| splice motif at each intron (CIGAR `N`), read on the genome forward strand | GT-AG, GC-AG, AT-AC | CT-AC, CT-GC, GT-AT | spliced reads |

The four possible cases for a gene on the `+` strand and its read (tail not trimmed):

| read written | FLAG 0x10 | SEQ in the BAM | verdict for the read |
|---|---|---|---|
| sense | not set | `…GT…AG…AAAAA` (A-run on the right) | consistent |
| antisense | set | `…GT…AG…AAAAA` | **reversed** |

and for a gene on the `−` strand:

| read written | FLAG 0x10 | SEQ in the BAM | verdict for the read |
|---|---|---|---|
| sense | set | `TTTTT…CT…AC…` (T-run on the left) | consistent |
| antisense | not set | `TTTTT…CT…AC…` | **reversed** |

The two motif sets do not overlap, so each canonical intron votes for exactly one strand.

- Each read gets one **combined vote**: tail if decisive, else `ts:A`, else splice motif.
- A read with no evidence, i.e. unspliced and without a tail, is counted as `none`, never guessed.
- Orientation errors come from library preparation or preprocessing. They hit reads at random, regardless of whether a read is spliced,
  so the share measured on reads with evidence holds for the whole library.

**Why the tail goes first: the splice motif depends on how the BAM was aligned.**
- With `minimap2 -u f`, minimap2 tries splice signals on the read strand only. For a reverse-complemented read with sequencing errors it
  often shifts the junctions onto motifs that fit the read strand, so the motif vote says `consistent` although the read is reversed.
- In the positive control (ONT direct RNA, `-u f`), 57-58% of the reversed reads with a motif vote were called `consistent`. A
  motif-first vote estimated `s` = 0.28 (true 0.45) for a 50% mix, i.e. `mixed` instead of `unoriented`. The tail vote does not depend
  on the aligner and has no such bias.
- With `-u b`, the default of the `splice` presets, the motif vote is unbiased and `ts:A` is informative.

**`ts:A` and `-u`.**
- With `-u f`, minimap2 writes `ts:A:+` on every spliced read, so the tag carries no information.
- With `-u b`, minimap2 picks the strand with the better splice signals, and `ts:A` is informative.
- `strand_qc` reads the minimap2 `@PG` lines and uses `ts:A` only when every one of them shows `-u b` (`--ts auto`).

**Optional annotation cross-check.** `--gtf` adds the vote "which strand's exons does the read overlap?", the idea behind RSeQC
`infer_experiment.py`. It is reported but not used for the verdict, because genuine antisense transcription counts as "reversed" there.

`strand_qc` only reads the BAM. It never filters, moves or changes a read.

## Install

Requires Python ≥ 3.8 and [pysam](https://github.com/pysam-developers/pysam) ≥ 0.19. It is a single file with no other dependencies.

```bash
pip install pysam            # or: conda install -c bioconda pysam
curl -O <raw URL of strand_qc.py>
python strand_qc.py --version
```

## Usage

```bash
# one or many BAMs, reference FASTA indexed with samtools faidx
python strand_qc.py sampleA.bam sampleB.bam -g genome.fa -o qc/strand -t 8

# names for the report, an annotation cross-check, and a non-zero exit code for pipelines
python strand_qc.py *.bam -g genome.fa -o qc/strand --labels A,B,C --gtf genes.gtf.gz --fail-on unoriented
```

The output folder (`qc/` above) must exist.

Main options (`--help` lists all):

| option | default | meaning |
|---|---|---|
| `-g / --genome` | required | FASTA of the alignment reference (`.fai` index needed; also used as the CRAM reference) |
| `-o / --out` | required | output prefix; its folder must exist |
| `-t / --threads` | 1 | worker processes. Work is split into 10 Mb regions, so one large BAM also uses every core |
| `--max-reads` | 200000 | sample about this many primary alignments per BAM. The sample is a hash of the read name, so it is reproducible and independent of `--threads`. `0` = every read. Needs a BAM index (see Limitations) |
| `--contig-regex` / `--exclude-regex` | all / none | restrict the contigs examined |
| `--spikein-regex` | `^(ERCC-\|SIRV\|chrIS\|Sequin\|R\d_\d)` | contigs reported as their own group `spikein` (`''` = none) |
| `--gtf` | none | GTF / GFF3 for the annotation cross-check |
| `--ts` | auto | `ts:A` vote: auto (only for `-u b` BAMs), on, off |
| `--min-mapq` | 0 | skip primary alignments with lower MAPQ |
| `--keep-duplicates`, `--keep-qcfail` | off | count reads flagged 0x400 / 0x200 too |
| `--min-intron` | 60 | `N` longer than this is an intron |
| `--tail-min` / `--polya-start-max` / `--polya-penalty` | 10 / 6 / −3 | tail = best-scoring A-run (A +1, other base −3) starting within the first 6 clip bases, length ≥ 10 |
| `--min-votes` / `--pass-max` / `--unoriented-min` | 1000 / 0.02 / 0.30 | verdict thresholds; `antisense` is `s ≥ 1 − pass-max` |
| `--fail-on` | never | exit code 3 if a BAM is `unoriented` / `antisense` (`unoriented`), or also `mixed` (`mixed`). `unknown` never fails |
| `--per-read` | off | write one line per examined read |

Only primary alignments are examined. Secondary, supplementary and unmapped records are skipped, and by default so are QC-fail and
duplicate records. Invalid option values stop the run with exit code 2 before any read is examined.

## Output

**`PREFIX.verdict.tsv`**: one line per BAM (per mate for paired-end data), also for a BAM in which no read could be examined (`unknown`)

`label  mate  verdict  consistent  reversed  decisive  reversed_share  primary_seen  primary_examined  minimap2_u  ts_used  reads
sense_fraction  antisense_fraction  undetermined_fraction  library`

- `reads` = examined reads of that mate; the three fractions use it as denominator.
- `primary_seen` = primary alignments on the examined contigs after the QC-fail / duplicate / MAPQ filters; `primary_examined` = those in
  the sample. Both are per BAM and repeated on each mate line.
- `library` = `forward`, `reverse`, `unoriented`, `mixed` or `unknown`.

**`PREFIX.summary.tsv`**: counts per BAM × group (`all`, `genome`, `spikein`) × mate × method (`motif`, `ts`, `tail`, `combined`,
`annotation`)

`reads  consistent  reversed  conflict  none  decisive  reversed_share  ci95_lo  ci95_hi` (Wilson 95% interval)

**stdout report**, per BAM:
- the same counts;
- junction counts: canonical on the implied strand, canonical on the opposite strand, non-canonical;
- the agreement between independent votes, e.g. motif vs tail. This is the built-in self-check; it should be close to 100%;
- the verdict, the three fractions and the LIBRARY ORIENTATION line (see How to read the result).

```
== H146_cDNA  (H146.PacBio.hs1_SIRV_Sequin.sorted.bam)
   primary alignments on examined contigs (after QC-fail / duplicate / MAPQ filters): 1,256,973; examined 227,789 (sampling fraction 0.1814); minimap2 strand search from @PG: f; ts:A used: False
   sampling: 1,665,089 mapped records in the index; 0.6620 of 19,500 records probed at 39 positions are examinable primary alignments -> about 1,102,346
   [all]
     motif      reads     227,789  decisive     166,584 ( 73.1%)  consistent     166,457  reversed       127  conflict        9  reversed share 0.0762% (95% CI 0.0641%-0.0907%)
     tail       reads     227,789  decisive     216,472 ( 95.0%)  consistent     216,417  reversed        55  conflict      161  reversed share 0.0254% (95% CI 0.0195%-0.0331%)
     combined   reads     227,789  decisive     219,541 ( 96.4%)  consistent     219,425  reversed       116  conflict      141  reversed share 0.0528% (95% CI 0.0441%-0.0634%)
     annotation reads     227,789  decisive     169,037 ( 74.2%)  consistent     167,504  reversed     1,533  conflict   30,613  reversed share 0.9069% (95% CI 0.8628%-0.9532%)
     agreement motif vs tail: 163,446 of 163,515 reads with both decisive (99.9578%)
     agreement combined vs annotation: 165,631 of 166,625 reads with both decisive (99.4035%)
   [genome]
     motif      reads     183,765  decisive     132,430 ( 72.1%)  consistent     132,304  reversed       126  conflict        8  reversed share 0.0951% (95% CI 0.0799%-0.1133%)
     tail       reads     183,765  decisive     172,687 ( 94.0%)  consistent     172,632  reversed        55  conflict      157  reversed share 0.0318% (95% CI 0.0245%-0.0414%)
     combined   reads     183,765  decisive     175,579 ( 95.5%)  consistent     175,463  reversed       116  conflict      140  reversed share 0.0661% (95% CI 0.0551%-0.0792%)
     annotation reads     183,765  decisive     129,300 ( 70.4%)  consistent     127,767  reversed     1,533  conflict   28,317  reversed share 1.1856% (95% CI 1.1281%-1.2461%)
     junctions 904,761: canonical on the implied strand 898,583; canonical on the opposite strand 270; non-canonical 5,908
     agreement motif vs tail: 129,470 of 129,538 reads with both decisive (99.9475%)
     agreement combined vs annotation: 125,956 of 126,950 reads with both decisive (99.2170%)
   [spikein]
     ... (same layout as [genome])
   VERDICT H146_cDNA: pass  (combined vote: reversed 116 of 219,541 decisive reads = 0.0528%, 95% CI 0.0441%-0.0634%)
   fractions of the 227,789 examined reads: sense 0.9633, antisense 0.0005, undetermined 0.0362 (no or conflicting evidence)
   LIBRARY ORIENTATION H146_cDNA: forward-stranded (+): reads are in RNA (sense) orientation, as strand-aware tools assume. Nothing to do.
```

**`PREFIX.<label>.per_read.tsv.gz`** (with `--per-read`): `read_id contig start0 flag group mate motif ts tail combined annotation
n_junc_plus n_junc_minus n_junc_other left_T_tail right_A_tail`

Exit codes: `0` done (warnings, e.g. a BAM without examinable reads, go to stderr); `2` input error (message on stderr, before any read
is examined); `3` a BAM failed `--fail-on`.

## Validation

Data: 7 human cell lines (BioProject PRJNA1171488) × PacBio Iso-Seq / ONT direct RNA, minimap2 2.31 `-u f`, chrX plus ERCC / SIRV /
Sequin spike-ins.

- **Baseline: 14 correctly oriented libraries, every read.**

  | library | primary alignments | decisive | reversed | `s` | verdict |
  |---|---:|---:|---:|---:|---|
  | H146 PacBio | 1,256,973 | 1,211,711 | 620 | 0.051% | pass |
  | H146 dRNA | 959,430 | 921,926 | 503 | 0.055% | pass |
  | H211 PacBio | 1,384,588 | 1,338,475 | 717 | 0.054% | pass |
  | H211 dRNA | 746,871 | 706,216 | 550 | 0.078% | pass |
  | H2228 PacBio | 1,986,710 | 1,954,431 | 558 | 0.029% | pass |
  | H2228 dRNA | 857,458 | 818,781 | 532 | 0.065% | pass |
  | H526 PacBio | 2,597,577 | 2,545,211 | 1,087 | 0.043% | pass |
  | H526 dRNA | 1,187,669 | 1,137,850 | 634 | 0.056% | pass |
  | H69 PacBio | 1,398,565 | 1,353,463 | 706 | 0.052% | pass |
  | H69 dRNA | 842,296 | 791,828 | 701 | 0.089% | pass |
  | HCC827 PacBio | 2,567,292 | 2,516,662 | 634 | 0.025% | pass |
  | HCC827 dRNA | 859,281 | 818,286 | 495 | 0.060% | pass |
  | SHP77 PacBio | 2,367,300 | 2,317,428 | 828 | 0.036% | pass |
  | SHP77 dRNA | 755,821 | 717,384 | 531 | 0.074% | pass |

  `s` = 0.025%-0.089% (PacBio 0.025%-0.054%, dRNA 0.055%-0.089%), all `pass`. On the spike-ins, whose strand is known, the combined vote
  found 0 reversed reads in the sampled H146 PacBio library (43,962 decisive). The background comes from the genome: alignment errors next
  to introns, genomic A-runs at read ends, non-canonical introns.
- **Positive control.** 200,000 chrX reads of one cell line (HCC827) per platform; 0 / 5 / 10 / 25 / 50% of them reverse-complemented and
  re-aligned with the original minimap2 command (`-u f`). The true share below is among reads with evidence.

  | platform | reads flipped | true share among decisive reads | `s` (combined vote) | verdict |
  |---|---:|---:|---:|---|
  | PacBio | 0% | 0.0000 | 0.0004 | pass |
  | PacBio | 5% | 0.0494 | 0.0497 | mixed |
  | PacBio | 10% | 0.0984 | 0.0985 | mixed |
  | PacBio | 25% | 0.2476 | 0.2473 | mixed |
  | PacBio | 50% | 0.4978 | 0.4968 | unoriented |
  | dRNA | 0% | 0.0000 | 0.0005 | pass |
  | dRNA | 5% | 0.0414 | 0.0393 | mixed |
  | dRNA | 10% | 0.0835 | 0.0791 | mixed |
  | dRNA | 25% | 0.2128 | 0.2010 | mixed |
  | dRNA | 50% | 0.4486 | 0.4229 | unoriented |

  PacBio is recovered within 0.001. In dRNA, about 6% of the flipped reads with a combined vote are still called `consistent` (tail-less reads
  fall back to the biased motif vote, see How it works), so `s` reads slightly low (0.423 for a true 0.449); the verdict is unchanged.
  Flipped dRNA reads also align less often: 199,620 reads examined at 0%, 185,741 at 50%.
- **`ts:A` with `-u b`.** 50,000 reads of the 25% mix per platform re-aligned with `-u b`.
  `ts:A` alone gave `s` = 0.253 (PacBio) and 0.219 (dRNA); on the same reads the tail vote gave 0.247 and 0.221 and the motif vote
  (unbiased with `-u b`) 0.250 and 0.218. Combined: 0.248 and 0.222, verdict `mixed` for both.
- **Synthetic tests.** `tests/test_strand_qc.py` builds small BAM / CRAM files with known answers for every rule (each motif, tail
  edge cases, clips, filters, work-unit boundaries, paired-end mates, every verdict boundary, input errors) and checks every read and
  every summary row: `python tests/test_strand_qc.py` (650 checks, about two minutes).

## Limitations

- **Evidence comes from untrimmed tails and spliced reads.**
  - A library of unspliced, tail-trimmed reads gives `unknown`.
  - A library made mostly of single-exon transcripts gives few votes. Check `decisive` in the output.
- **A tail is read only from a soft clip at the very end of the read.** A hard clip outside it means the read end is not in SEQ, so no
  tail vote.
- **Non-canonical introns** do not vote. A small background of "reversed" reads is normal: alignment errors next to an intron, genomic
  A-runs at read ends, or real CT-AC-like non-canonical introns. Measured background: below 0.1%, see Validation.
- **The splice-motif vote is biased with `-u f`** (see How it works). It is used only for reads without a tail or `ts:A` vote.
- **Paired-end short reads** are reported per mate, and the verdict applies to each mate separately. For example, mate 1 of a dUTP
  library is `antisense` by design. The tool is designed for single-end long reads.
- **The FASTA must be the alignment reference.** Contig names and lengths are checked against the BAM header, and a mismatch stops the
  run. A compressed FASTA must be bgzip-compressed with `.fai` and `.gzi`.
- **Sampling.**
  - `--max-reads` needs a BAM index. The index counts all mapped records, secondary and supplementary included, so `strand_qc` estimates
    the share of primary alignments from 500 records at each of 40 positions spread over the examined contigs (in proportion to their
    mapped counts): the geometric mean of a pooled estimate (tends low) and a read-density-weighted one (tends high). It then samples
    about `--max-reads` of them. The sample size is therefore approximate (157,934-227,789 reads for `--max-reads 200000`, i.e. 0.79-1.14x in Validation).
  - Sampling saves the vote computation but not the decompression: every record of the examined contigs is still decoded.
  - Without an index one worker reads the whole file, every read is examined, and contigs left out by `--exclude-regex` are decoded too
    (and then skipped).
  - A CRAM index has no read counts: CRAM files are processed in parallel, but every read is examined.

## Version

1.1.0

- 1.1.0: combined vote tail → `ts:A` → motif (was motif first); thresholds 0.02 / 0.30 / 0.98 (were 0.05 / 0.30 / 0.95); sense /
  antisense / undetermined fractions and the library line; CRAM files are examined (1.0.0 examined 0 reads of an indexed CRAM);
  `--max-reads` sample size corrected; a verdict line for every BAM; input checks before any work; exact tail scan without a window.
- 1.0.0: first release.
