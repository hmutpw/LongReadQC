# LongReadQC

Small, standalone quality-control tools for **long-read RNA-seq** data (PacBio Iso-Seq, ONT direct RNA, ONT cDNA).

Long-read transcript tools trust their input. They assume the reads are in RNA orientation, that the alignment is what you think it
is, and that the library is what the sample sheet says. When one of these assumptions is wrong, **nothing fails**: the run finishes
and the output looks plausible. LongReadQC checks such assumptions directly from the alignment, reports a verdict with the evidence
behind it, and never changes your data.

## Contents

- [Overview](#overview)
- [Installation](#installation)
- [Modules](#modules)
  - [Module 01: strand_qc](#module-01-strand_qc) — are the reads in transcript (sense) orientation?
    - [What strand_qc checks](#what-strand_qc-checks)
    - [Why orientation matters](#why-orientation-matters)
    - [How strand_qc works](#how-strand_qc-works)
    - [Running strand_qc](#running-strand_qc)
    - [Reading the verdict](#reading-the-verdict)
    - [Output files](#output-files)
    - [Validation](#validation)
    - [Frequently asked questions](#frequently-asked-questions)
    - [Limitations](#limitations)
- [Common design principles](#common-design-principles)
- [Adding a module](#adding-a-module)
- [Repository layout](#repository-layout)
- [Versions](#versions)

## Overview

| module | question it answers | input | method in one line | version |
|---|---|---|---|---|
| [01.strand_qc](#module-01-strand_qc) | Were the reads in transcript (sense) orientation when they were aligned? | BAM / CRAM + the reference FASTA | each read votes for the gene strand from its poly(A) tail, `ts:A` tag and splice motifs; the vote is compared with the FLAG strand | 1.1.0 |

Each module lives in its own numbered folder with its own README (the full manual), tests and version. This page is the map: what
every module does, how it works, how to run it and how to read its result.

## Installation

Requires Python ≥ 3.8 and [pysam](https://github.com/pysam-developers/pysam) ≥ 0.19. No other dependencies.

```bash
git clone https://github.com/hmutpw/LongReadQC.git
cd LongReadQC
pip install pysam            # or: conda install -c bioconda pysam
python 01.strand_qc/strand_qc.py --version
```

`strand_qc.py` is a single file. If you only need that check you can download just the script:

```bash
curl -O https://raw.githubusercontent.com/hmutpw/LongReadQC/main/01.strand_qc/strand_qc.py
python strand_qc.py --version
```

## Modules

### Module 01: strand_qc

Folder: [`01.strand_qc/`](01.strand_qc/) · script: `strand_qc.py` · version 1.1.0 · full manual: [`01.strand_qc/README.md`](01.strand_qc/README.md)

#### What strand_qc checks

It checks whether the reads in a long-read RNA-seq alignment (BAM / CRAM) were in **sense (RNA) orientation** when they were aligned.
It needs only the alignment and the reference FASTA; no annotation is required.

For every BAM (every mate of paired-end data) it prints, in the style of RSeQC `infer_experiment.py`, three fractions of the examined
reads, a verdict and one line saying what the library is and what to do:

```
VERDICT H146_cDNA: pass  (combined vote: reversed 116 of 219,541 decisive reads = 0.0528%, 95% CI 0.0441%-0.0634%)
fractions of the 227,789 examined reads: sense 0.9633, antisense 0.0005, undetermined 0.0362 (no or conflicting evidence)
LIBRARY ORIENTATION H146_cDNA: forward-stranded (+): reads are in RNA (sense) orientation, as strand-aware tools assume. Nothing to do.
```

#### Why orientation matters

Most long-read transcript tools take a read's transcript strand straight from its alignment (SAM FLAG 0x10). That is correct only if
every read was written in RNA orientation **before** alignment.

| data | how reads get oriented |
|---|---|
| PacBio Iso-Seq | `lima` + `isoseq refine` (5' / 3' primers): FLNC reads are sense |
| ONT direct RNA | sequenced from the RNA itself: sense |
| ONT cDNA | **not oriented** until a tool such as pychopper or dorado primer trimming orients it |

If unoriented reads reach an aligner, about half of them are reverse-complemented and every gene gets a mirror copy on the opposite
strand. These false antisense transcripts look like genuine antisense transcription, so they are easy to mistake for a finding.
Typical causes are CCS reads used instead of FLNC, ONT cDNA without primer orientation, or BAM files from an unknown pipeline.

Run `strand_qc` once per BAM, after alignment and before any step that uses the transcript strand:

```
reads -> orient reads -> align (minimap2) -> strand_qc -> strand-aware analysis
         (lima + isoseq refine,               |
          pychopper or dorado)                v
                                    verdict: pass / mixed / unoriented / antisense / unknown
```

#### How strand_qc works

SAM stores SEQ on the genome forward strand. Features of the alignment therefore show the **gene** strand, however the read was
written. The FLAG shows how the read was written relative to the genome. `strand_qc` compares the two.

| evidence | gene on `+` | gene on `−` | which reads |
|---|---|---|---|
| poly(A) tail left in a soft clip | A-run in the **right** clip | T-run in the **left** clip | reads whose tail was not trimmed |
| minimap2 `ts:A` tag | `+` = sense | `−` = antisense | only BAMs aligned with `-u b` |
| splice motif at each intron (CIGAR `N`), read on the genome forward strand | GT-AG, GC-AG, AT-AC | CT-AC, CT-GC, GT-AT | spliced reads |

A read is **consistent** when its FLAG agrees with the gene strand its own evidence shows, and **reversed** when it does not. For a gene
on `+`, a sense read is unflipped (FLAG 0x10 not set) with an A-run on the right; a read written antisense has FLAG 0x10 set and the
same sequence in the BAM, so it is reversed. For a gene on `−`, a sense read has FLAG 0x10 set and a T-run on the left. The two motif
sets do not overlap, so each canonical intron votes for exactly one strand.

- Each read gets one **combined vote**: tail if decisive, else `ts:A`, else splice motif.
- A read with no evidence (unspliced and without a tail) is counted as `none`, never guessed, and does not enter the verdict.
- Orientation errors come from library preparation or preprocessing. They hit reads at random, whether or not a read is spliced, so the
  share measured on reads with evidence holds for the whole library.

**Why the tail goes first.** The splice-motif vote depends on how the BAM was aligned. With `minimap2 -u f`, minimap2 tries splice
signals on the read strand only; for a reverse-complemented read with sequencing errors it often shifts the junctions onto motifs that
fit the read strand, so the motif vote says "consistent" although the read is reversed. In the positive control (ONT direct RNA, `-u f`),
57–58 % of the reversed reads with a motif vote were called consistent, and a motif-first vote estimated `s` = 0.28 for a true 0.45.
The tail vote does not depend on the aligner. With `-u b`, the default of the `splice` presets, the motif vote is unbiased and `ts:A`
is informative; `strand_qc` reads the minimap2 `@PG` lines and uses `ts:A` only when every one of them shows `-u b` (`--ts auto`).

**Optional annotation cross-check.** `--gtf` adds the vote "which strand's exons does the read overlap?", the idea behind RSeQC
`infer_experiment.py`. It is reported but not used for the verdict, because genuine antisense transcription counts as "reversed" there.

#### Running strand_qc

```bash
mkdir -p qc        # the output folder must exist

# one or many BAMs; the reference FASTA must be indexed (samtools faidx)
python strand_qc.py sampleA.bam sampleB.bam -g genome.fa -o qc/strand -t 8

# names for the report, an annotation cross-check, and a non-zero exit code for pipelines
python strand_qc.py *.bam -g genome.fa -o qc/strand --labels A,B,C --gtf genes.gtf.gz --fail-on unoriented
```

Main options (`--help` lists all):

| option | default | meaning |
|---|---|---|
| `-g / --genome` | required | FASTA of the alignment reference (`.fai` index needed; also used as the CRAM reference) |
| `-o / --out` | required | output prefix; its folder must exist |
| `-t / --threads` | 1 | worker processes; work is split into 10 Mb regions, so one large BAM also uses every core |
| `--max-reads` | 200000 | sample about this many primary alignments per BAM (a hash of the read name: reproducible and independent of `--threads`); `0` = every read; needs a BAM index |
| `--contig-regex` / `--exclude-regex` | all / none | restrict the contigs examined |
| `--gtf` | none | GTF / GFF3 for the annotation cross-check |
| `--ts` | auto | `ts:A` vote: auto (only for `-u b` BAMs), on, off |
| `--min-votes` / `--pass-max` / `--unoriented-min` | 1000 / 0.02 / 0.30 | verdict thresholds |
| `--fail-on` | never | exit code 3 if a BAM is `unoriented` / `antisense` (`unoriented`), or also `mixed` (`mixed`) |
| `--per-read` | off | write one line per examined read |

Only primary alignments are examined. Secondary, supplementary and unmapped records are skipped, and by default so are QC-fail and
duplicate records. Exit codes: `0` done; `2` input error (message on stderr, before any read is examined); `3` a BAM failed `--fail-on`.
`unknown` never fails.

#### Reading the verdict

The verdict is based on `s = antisense / (sense + antisense)`, counted only over reads that carry evidence.

| verdict | `s` (default thresholds) | library | what to do |
|---|---|---|---|
| `pass` | ≤ 0.02 | forward-stranded (+) | nothing: this is what strand-aware tools assume |
| `antisense` | ≥ 0.98 | reverse-stranded (−) | reverse-complement the reads and re-align, or tell strand-aware tools the library is reverse-stranded |
| `unoriented` | 0.30 – 0.70 | not oriented | orient the reads before alignment (ONT cDNA: pychopper or dorado primer trimming; PacBio: FLNC from `lima` + `isoseq refine`, not CCS reads) and re-align; transcript strands from this BAM are not reliable |
| `mixed` | in between | partly oriented | find the cause (one run, barcode or file not oriented) before strand-aware analysis |
| `unknown` | fewer than 1,000 reads with evidence | – | not enough evidence; see [Limitations](#limitations) |

- **sense**: the read's own evidence says it is written like its RNA. **antisense**: it is the reverse complement of its RNA.
  **undetermined**: no evidence, or conflicting evidence; it does not enter the verdict.
- A correctly oriented library is far below the `pass` threshold: in the validation it sits at 0.025–0.089 %. A library with a few
  percent of unoriented reads is already `mixed`.

#### Output files

- **`PREFIX.verdict.tsv`**: one line per BAM (per mate for paired-end data), also for a BAM in which no read could be examined
  (`unknown`). Columns: `label mate verdict consistent reversed decisive reversed_share primary_seen primary_examined minimap2_u ts_used
  reads sense_fraction antisense_fraction undetermined_fraction library`. The three fractions use `reads` (examined reads of that mate)
  as denominator; `library` is `forward`, `reverse`, `unoriented`, `mixed` or `unknown`.
- **`PREFIX.summary.tsv`**: counts per BAM × group (`all`, `genome`, `spikein`) × mate × method (`motif`, `ts`, `tail`, `combined`,
  `annotation`), with a Wilson 95 % interval.
- **stdout report**: the same counts per BAM, junction counts (canonical on the implied strand, on the opposite strand, non-canonical),
  the agreement between independent votes (for example motif vs tail; the built-in self-check, close to 100 %), then the verdict, the
  three fractions and the library line.
- **`PREFIX.<label>.per_read.tsv.gz`** (with `--per-read`): one line per examined read.

#### Validation

Data: 7 human cell lines (BioProject PRJNA1171488) × PacBio Iso-Seq / ONT direct RNA, minimap2 2.31 `-u f`, chrX plus ERCC / SIRV /
Sequin spike-ins. The full tables are in the module README.

- **14 correctly oriented libraries, every read examined (19,767,831 primary alignments):** all `pass`, `s` = 0.025–0.089 %
  (PacBio 0.025–0.054 %, dRNA 0.055–0.089 %). On the spike-ins, whose strand is known, the combined vote found 0 reversed reads in the
  sampled H146 PacBio library (43,962 decisive reads).
- **Positive control:** 200,000 chrX reads per platform with 0 / 5 / 10 / 25 / 50 % reverse-complemented and re-aligned with the
  original command (`-u f`).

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

  PacBio is recovered within 0.001. In dRNA about 6 % of the flipped reads with a combined vote are still called consistent (tail-less
  reads fall back to the biased motif vote), so `s` reads slightly low; the verdict is unchanged.
- **`ts:A` with `-u b`:** 50,000 reads of the 25 % mix per platform re-aligned with `-u b` give a combined `s` of 0.248 (PacBio) and
  0.222 (dRNA), verdict `mixed` for both.
- **Synthetic tests:** 650 checks on small BAM / CRAM files with known answers (every motif, tail edge cases, clips, filters,
  work-unit boundaries, paired-end mates, every verdict boundary, input errors).

  ```bash
  cd 01.strand_qc
  python tests/test_strand_qc.py        # 650 checks, about two minutes
  ```

#### Frequently asked questions

**Does it modify my BAM?** No. It only reads the file.

**Do I need an annotation?** No. `--gtf` adds an optional cross-check that is reported but not used for the verdict.

**My BAM has no index.** It still runs, but one worker reads the whole file and every read is examined. `--max-reads` needs a BAM
index; a CRAM index has no read counts, so CRAM files are processed in parallel but always examined in full.

**The sample size is not exactly 200,000.** The index counts all mapped records, secondary and supplementary included, so the number
of primary alignments is estimated from the file. The examined count is approximate (157,934–227,789 reads for `--max-reads 200000`
on the validation files, 0.79–1.14 ×). Use `--max-reads 0` to examine every read.

**I got `unknown`.** Fewer than 1,000 reads carried evidence. Typical cases: unspliced reads whose poly(A) tail was trimmed, or a
library of mostly single-exon transcripts. Check `decisive` in the output.

**A few reads are always "reversed".** A background below 0.1 % is normal (alignment errors next to introns, genomic A-runs at read
ends, non-canonical introns).

**Can I use it on short reads?** It is designed for single-end long reads. Paired-end data are reported per mate, and mate 1 of a
dUTP library is `antisense` by design.

**Which FASTA?** The one the reads were aligned to. Contig names and lengths are checked against the BAM header, and a mismatch stops
the run. A compressed FASTA must be bgzip-compressed with `.fai` and `.gzi`.

#### Limitations

- Evidence comes from untrimmed tails and spliced reads. A library of unspliced, tail-trimmed reads gives `unknown`; a library made
  mostly of single-exon transcripts gives few votes.
- A tail is read only from a soft clip at the very end of the read. A hard clip outside it means the read end is not in SEQ, so there is
  no tail vote.
- Non-canonical introns do not vote.
- The splice-motif vote is biased with `-u f` (see [How strand_qc works](#how-strand_qc-works)); it is used only for reads without a tail
  or `ts:A` vote.
- Sampling saves the vote computation but not the decompression: every record of the examined contigs is still decoded.

The module README has the complete list.

## Common design principles

- **Read-only.** The tools never filter, trim, move or rewrite reads. A QC result is a report, not an edit.
- **Evidence from the read itself.** A call is built from information the read carries (poly(A) tail, splice motifs, aligner tags), not
  from an annotation that may share the same bias.
- **A verdict plus its evidence.** Every verdict comes with counts, confidence intervals and an independent self-check.
- **Never guess.** A read without evidence is counted as undetermined and left out of the verdict.
- **Reproducible.** Sampling is a hash of the read name, so it does not depend on the number of threads.
- **Few dependencies.** Python ≥ 3.8 and pysam ≥ 0.19.
- **Tested against known answers.** Each module ships a test suite built on small synthetic files with known results, and is validated on
  real libraries and on positive controls.

## Adding a module

A module is a numbered folder (`01.`, `02.`, …) with its own `README.md`, its own version number and a `tests/` folder. Its section on
this page follows the same outline as Module 01: what it checks, why it matters, how it works, how to run it, how to read the verdict,
output files, validation, frequently asked questions and limitations. Add one row to the [Overview](#overview) table and one row to
[Versions](#versions).

## Repository layout

```
LongReadQC/
├── README.md                 this page
└── 01.strand_qc/
    ├── README.md             full manual: evidence, options, output, validation, limitations
    ├── strand_qc.py          the tool (single file)
    └── tests/
        └── test_strand_qc.py synthetic test suite
```

## Versions

| module | version | notes |
|---|---|---|
| `01.strand_qc` | 1.1.0 | combined vote tail → `ts:A` → splice motif; sense / antisense / undetermined fractions and a library line; CRAM files examined; a verdict line for every BAM |

The change history of each module is at the end of its README.
