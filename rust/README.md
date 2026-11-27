# TinkerHap (Rust)

A multithreaded Rust port of [`tinkerhap.py`](../tinkerhap.py) with CRAM input
and output. It runs the same read-based phasing algorithm and is meant to give
the same results as the Python tool.

## Build

Requirements: a Rust toolchain (1.82 or newer), a C compiler, and an installed
[htslib](https://github.com/samtools/htslib) (headers and `libhts`; developed
against 1.25).

```bash
cd rust
cargo build --release                       # htslib in /usr/local
HTSLIB_DIR=/opt/htslib cargo build --release # htslib elsewhere
./target/release/tinkerhap --help
```

The library path is stored in the binary, so no `LD_LIBRARY_PATH` is needed.

## Usage

All options of the Python tool work unchanged, including abbreviated long
options. See the [main README](../README.md) for their meaning.

```bash
# BAM input
tinkerhap -vi input.vcf.gz -bi input.bam -vo phased.vcf.gz -eo blocks.bed

# CRAM input and CRAM output
tinkerhap -vi input.vcf.gz -bi input.cram -T reference.fasta \
          -vo phased.vcf.gz -bo phased.cram -@ 16
```

New options:

| Option | Meaning |
|---|---|
| `-T`, `--reference FASTA` | Reference for CRAM input and output. Needed unless htslib can find it from the CRAM header, `REF_PATH` or `REF_CACHE`. |
| `-@`, `--threads N` | Worker threads (default: all CPUs). The results do not depend on it. |
| `--tmp-dir DIR` | Where temporary files go when `--bam-out` is used (default: next to the output). Allow roughly twice the size of the alignment output. |

The input VCF must be indexed (`.tbi` or `.csi`), as before.

## Merging nearby variants (MNP / complex records)

Optional, and off by default. Because phasing is read-backed, nearby variants on
the same haplotype can be combined into one record:

```bash
tinkerhap -vi input.vcf.gz -bi input.cram -T reference.fasta \
          -vo phased.vcf.gz --mnv-out merged.vcf.gz --window 2
```

It does not change phasing: the phased VCF, alignment files and BED are the same
with or without it, and the log only gains two summary lines at the end. `-vo`
is not required.

| Option | Default | Meaning |
|---|---|---|
| `--mnv-out FILE` | off | Write merged records here; needs `--reference` |
| `--window N` | 2 | Largest distance between changed bases: 1 = adjacent, 2 = one unchanged base between (1-50) |
| `--mnv-max-length N` | 50 | Longest merged REF or ALT |
| `--mnv-min-reads N` | 3 | Fragments needed for each ALT |
| `--mnv-min-fraction F` | 0.8 | Share of fragments that must support the ALTs |
| `--mnv-min-bq N` | 10 | Lowest base quality among the compared bases |

As in the Python tool, `-n` is short for `-no-pe`; it is unrelated to merging.

### Which variants are merged

- Only records whose FILTER is exactly `PASS`, with a diploid, fully called
  genotype carrying an ALT made of plain bases. Other records are ignored.
- Homozygous ALT variants, and heterozygous variants phased by this run. A phase
  set seen on a single record (reverted to the input genotype) does not count.
- Distances are measured between changed bases, after removing the bases an
  ALT shares with REF.
- Variants carried by the same haplotype are chained; a record covers every
  variant overlapping that chain, on both haplotypes. Variants on opposite
  haplotypes are never combined with each other on their own.
- Genotypes are `1|0`, `0|1`, `1|2` or `1|1`; records made only of homozygous
  variants are `1/1` with `PS=.`. A record can reduce to a plain SNV or indel
  (see `TYPE`).

A candidate (a chain of two or more usable variants on one haplotype) is
rejected, and counted in the log, when two variants overlap on one haplotype (including a homozygous SNV under a heterozygous deletion); a
`PASS` variant within the window is unphased, in another phase set or shares
its position with another record; the record would be too long or would cross
the boundary of the phased region; or the reads do not confirm it.

### DP and AD

Counted from the alignments, independently of the reads the phaser uses:

- Unmapped, secondary, QC-fail and duplicate reads are dropped; supplementary
  reads count. `-fmq` applies. At most 8000 reads, the first in file order, are
  examined per locus. This only matters in extreme-depth artefact regions, where
  `DP` is then an undercount.
- A read must have aligned bases on both sides of the record. Around indels those
  anchor bases lie beyond the surrounding repeat.
- The read sequence between the anchors must match REF or an ALT exactly;
  anything else counts in `DP` only.
- Counts are per fragment: overlapping mates count once and are dropped if they
  disagree.
- A record is kept if every ALT has at least `--mnv-min-reads` fragments and
  the ALTs make up at least `--mnv-min-fraction` of `DP` (of `DP` minus the REF
  fragments when the genotype includes REF).

There is no local realignment, so records containing indels can show lower ALT
depth than a variant caller reports. `QUAL` and `GQ` are the lowest values among
the merged variants. `INFO/COMPONENTS` lists them as `POS:REF:ALT:GT`.

A multi-allelic variant is always covered with all of its alleles, and each
variant appears in at most one record.

With BED input, overlapping or unsorted regions give duplicate or unsorted
records, as in the phased VCF.

## Outputs compared with the Python tool

Compared after decompression:

- **VCF**: identical text, header included.
- **BAM** (all four files): identical header and records, in the same order,
  with the same tag types. Compressed bytes differ.
- **Log**: identical apart from timestamps. Lines appear when a region is
  finished rather than step by step.
- **BED**: identical except the chromosome column, see below.

### Intentional differences

- The BED file names the real chromosome. The Python tool writes `chr6` on
  every line.
- It stops with an error instead of overwriting an input file with an output
  (for example `-bi x1.bam -bo x.bam`, which would create `x1.bam`).
- Errors are reported as one message with a nonzero exit status instead of a
  Python traceback. Inputs that make the Python tool fail (haploid genotypes,
  scaffold records with a missing `PS`, BED lines with fewer than four columns,
  undeclared VCF tags) also fail here.
- Unknown arguments are still ignored, now with a warning.

### CRAM

The Python tool has no reference option and always writes BAM. This port adds:

- CRAM input. Read names stored as "lossy" in a CRAM are generated from the
  **file name**, so renaming such a CRAM changes the names in the output (this
  is htslib behaviour and also affects `samtools`).
- CRAM output when `--bam-out` ends in `.cram`. Records decode to the same
  content as the BAM output, but as with any CRAM conversion `RG` moves to the
  end of the tag list and the `UR` field of the `@SQ` header lines points to the
  reference that was used.

## Behaviour kept from the Python tool

These look like bugs but are reproduced so that results match. Changing any of
them changes the output.

- Reads in the alignment output are ordered by the first heterozygous site they
  cover, not by alignment position, although the header says `SO:coordinate`.
  Run `samtools sort` before indexing them.
- Only reads covering a heterozygous site are written.
- Reads are not filtered by flags (duplicates, secondary and supplementary
  alignments take part).
- Haplotype numbers run across regions, but the number is not advanced at the
  end of a region. The last haplotype of one region and the first of the next
  share a number, and only the later one appears in the BED file.
- Scaffold phasing never applies the haplotype "flip", skips the last haplotype
  group, scores unphased reads against the second allele, and uses read indices
  from before its re-sort. It does not change the alignment output.
- A phase set seen on a single record is reverted to the input genotype; such
  records get `PS=.` when the input had no `PS`.
- `-r` coordinates are passed as 0-based half-open bounds, and `-r chr1:-500`
  means all of `chr1`.

## How it is parallelised

Regions (contigs, or BED lines) are independent apart from haplotype numbering.
Reads are loaded in parallel, in chunks, both within and across regions. The
phasing step is order-dependent and runs on one thread per region. An ordered
coordinator assigns haplotype numbers and writes the outputs.

A single region therefore scales mostly in the loading and compression steps;
a whole genome scales better.

## Performance

30x-class short-read whole genome (7.4M variants, 861M mapped reads), 16-core
machine. Inputs on NVMe, outputs on a spinning disk.

| Run | Python | Rust, 1 thread | 4 threads | 8 threads | 16 threads |
|---|---|---|---|---|---|
| chr20, VCF, BAM input | 127 s | 7.3 s | 3.7 s | 3.0 s | 2.8 s |
| chr20, VCF + BAM, BAM input | 151 s | 32 s | 14 s | 12 s | 12 s |
| Genome, VCF, BAM input | - | 285 s | 73 s | 41 s | 34 s |
| Genome, VCF, CRAM input | - | 288 s | 77 s | 46 s | 52 s |
| Genome, VCF + BAM, BAM input | 6377 s | - | 423 s | - | 324 s |
| Genome, VCF + BAM, CRAM input | - | - | 485 s | - | 336 s |

Peak memory for the genome was 15.5 GB in Python (VCF + BAM). In Rust it grows
with the thread count: about 4 GB with one thread, 6 GB with four and up to
15 GB with sixteen.

`--mnv-out` added 2-3 s to a genome run with BAM input. With CRAM input and no
alignment output it added 37 s at 16 threads and 69 s at 4, because base
qualities then have to be decoded (this alone roughly doubles CRAM decoding
time).

## Testing

```bash
cargo test
export VCF=input.vcf.gz BAM=input.bam  # inputs of the two scripts below
scripts/compare.sh NAME -r chr21      # run both tools and compare all outputs
scripts/bench.sh chr20                # time them
# check merged records independently of the Rust code (needs pysam)
scripts/check_mnv.py merged.vcf.gz phased.vcf.gz reference.fasta input.bam chr21
```

See the comments at the top of each script for the other environment variables,
such as `CRAM`, `REFERENCE` and the work directory.
