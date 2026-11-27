#!/usr/bin/env python3
"""Independent checks of a merged-variant VCF (needs pysam).

  check_mnv.py MERGED PHASED REFERENCE ALIGNMENTS CONTIG

PHASED is the phased VCF of the same run. For every merged record this checks,
without using any code of the Rust tool:

* REF matches the reference;
* each component is a PASS record of the phased VCF with that genotype;
* heterozygous components share the record's phase set;
* each haplotype of the record spells the same sequence as the components
  applied to the reference;
* no other PASS variant changes bases inside the record;
* no variant appears in two records, and records do not overlap;
* DP and AD of records made only of substitutions, recounted base by base.
"""

import collections
import re
import sys

import pysam

merged_path, phased_path, fasta_path, aln_path, contig = sys.argv[1:6]
fasta = pysam.FastaFile(fasta_path)
reference = fasta.fetch(contig).upper()

phased = {}
for line in pysam.BGZFile(phased_path):
    if line.startswith(b"#"):
        continue
    f = line.decode().rstrip("\n").split("\t")
    if f[0] != contig or f[6] != "PASS":
        continue
    fmt = dict(zip(f[8].split(":"), f[9].split(":")))
    phased[int(f[1])] = (f[3], f[4].split(","), fmt["GT"], fmt.get("PS", "."))


def trimmed(pos, ref, alt):
    """(start, end, replacement) in 0-based coordinates; suffix trimmed first."""
    start = pos - 1
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, start = ref[1:], alt[1:], start + 1
    return start, start + len(ref), alt


def apply(lo, hi, changes):
    out, at = [], lo
    for start, end, alt in sorted(changes):
        assert start >= at, "overlapping changes on one haplotype"
        out.append(reference[at:start] + alt)
        at = end
    out.append(reference[at:hi])
    return "".join(out)


problems = collections.Counter()
examples = {}


def problem(kind, record):
    problems[kind] += 1
    examples.setdefault(kind, str(record).rstrip())


counted = collections.Counter()
bam = pysam.AlignmentFile(aln_path, reference_filename=fasta_path)
records = list(pysam.VariantFile(merged_path))
used = collections.Counter()
for rec in records:
    sample = rec.samples[0]
    pos0, ref = rec.pos - 1, rec.ref
    if reference[pos0 : pos0 + len(ref)] != ref:
        problem("REF mismatch", rec)
    raw = dict(item.split("=", 1) for item in str(rec).rstrip("\n").split("\t")[7].split(";"))
    components = []
    for item in raw["COMPONENTS"].split(","):
        p, r, alts, gt = item.split(":")
        p = int(p)
        used[p] += 1
        source = phased.get(p)
        if source is None or source[0] != r:
            problem("component not a PASS record", rec)
            continue
        if re.split(r"[|/]", source[2]) != re.split(r"[|/]", gt):
            problem("component genotype differs from phased VCF", rec)
        a, b = (int(x) for x in re.split(r"[|/]", source[2]))
        if a != b:
            if "|" not in source[2] or str(sample.get("PS")) != source[3]:
                problem("heterozygous component in another phase set", rec)
        components.append((p, r, [r] + source[1], (a, b)))

    haplotypes = []
    for h in (0, 1):
        changes = [
            trimmed(p, r, alleles[g[h]]) for p, r, alleles, g in components if g[h]
        ]
        haplotypes.append(changes)
    lo = min([pos0] + [c[0] for hap in haplotypes for c in hap]) - 3
    hi = max([pos0 + len(ref)] + [c[1] for hap in haplotypes for c in hap]) + 3
    gt = sample["GT"]
    for h in (0, 1):
        allele = rec.alleles[gt[h]]
        expected = reference[lo:pos0] + allele + reference[pos0 + len(ref) : hi]
        if apply(lo, hi, haplotypes[h]) != expected:
            problem("haplotype sequence differs", rec)

    changed = [c for hap in haplotypes for c in hap]
    first, last = min(c[0] for c in changed), max(c[1] for c in changed)
    names = {c[0] for c in components}
    for p in range(first - 60, last + 1):
        source = phased.get(p + 1)
        if source is None or p + 1 in names:
            continue
        for g in set(re.split(r"[|/]", source[2])) - {"0", "."}:
            s, e, _ = trimmed(p + 1, source[0], source[1][int(g) - 1])
            if s < last and first < e:
                problem("PASS variant inside the record left out", rec)

    # Recount records made only of substitutions (indels need the repeat-aware
    # anchors of the tool). A read must have the bases next to the record
    # aligned; one with an indel between them only counts towards DP.
    if any(
        len(alleles[a]) != len(r) for _, r, alleles, g in components for a in g
    ):
        continue
    fragments = {}
    for read in bam.fetch(contig, pos0, pos0 + len(ref)):
        if read.flag & 0x704 or read.mapq < 20 or read.query_sequence is None:
            continue
        where = {r: q for q, r in read.get_aligned_pairs(matches_only=True)}
        wanted = range(pos0 - 1, pos0 + len(ref) + 1)
        if wanted[0] not in where or wanted[-1] not in where:
            continue
        inner = range(where[wanted[0]] + 1, where[wanted[-1]])
        if any(read.query_qualities[i] < 10 for i in inner):
            continue
        gapless = all(r in where for r in wanted) and len(inner) == len(ref)
        seq = "".join(read.query_sequence[i] for i in inner) if gapless else None
        seen = rec.alleles.index(seq) if seq in rec.alleles else -1
        if fragments.setdefault(read.query_name, seen) != seen:
            fragments[read.query_name] = None
    values = [v for v in fragments.values() if v is not None]
    dp = len(values)
    ad = [values.count(i) for i in range(len(rec.alleles))]
    counted["records"] += 1
    off = max([abs(dp - sample["DP"])] + [abs(x - y) for x, y in zip(ad, sample["AD"])])
    counted["identical" if off == 0 else "within 2" if off <= 2 else "further apart"] += 1
    if off:
        examples.setdefault(
            "recount differs" if off <= 2 else "recount further apart",
            f"{str(rec).rstrip()}  recount DP={dp} AD={ad}",
        )

reach = 0
for rec in records:
    if rec.pos <= reach:
        problem("overlapping records", rec)
    reach = max(reach, rec.pos + len(rec.ref) - 1)
for rec in records:
    items = str(rec).split("\t")[7].split("COMPONENTS=")[1].split(";")[0].split(",")
    if any(used[int(item.split(":")[0])] > 1 for item in items):
        problem("variant in more than one record", rec)

print(f"records: {len(records)}, components: {sum(used.values())}")
print(f"recount of substitution-only records: {dict(counted)}")
print(f"problems: {dict(problems) or 'none'}")
for kind, text in examples.items():
    print(f"  example [{kind}]: {text}")
sys.exit(1 if problems else 0)
