#!/usr/bin/env bash
# Run tinkerhap.py and the Rust port with the same arguments and compare every
# output.
#
#   VCF=in.vcf.gz BAM=in.bam compare.sh NAME [tinkerhap arguments without
#                                             input/output files...]
#
# Environment (required):
#   VCF, BAM        inputs of both runs
# Environment (optional):
#   RUST_ALN        alignment input of the Rust run, e.g. a CRAM (default: BAM)
#   REFERENCE       FASTA passed to the Rust run
#   THREADS         threads of the Rust run (default: all)
#   MNV=1           also request merged variants from the Rust run
#                   (WORK/NAME/rs/merged.vcf.gz; needs REFERENCE)
#   WORK            output root (default: compare/ in the cargo target
#                   directory); whole-genome runs need a lot of space
#   NO_BAM=1        do not request alignment output
#   OUT_EXT         extension of the VCF output (default vcf.gz)
#   REUSE_PY=1      keep existing Python results in WORK/NAME/py
#   RUST_BIN, PY    program locations
set -uo pipefail

here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
target=${CARGO_TARGET_DIR:-$repo/rust/target}
: "${VCF:?set VCF to the input VCF}"
: "${BAM:?set BAM to the input BAM}"
RUST_ALN=${RUST_ALN:-$BAM}
WORK=${WORK:-$target/compare}
RUST_BIN=${RUST_BIN:-$target/release/tinkerhap}
PY=${PY:-$repo/tinkerhap.py}
OUT_EXT=${OUT_EXT:-vcf.gz}

name=${1:?usage: compare.sh NAME [tinkerhap arguments]}
shift
dir=$WORK/$name
mkdir -p "$dir/py" "$dir/rs"

outputs() { # directory
    printf '%s\n' -vo "$1/out.$OUT_EXT" -eo "$1/out.bed" -l "$1/out.log" -q
    if [[ -z ${NO_BAM:-} ]]; then printf '%s\n' -bo "$1/out.bam"; fi
}

if [[ -z ${REUSE_PY:-} || ! -f $dir/py/status ]]; then
    rm -f "$dir"/py/*
    mapfile -t out < <(outputs "$dir/py")
    /usr/bin/time -o "$dir/py/time" -f '%e %M' \
        python3 -B "$PY" -vi "$VCF" -bi "$BAM" "${out[@]}" "$@" 2>"$dir/py/stderr"
    echo $? >"$dir/py/status"
fi

rm -f "$dir"/rs/*
mapfile -t out < <(outputs "$dir/rs")
extra=()
[[ -n ${REFERENCE:-} ]] && extra+=(--reference "$REFERENCE")
[[ -n ${THREADS:-} ]] && extra+=(--threads "$THREADS")
[[ -n ${MNV:-} ]] && extra+=(--mnv-out "$dir/rs/merged.vcf.gz")
/usr/bin/time -o "$dir/rs/time" -f '%e %M' \
    "$RUST_BIN" -vi "$VCF" -bi "$RUST_ALN" "${out[@]}" "${extra[@]}" "$@" 2>"$dir/rs/stderr"
echo $? >"$dir/rs/status"

fail=0
report() { echo "  DIFF: $1"; fail=1; }

py_status=$(<"$dir/py/status")
rs_status=$(<"$dir/rs/status")
read -r py_s py_kb < <(tail -1 "$dir/py/time")
read -r rs_s rs_kb < <(tail -1 "$dir/rs/time")
echo "== $name: python ${py_s}s ${py_kb}kB (exit $py_status) | rust ${rs_s}s ${rs_kb}kB (exit $rs_status)"

if [[ $py_status != 0 || $rs_status != 0 ]]; then
    if [[ $py_status != 0 && $rs_status != 0 ]]; then
        echo "  both fail:"
        echo "    py: $(tail -1 "$dir/py/stderr")"
        echo "    rs: $(tail -1 "$dir/rs/stderr")"
        exit 0
    fi
    tail -3 "$dir/py/stderr" "$dir/rs/stderr"
    report "exit status"
    exit 1
fi

# VCF: the full decompressed text, header included.
vcf_text() {
    case $OUT_EXT in
    bcf*) bcftools view --no-version "$1" ;;
    *.gz) bgzip -dc "$1" ;;
    *) cat "$1" ;;
    esac
}
if [[ -f $dir/py/out.$OUT_EXT ]]; then
    cmp -s <(vcf_text "$dir/py/out.$OUT_EXT") <(vcf_text "$dir/rs/out.$OUT_EXT") || report VCF
    echo "  VCF records: $(vcf_text "$dir/rs/out.$OUT_EXT" | grep -vc '^#')"
fi

# Alignments: header and records, including tag types.
if [[ -z ${NO_BAM:-} ]]; then
    for s in "" X 1 2; do
        if [[ $RUST_ALN == "$BAM" ]]; then
            cmp -s <(samtools view -h --no-PG "$dir/py/out$s.bam") \
                <(samtools view -h --no-PG "$dir/rs/out$s.bam") || report "BAM out$s"
        else
            # Headers differ between the input files; each run must copy its own.
            cmp -s <(samtools view --no-PG "$dir/py/out$s.bam") \
                <(samtools view --no-PG "$dir/rs/out$s.bam") || report "BAM out$s records"
            cmp -s <(samtools view -H --no-PG "$RUST_ALN") \
                <(samtools view -H --no-PG "$dir/rs/out$s.bam") || report "BAM out$s header"
        fi
        samtools quickcheck "$dir/rs/out$s.bam" || report "quickcheck out$s"
    done
    echo "  BAM reads: $(samtools view -c "$dir/rs/out.bam")"
fi

# BED: identical apart from the chromosome, which Python hard-codes.
cmp -s <(cut -f2- "$dir/py/out.bed") <(cut -f2- "$dir/rs/out.bed") || report BED
echo "  BED haplotypes: $(($(wc -l <"$dir/rs/out.bed") - 1)) on $(tail -n +2 "$dir/rs/out.bed" | cut -f1 | uniq | tr '\n' ' ' | cut -c1-120)"

# Log: identical apart from timestamps and the merge summary at the end.
cmp -s <(sed 's/^[0-9]*] //' "$dir/py/out.log" 2>/dev/null) \
    <(sed 's/^[0-9]*] //' "$dir/rs/out.log" 2>/dev/null | grep -v '^MNV: ') || report log
if [[ -n ${MNV:-} ]]; then
    sed -n 's/^[0-9]*] \(MNV: .*\)/  \1/p' "$dir/rs/out.log"
fi

if ((fail)); then
    echo "  FAILED"
else
    echo "  identical"
fi
exit $fail
