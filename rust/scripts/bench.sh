#!/usr/bin/env bash
# Time tinkerhap.py against the Rust port.
#
#   VCF=in.vcf.gz BAM=in.bam bench.sh [REGION]
#                            REGION defaults to chr20; "all" = whole genome
#
# Prints one tab-separated row per run:
#   region  outputs  program  input  threads  seconds  cpu%  peak_GiB
#
# Environment (required):
#   VCF, BAM                    inputs
# Environment (optional):
#   CRAM                        also time the Rust port on this CRAM
#   REFERENCE                   FASTA of the CRAM (required with CRAM)
#   THREADS_LIST                Rust thread counts (default "1 2 4 8 16";
#                               empty = no Rust runs)
#   MODES                       "vcf" (VCF only) and/or "vcf+bam"
#   PYTHON=0                    skip the Python runs
#   REPEAT                      runs per configuration, fastest reported (1)
#   WORK                        scratch directory for outputs (default: bench/
#                               in the cargo target directory)
#   RUST_BIN                    program location
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
target=${CARGO_TARGET_DIR:-$repo/rust/target}
: "${VCF:?set VCF to the input VCF}"
: "${BAM:?set BAM to the input BAM}"
CRAM=${CRAM:-}
REFERENCE=${REFERENCE:-}
if [[ -n $CRAM ]]; then
    : "${REFERENCE:?set REFERENCE to the FASTA of the CRAM}"
fi
THREADS_LIST=${THREADS_LIST-"1 2 4 8 16"}
MODES=${MODES:-"vcf vcf+bam"}
PYTHON=${PYTHON:-1}
REPEAT=${REPEAT:-1}
WORK=${WORK:-$target/bench}
RUST_BIN=${RUST_BIN:-$target/release/tinkerhap}

region=${1:-chr20}
region_args=()
[[ $region != all ]] && region_args=(-r "$region")
mkdir -p "$WORK/out"

# Read the inputs once so that no run pays for a cold page cache alone.
if [[ $region != all ]]; then
    samtools view -c -@ 8 "$BAM" "$region" >/dev/null
    if [[ -n $CRAM ]]; then
        samtools view -c -@ 8 -T "$REFERENCE" "$CRAM" "$region" >/dev/null
    fi
fi

printf 'region\toutputs\tprogram\tinput\tthreads\tseconds\tcpu%%\tpeak_GiB\n'

# run MODE PROGRAM INPUT THREADS COMMAND...
run() {
    local mode=$1 program=$2 input=$3 threads=$4
    shift 4
    local outputs=(-vo "$WORK/out/out.vcf.gz" -q)
    [[ $mode == vcf+bam ]] && outputs+=(-bo "$WORK/out/out.bam")
    local best=""
    for ((i = 0; i < REPEAT; i++)); do
        rm -f "$WORK"/out/*
        sync
        /usr/bin/time -o "$WORK/time" -f '%e %P %M' "$@" "${outputs[@]}" "${region_args[@]}"
        local line
        line=$(tail -1 "$WORK/time")
        if [[ -z $best ]] || awk -v a="${line%% *}" -v b="${best%% *}" 'BEGIN{exit !(a<b)}'; then
            best=$line
        fi
    done
    read -r secs cpu kb <<<"$best"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$region" "$mode" "$program" "$input" \
        "$threads" "$secs" "${cpu%\%}" "$(awk -v k="$kb" 'BEGIN{printf "%.2f", k/1048576}')"
}

for mode in $MODES; do
    if [[ $PYTHON == 1 ]]; then
        run "$mode" python bam 1 python3 -B "$repo/tinkerhap.py" -vi "$VCF" -bi "$BAM"
    fi
    for t in $THREADS_LIST; do
        run "$mode" rust bam "$t" "$RUST_BIN" -vi "$VCF" -bi "$BAM" -@ "$t"
        if [[ -n $CRAM ]]; then
            run "$mode" rust cram "$t" "$RUST_BIN" -vi "$VCF" -bi "$CRAM" -T "$REFERENCE" -@ "$t"
        fi
    done
done
rm -f "$WORK"/out/*
