#!/usr/bin/env bash
# Command line behaviour of hicFindJunctions, and its agreement with the
# prototype it ports: the expected tables in fixtures/sv_junctions were written
# by caller/call_junctions.py of the Hi-C discarded reads work on the same
# synthetic library (split reads with two and three pieces on both strands,
# soft and hard clipped supplementary records, ligation motifs, restriction
# sites, duplicates, soft clips; see tests/equiv_cpp_junctions.py there).
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. enzyme arima with clip realignment equals the prototype's table, at
#     --threads 1 and 4 and for several task sizes (byte identical).
#  3. enzyme none without clip realignment equals the prototype's table.
#  4. A BAM without index, an unknown region and an unknown enzyme fail.
#
# Usage: hicFindJunctions_cli.sh <hicFindJunctions binary> <fixture directory>

set -u
tool=$1
fixtures=$2
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
failures=0

expect() {
    local description=$1
    shift
    if "$@"; then
        echo "ok: $description"
    else
        echo "FAILED: $description"
        failures=$((failures + 1))
    fi
}

bam=$fixtures/split.bam
ref=$fixtures/synthetic.fa

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicFindJunctions\"'"

for threads in 1 4; do
    for chunk in 8000000 3000; do
        out=$work/arima_t${threads}_c${chunk}.tsv
        "$tool" -b "$bam" -r "$ref" -o "$out" --enzyme arima --clipWindow 20000 --minSupport 1 \
            --threads $threads --chunkSize $chunk 2> "$work/err.txt"
        expect "arima clip20000 threads=$threads chunk=$chunk equals the prototype" \
            cmp -s "$out" "$fixtures/expected_arima_clip20000.tsv"
    done
done

"$tool" -b "$bam" -r "$ref" -o "$work/none.tsv" --enzyme none --threads 2 2> "$work/err.txt"
expect "enzyme none equals the prototype" cmp -s "$work/none.tsv" "$fixtures/expected_none.tsv"

cp "$bam" "$work/noindex.bam"
expect "a BAM without index fails" bash -c "! '$tool' -b '$work/noindex.bam' -r '$ref' -o '$work/x.tsv' 2> '$work/err.txt'"
expect "an unknown region fails" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --regions chrZ 2> '$work/err.txt'"
expect "an unknown enzyme is refused" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --enzyme ecori 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
