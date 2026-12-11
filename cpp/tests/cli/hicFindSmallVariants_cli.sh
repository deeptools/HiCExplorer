#!/usr/bin/env bash
# Command line behaviour of hicFindSmallVariants, and its agreement with the
# prototype it ports: the expected tables in fixtures/sv_small were written by
# caller/call_small_indels.py of the Hi-C discarded reads work on the same
# synthetic library (CIGAR deletions and insertions, tandem and rotated
# duplications, soft clips that continue after a gap, before the clip point or
# nowhere, short clips, clips next to ligation motifs, 4 bp restriction site
# fill-ins, hard clips, duplicates, filtered flags; see tests/equiv_cpp_small.py
# there; the DUP rows of about 450 bp and longer are the exception, they count the
# reference k-mer at the junction too, see hicFindSmallVariants_longdup_cli.sh).
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. enzyme arima equals the prototype's table at --threads 1 and 4 and for
#     several task sizes (byte identical).
#  3. enzyme none with --minLength 1 --minSupport 1 equals the prototype's table.
#  4. A BAM without index, an unknown region and an unknown enzyme fail.
#
# Usage: hicFindSmallVariants_cli.sh <hicFindSmallVariants binary> <fixture directory>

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

bam=$fixtures/synthetic.bam
ref=$fixtures/synthetic.fa

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicFindSmallVariants\"'"

for threads in 1 4; do
    for chunk in 8000000 3000; do
        out=$work/arima_t${threads}_c${chunk}.tsv
        "$tool" -b "$bam" -r "$ref" -o "$out" --enzyme arima --regions chrA chrB \
            --threads $threads --chunkSize $chunk 2> "$work/err.txt"
        expect "arima threads=$threads chunk=$chunk equals the prototype" \
            cmp -s "$out" "$fixtures/expected_arima.tsv"
    done
done

"$tool" -b "$bam" -r "$ref" -o "$work/none.tsv" --enzyme none --minLength 1 --minSupport 1 \
    --regions chrA chrB --threads 2 2> "$work/err.txt"
expect "enzyme none, minLength 1, minSupport 1 equals the prototype" \
    cmp -s "$work/none.tsv" "$fixtures/expected_none_len1.tsv"

"$tool" -b "$bam" -r "$ref" -o "$work/all.tsv" --threads 2 2> "$work/err.txt"
expect "no --regions means every reference" cmp -s "$work/all.tsv" "$fixtures/expected_arima.tsv"

cp "$bam" "$work/noindex.bam"
expect "a BAM without index fails" bash -c "! '$tool' -b '$work/noindex.bam' -r '$ref' -o '$work/x.tsv' 2> '$work/err.txt'"
expect "an unknown region fails" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --regions chrZ 2> '$work/err.txt'"
expect "an unknown enzyme is refused" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --enzyme ecori 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
