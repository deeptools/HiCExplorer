#!/usr/bin/env bash
# Command line behaviour of hicPrepareVariantBam, and its agreement with the
# pipeline it ports: the expected records in fixtures/sv_prepare were written
# by prototype/hic_pairs_for_calling.py | samtools fixmate -m | samtools sort |
# samtools markdup -s (samtools 1.21) of the Hi-C discarded reads work on the same
# synthetic mates (normal and trans pairs, duplicate families with equal and
# different scores, clipped duplicates, unmapped mates with and without
# position, secondary and supplementary records, QC fail, reads without
# qualities, alignments past the chromosome end, existing mate tags; see
# tests/equiv_cpp_small.py there).
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. The BAM is byte identical at --threads 1 and 4 and with a sort that spills
#     (--sortMemory 1), and has an index.
#  3. With samtools (environment variable SAMTOOLS or on the PATH): the records
#     equal the prototype's and the statistics equal samtools markdup -s.
#  4. A missing mate file fails.
#
# Usage: hicPrepareVariantBam_cli.sh <hicPrepareVariantBam binary> <fixture directory>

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

m1=$fixtures/synth_m1.bam
m2=$fixtures/synth_m2.bam

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicPrepareVariantBam\"'"

"$tool" --mate1 "$m1" --mate2 "$m2" -o "$work/t1.bam" --threads 1 --metrics "$work/t1.txt" 2> "$work/err.txt"
"$tool" --mate1 "$m1" --mate2 "$m2" -o "$work/t4.bam" --threads 4 --tmpDir "$work" 2> "$work/err.txt"
"$tool" --mate1 "$m1" --mate2 "$m2" -o "$work/spill.bam" --threads 2 --sortMemory 1 --tmpDir "$work" 2> "$work/err.txt"
expect "threads 1 and 4 give the same file" cmp -s "$work/t1.bam" "$work/t4.bam"
expect "a spilling sort gives the same file" cmp -s "$work/t1.bam" "$work/spill.bam"
expect "the index exists" test -s "$work/t1.bam.bai"
expect "no temporary file is left" bash -c "[ -z \"\$(ls '$work' | grep sorttmp)\" ]"

samtools=${SAMTOOLS:-$(command -v samtools || true)}
if [ -n "$samtools" ] && [ -x "$samtools" ]; then
    "$samtools" view "$work/t1.bam" > "$work/records.sam"
    expect "records equal the prototype pipeline" cmp -s "$work/records.sam" "$fixtures/expected_records.sam"
    expect "statistics equal samtools markdup -s" \
        bash -c "tail -n +2 '$work/t1.txt' | cmp -s - '$fixtures/expected_metrics_body.txt'"
else
    echo "skipped: no samtools, records not compared"
fi

expect "a missing mate file fails" bash -c "! '$tool' --mate1 '$m1' --mate2 '$work/none.bam' -o '$work/x.bam' 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
