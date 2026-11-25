#!/usr/bin/env bash
# The search modes of hicFindSmallVariants (docs/sv_resources_spec.md) on the synthetic library of
# fixtures/sv_small (see hicFindSmallVariants_cli.sh).
#
# Checks:
#  1. Without any new option the table is that of the release (expected_arima.tsv).
#  2. restrict: only the events that start in an interval are reported, with the counts of the
#     default search; in_region is appended; a read over two intervals counts once (split
#     intervals equal the union); threads and task size do not change the table.
#  3. relax: --regionMinSupport lowers --minSupport inside the intervals only.
#  4. Problem regions are flagged, --dropProblemRegions removes the events.
#  5. The failures.
#
# Usage: hicFindSmallVariants_resources_cli.sh <hicFindSmallVariants binary> <fixture directory>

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
common=(-b "$bam" -r "$ref" --enzyme arima)
run() { # name, then the options; the output is $work/name.tsv
    local name=$1
    shift
    "$tool" "${common[@]}" -o "$work/$name.tsv" "$@" 2> "$work/$name.err"
}
# rows of the default table that start in chrB:2000-6000 or chrA:8000-15000
in_regions() { awk -F'\t' 'NR>1 && (($1=="chrB" && $2>=2000 && $2<6000) || ($1=="chrA" && $2>=8000 && $2<15000))' "$1"; }

printf 'chrB\t2000\t6000\nchrA\t8000\t15000\n' > "$work/s.bed"
printf 'chrB\t2000\t2300\nchrB\t2300\t2400\nchrB\t2400\t6000\n' > "$work/touch.bed"
printf 'chrB\t2000\t2200\nchrB\t2230\t6000\n' > "$work/gap.bed"
printf 'chrB\t2000\t6000\n' > "$work/union.bed"
printf 'chrB\t0\t10000\n' > "$work/problem.bed"
printf '2\t0\t100\n' > "$work/ucsc.bed"

# ---- 1. nothing new, nothing changed
run plain
expect "without new options the table equals the release's" cmp -s "$work/plain.tsv" "$fixtures/expected_arima.tsv"

# ---- 2. restrict
run restrict --regionsFile "$work/s.bed"
expect "restrict appends in_region" bash -c "[ \"\$(head -1 '$work/restrict.tsv' | cut -f12)\" = in_region ]"
expect "restrict reports the events that start in the intervals, with the counts of the default search" \
    bash -c "diff <(tail -n +2 '$work/restrict.tsv' | cut -f1-11) <(awk -F'\t' 'NR>1 && ((\$1==\"chrB\" && \$2>=2000 && \$2<6000) || (\$1==\"chrA\" && \$2>=8000 && \$2<15000))' '$work/plain.tsv' | cut -f1-11) > /dev/null"
expect "restrict reports at least ten events, all marked in_region" \
    bash -c "[ \"\$(tail -n +2 '$work/restrict.tsv' | awk -F'\t' '\$12==1' | wc -l)\" = \"\$(tail -n +2 '$work/restrict.tsv' | wc -l)\" ] && [ \"\$(tail -n +2 '$work/restrict.tsv' | wc -l)\" -ge 10 ]"
run gap --regionsFile "$work/gap.bed"
run union --regionsFile "$work/union.bed"
expect "a gap of 30 bp between two intervals loses no event of the union that starts in an interval" \
    bash -c "diff <(tail -n +2 '$work/gap.tsv' | cut -f1-11) <(awk -F'\t' 'NR>1 && !(\$2>=2200 && \$2<2230)' '$work/union.tsv' | cut -f1-11) > /dev/null"
run touch --regionsFile "$work/touch.bed"
expect "touching intervals are merged: the table equals that of the union" cmp -s "$work/touch.tsv" "$work/union.tsv"
for threads in 1 4; do
    run restrict_t$threads --regionsFile "$work/gap.bed" --threads $threads --chunkSize 100
done
expect "threads and task size do not change the restricted table" cmp -s "$work/restrict_t1.tsv" "$work/restrict_t4.tsv"
expect "the intervals are logged" grep -q "s.bed" "$work/restrict.err"

# ---- 3. relax and the lowered threshold
run relax --regionsFile "$work/s.bed" --regionsMode relax --minSupport 8 --regionMinSupport 2
expect "relax lowers --minSupport inside the intervals only" \
    bash -c "diff <(tail -n +2 '$work/relax.tsv' | cut -f1-11) <(awk -F'\t' 'NR>1 && (\$6>=8 || ((\$1==\"chrB\" && \$2>=2000 && \$2<6000) || (\$1==\"chrA\" && \$2>=8000 && \$2<15000)))' '$work/plain.tsv' | cut -f1-11) > /dev/null"
expect "relax marks the events that start in an interval" \
    bash -c "[ \"\$(tail -n +2 '$work/relax.tsv' | awk -F'\t' '\$12==1' | wc -l)\" = \"\$(tail -n +2 '$work/relax.tsv' | awk -F'\t' '(\$1==\"chrB\" && \$2>=2000 && \$2<6000) || (\$1==\"chrA\" && \$2>=8000 && \$2<15000)' | wc -l)\" ]"
run nolower --regionsFile "$work/s.bed" --regionsMode relax --minSupport 8
run support8 --minSupport 8
expect "without --regionMinSupport the thresholds are the same inside and outside" \
    bash -c "diff <(cut -f1-11 '$work/nolower.tsv') <(cut -f1-11 '$work/support8.tsv') > /dev/null"
run minlength --regionsFile "$work/s.bed" --regionsMode relax --minLength 50 --regionMinSupport 2
run minlength_plain --minLength 50
expect "--regionMinSupport does not change --minLength" \
    bash -c "diff <(cut -f1-11 '$work/minlength.tsv') <(cut -f1-11 '$work/minlength_plain.tsv') > /dev/null"

# ---- 4. problem regions
run problem --problemFile "$work/problem.bed"
run dropped --problemFile "$work/problem.bed" --dropProblemRegions
expect "problem regions add in_problem_region and change no event" \
    bash -c "[ \"\$(head -1 '$work/problem.tsv' | cut -f12)\" = in_problem_region ] && cmp -s <(cut -f1-11,13-14 '$work/problem.tsv') '$work/plain.tsv'"
expect "events that start in a problem region are flagged" \
    bash -c "[ \"\$(tail -n +2 '$work/problem.tsv' | awk -F'\t' '\$12==1' | wc -l)\" = \"\$(tail -n +2 '$work/plain.tsv' | awk -F'\t' '\$1==\"chrB\" && \$2<10000' | wc -l)\" ]"
expect "--dropProblemRegions removes exactly them" \
    bash -c "diff <(tail -n +2 '$work/problem.tsv' | awk -F'\t' '\$12==0' | cut -f1-12) <(tail -n +2 '$work/dropped.tsv' | cut -f1-12) > /dev/null"
run both --regionsFile "$work/s.bed" --problemFile "$work/problem.bed"
expect "intervals and problem regions give both columns, in this order" \
    bash -c "[ \"\$(head -1 '$work/both.tsv' | cut -f12-13)\" = 'in_region	in_problem_region' ]"

# ---- 5. failures
expect "--regions together with intervals in restrict mode is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionsFile '$work/s.bed' --regions chrA 2> '$work/err.txt' && grep -q 'regionsMode relax' '$work/err.txt'"
expect "--regions with relax limits the search" \
    bash -c "'$tool' ${common[*]} -o '$work/r.tsv' --regionsFile '$work/s.bed' --regionsMode relax --regions chrB 2> /dev/null && [ -z \"\$(tail -n +2 '$work/r.tsv' | awk -F'\t' '\$1==\"chrA\"')\" ]"
expect "--regionMinSupport without intervals is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionMinSupport 1 2> '$work/err.txt' && grep -q 'needs intervals' '$work/err.txt'"
expect "a BED with the naming of another assembly is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionsFile '$work/ucsc.bed' 2> '$work/err.txt' && grep -q 'ucsc.bed' '$work/err.txt'"
expect "a negative --regionMinSupport is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionsFile '$work/s.bed' --regionMinSupport -1 2> /dev/null"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
