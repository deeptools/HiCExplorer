#!/usr/bin/env bash
# hicStructuralVariantHaplotype search modes and resources (docs/sv_resources_spec.md section 6) on the synthetic
# library of fixtures/sv_haplo (s1.bam, s1.phased.vcf, s1.junctions.tsv, s1.events.vcf).
#
#  1. Without the options the table and the standard error stream are those of the run before.
#  2. restrict: the events outside the intervals are skipped; the rows of the others are those of
#     the run without intervals; the table does not depend on the threads.
#  3. relax: all events and rows as without intervals, with the columns in_region and
#     in_problem_region.
#  4. --regionMinSupport lowers --minSupport for a junction with a breakend in an interval.
#  5. A BED file with chromosomes that are not in the header, --regionMinSupport without intervals
#     and an unknown resource fail.
#
# Usage: hicStructuralVariantHaplotype_resources_cli.sh <hicStructuralVariantHaplotype binary> <fixture directory>

set -u
tool=$1
fx=$2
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

base=(--bam "$fx/s1.bam" --phasedVcf "$fx/s1.phased.vcf" --junctions "$fx/s1.junctions.tsv" --eventsVcf "$fx/s1.events.vcf")
printf 'chr3\t50000\t50200\nchr2\t60700\t60900\n' > "$work/a.bed"
printf 'chr2\t60100\t60300\n' > "$work/problem.bed"
printf 'chrZ\t10\t20\n' > "$work/wrong.bed"

# 1.
"$tool" "${base[@]}" -o "$work/plain.tsv" > "$work/plain.out" 2> "$work/plain.err"
expect "no option: the table equals the expected table" cmp -s "$work/plain.tsv" "$fx/expected_s1_default.tsv"
expect "no option: nothing on the standard error stream" test ! -s "$work/plain.err"

# 2.
for t in 1 4; do
    "$tool" "${base[@]}" --regionsFile "$work/a.bed" --threads "$t" -o "$work/r$t.tsv" > "$work/r$t.out" 2> "$work/r$t.err"
done
expect "restrict: three events (both breakends of J4, del_chr2_60800)" bash -c "[ \$(grep -c '^J4\\|^del_chr2_60800' '$work/r1.tsv') -eq 3 ] && [ \$(awk -F'\\t' 'NF>10' '$work/r1.tsv' | tail -n +2 | wc -l) -eq 3 ]"
expect "restrict: the standard output counts the events" grep -q '^events 3, assigned 3' "$work/r1.out"
expect "restrict: the standard error stream reports the skipped events" grep -q '15 events outside the intervals were skipped' "$work/r1.err"
expect "restrict: the rows equal the rows of the run without intervals" \
    bash -c "cmp -s <(awk -F'\\t' 'NF>10' '$work/r1.tsv' | tail -n +2 | cut -f1-18) <(grep -F -f <(cut -f1 '$work/r1.tsv' | tail -n +2 | grep -v '^\$\\|^#') '$work/plain.tsv' | awk -F'\\t' 'NF>10' | cut -f1-18)"
expect "restrict: the header ends with in_region" bash -c "head -1 '$work/r1.tsv' | grep -q 'ct_h2.in_region\$'"
expect "restrict: the table does not depend on the threads" cmp -s "$work/r1.tsv" "$work/r4.tsv"

# 3.
"$tool" "${base[@]}" --regionsFile "$work/a.bed" --problemFile "$work/problem.bed" --regionsMode relax -o "$work/relax.tsv" > "$work/relax.out" 2> /dev/null
expect "relax: all events, the first 18 columns equal the run without intervals" \
    bash -c "cmp -s <(cut -f1-18 '$work/relax.tsv' | head -19) <(cut -f1-18 '$work/plain.tsv' | head -19)"
expect "relax: the cis/trans block equals the run without intervals" \
    bash -c "cmp -s <(sed -n '/^#cis/,\$p' '$work/relax.tsv') <(sed -n '/^#cis/,\$p' '$work/plain.tsv')"
expect "relax: the header ends with in_region and in_problem_region" bash -c "head -1 '$work/relax.tsv' | grep -q 'ct_h2.in_region.in_problem_region\$'"
expect "relax: in_region for J4 and del_chr2_60800 only" \
    bash -c "[ \$(awk -F'\\t' 'NF>10 && \$19==1' '$work/relax.tsv' | cut -f1 | grep -c '^J4\\|^del_chr2_60800') -eq 3 ] && [ \$(awk -F'\\t' 'NF>10 && \$19==1' '$work/relax.tsv' | wc -l) -eq 3 ]"
expect "relax: in_problem_region for the junctions J1 and J5 through chr2:60200" \
    bash -c "[ \$(awk -F'\\t' 'NF>10 && \$20==1' '$work/relax.tsv' | wc -l) -eq 4 ]"

# 4.
"$tool" "${base[@]}" --minSupport 8 -o "$work/s8.tsv" > /dev/null 2>&1
"$tool" "${base[@]}" --minSupport 8 --regionMinSupport 3 --regionsFile "$work/a.bed" --regionsMode relax -o "$work/s3.tsv" > /dev/null 2>&1
expect "minSupport 8: the junction J4 (support 6 and 3) is not used" bash -c "! grep -q 'chr3:50100R' '$work/s8.tsv'"
expect "regionMinSupport 3: the two junctions with a breakend in the interval are used" bash -c "[ \$(awk -F'\\t' 'NF>10' '$work/s3.tsv' | grep -c 'chr3:50100R') -eq 4 ]"

# 5.
expect "a BED file with other chromosomes fails" \
    bash -c "! '$tool' ${base[*]} --regionsFile '$work/wrong.bed' -o '$work/x.tsv' 2> '$work/err.txt' && grep -q 'wrong.bed' '$work/err.txt'"
expect "--regionMinSupport without intervals fails" \
    bash -c "! '$tool' ${base[*]} --regionMinSupport 2 -o '$work/x.tsv' 2> '$work/err.txt' && grep -q 'needs intervals' '$work/err.txt'"
expect "an unknown resource fails" bash -c "! '$tool' ${base[*]} --resources no_such_resource -o '$work/x.tsv' 2> /dev/null"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
