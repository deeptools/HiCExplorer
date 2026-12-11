#!/usr/bin/env bash
# hicChainStructuralVariants search modes and resources (docs/sv_resources_spec.md section 6) on the synthetic
# library of fixtures/sv_haplo (chain1.bam, chain1.calls.tsv): four chains C1 to C4.
#
#  1. Without the options the tables and the standard error stream are those of the run before.
#  2. restrict: only the chains with a junction that has a breakend in an interval, with their
#     links; the rows are those of the run without intervals; independent of the threads.
#  3. relax: all chains and links as without intervals, plus the columns in_region and
#     in_problem_region.
#  4. --regionMinSupport lowers --minSupport for a junction with a breakend in an interval.
#  5. A BED file with chromosomes that are not in the header, --regionMinSupport without intervals
#     and an unknown resource fail.
#
# Usage: hicChainStructuralVariants_resources_cli.sh <hicChainStructuralVariants binary> <fixture directory>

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

base=(--contactBam "$fx/chain1.bam" --calls "$fx/chain1.calls.tsv")
printf 'chr2\t100000\t100100\nchr4\t150000\t150500\n' > "$work/a.bed"
printf 'chr5\t200000\t200100\n' > "$work/problem.bed"
printf 'chrZ\t10\t20\n' > "$work/wrong.bed"

# 1.
"$tool" "${base[@]}" -o "$work/plain" > "$work/plain.out" 2> "$work/plain.err"
expect "no option: the links equal the expected table" cmp -s "$work/plain.links.tsv" "$fx/expected_chain_default.links.tsv"
expect "no option: the chains equal the expected table" cmp -s "$work/plain.chains.tsv" "$fx/expected_chain_default.chains.tsv"
expect "no option: nothing on the standard error stream" test ! -s "$work/plain.err"

# 2.
for t in 1 4; do
    "$tool" "${base[@]}" --regionsFile "$work/a.bed" --problemFile "$work/problem.bed" --threads "$t" -o "$work/r$t" \
        > "$work/r$t.out" 2> "$work/r$t.err"
done
expect "restrict: the chains C2 and C3 only" bash -c "cut -f1 '$work/r1.chains.tsv' | tail -n +2 | tr '\n' ' ' | grep -q '^C2 C3 \$'"
expect "restrict: the standard output counts links and chains" grep -q 'links 2, chains 2$' "$work/r1.out"
expect "restrict: the standard error stream reports the chains left out" grep -q '2 chains outside the intervals were left out' "$work/r1.err"
expect "restrict: the rows are those of the run without intervals" \
    bash -c "cmp -s <(cut -f1-11 '$work/r1.links.tsv' | tail -n +2) <(grep -F -e 'chr1:1000000L' -e 'chr4:100000L' '$fx/expected_chain_default.links.tsv') && cmp -s <(cut -f1-4 '$work/r1.chains.tsv' | tail -n +2) <(grep -e '^C2' -e '^C3' '$fx/expected_chain_default.chains.tsv')"
expect "restrict: the headers end with in_region and in_problem_region" \
    bash -c "head -1 '$work/r1.links.tsv' | grep -q 'expected.in_region.in_problem_region\$' && head -1 '$work/r1.chains.tsv' | grep -q 'segments.in_region.in_problem_region\$'"
expect "restrict: the tables do not depend on the threads" \
    bash -c "cmp -s '$work/r1.links.tsv' '$work/r4.links.tsv' && cmp -s '$work/r1.chains.tsv' '$work/r4.chains.tsv'"

# 3.
"$tool" "${base[@]}" --regionsFile "$work/a.bed" --problemFile "$work/problem.bed" --regionsMode relax -o "$work/relax" > /dev/null 2> /dev/null
expect "relax: the links without the new columns equal the run without intervals" \
    cmp -s <(cut -f1-11 "$work/relax.links.tsv") "$fx/expected_chain_default.links.tsv"
expect "relax: the chains without the new columns equal the run without intervals" \
    cmp -s <(cut -f1-4 "$work/relax.chains.tsv") "$fx/expected_chain_default.chains.tsv"
expect "relax: in_region of the chains C1 to C4 is 0 1 1 0" bash -c "cut -f5 '$work/relax.chains.tsv' | tail -n +2 | tr '\n' ' ' | grep -q '^0 1 1 0 \$'"
expect "relax: in_problem_region of the chains is 0 0 0 1" bash -c "cut -f6 '$work/relax.chains.tsv' | tail -n +2 | tr '\n' ' ' | grep -q '^0 0 0 1 \$'"
expect "relax: in_region of the links is 0 1 0 1 0 0" bash -c "cut -f12 '$work/relax.links.tsv' | tail -n +2 | tr '\n' ' ' | grep -q '^0 1 0 1 0 0 \$'"

# 4.
printf 'chr2\t102900\t103100\n' > "$work/low.bed"
"$tool" "${base[@]}" --minSupport 10 -o "$work/s10" > /dev/null 2>&1
"$tool" "${base[@]}" --minSupport 10 --regionMinSupport 8 --regionsFile "$work/low.bed" --regionsMode relax -o "$work/s8" > /dev/null 2>&1
expect "minSupport 10: one chain (the junctions of chr4)" bash -c "[ \$(tail -n +2 '$work/s10.chains.tsv' | wc -l) -eq 1 ]"
expect "regionMinSupport 8: the junction chr2:103000 (support 8) is used, so the link and the chain through chr2:100000 appear" \
    bash -c "[ \$(tail -n +2 '$work/s8.chains.tsv' | wc -l) -eq 2 ] && grep -q 'chr2:103000L' '$work/s8.chains.tsv'"
expect "regionMinSupport 8: the other chain is unchanged" bash -c "grep -q 'chr4:100000L' '$work/s8.chains.tsv'"

# 5.
expect "a BED file with other chromosomes fails" \
    bash -c "! '$tool' ${base[*]} --regionsFile '$work/wrong.bed' -o '$work/x' 2> '$work/err.txt' && grep -q 'wrong.bed' '$work/err.txt'"
expect "--regionMinSupport without intervals fails" \
    bash -c "! '$tool' ${base[*]} --regionMinSupport 2 -o '$work/x' 2> '$work/err.txt' && grep -q 'needs intervals' '$work/err.txt'"
expect "an unknown resource fails" bash -c "! '$tool' ${base[*]} --resources no_such_resource -o '$work/x' 2> /dev/null"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
