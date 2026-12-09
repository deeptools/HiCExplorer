#!/usr/bin/env bash
# The search modes and resources of hicAllocateMultimappers (docs/sv_resources_spec.md, section 6) on the
# synthetic library of fixtures/sv_multimap (chrA 6 Mb with a segmental duplication, chrB 6 Mb, chrC 4 Mb with a
# repeat family; junctions chrA:3010000 L / chrB:5000000 R with 30 molecules).
#
# Checks:
#  1. Without a new option the allocation table equals the one of the run before (no column added).
#  2. Intervals in relax mode: the first 12 columns are those of the run without intervals, the column in_region
#     is added. In restrict mode the pairs with in_region 0 get the status outside_regions, the others are
#     allocated, the unique contacts (prior) are those of the run without intervals, and the output does not
#     depend on the number of threads (tables and BAM files). The mates of the pairs outside stay as they are.
#  3. Problem regions: the column in_problem_region equals in_region of the same file as an interval file;
#     --dropProblemRegions gives the status problem_region to exactly those pairs and allocates no other pair
#     differently from the run that only flags.
#  4. --regionMinSupport lowers --minSupport of a junction with a breakend in an interval and of no other.
#  5. Failures: --regionMinSupport without intervals, --dropProblemRegions without problem regions, a BED file of
#     another naming, an unknown resource name.
#
# Usage: hicAllocateMultimappers_resources_cli.sh <hicAllocateMultimappers binary> <fixture directory>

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

m1=$fixtures/lib.mate1.bam
m2=$fixtures/lib.mate2.bam
common=(-s "$m1" "$m2" --binSize 20000 --splineBins 60)
run() {  # run <prefix> <extra options...>
    local prefix=$1
    shift
    "$tool" "${common[@]}" -o "$work/$prefix" "$@" > "$work/$prefix.out" 2> "$work/$prefix.err"
}

printf 'chrC\t0\t4000000\n' > "$work/chrC.bed"
printf 'chrA\t3009000\t3011000\n' > "$work/breakend.bed"
printf 'chrZ\t0\t1000\n' > "$work/wrong.bed"

run base
expect "without options the table has the 12 columns of the release" \
    bash -c "head -n 1 '$work/base.allocations.tsv' | awk -F'\t' '{ exit NF != 12 }'"

# 2. intervals
run relax --regionsFile "$work/chrC.bed" --regionsMode relax
expect "relax: the table has the column in_region" \
    bash -c "head -n 1 '$work/relax.allocations.tsv' | awk -F'\t' '{ exit !(NF == 13 && \$13 == \"in_region\") }'"
expect "relax: the first 12 columns equal the run without intervals" \
    bash -c "cut -f1-12 '$work/relax.allocations.tsv' | cmp -s - '$work/base.allocations.tsv'"
expect "relax: the prior and the posteriors equal the run without intervals" \
    bash -c "cmp -s '$work/relax.prior.tsv' '$work/base.prior.tsv' && cmp -s '$work/relax.posteriors.tsv' '$work/base.posteriors.tsv'"
inside=$(awk -F'\t' 'NR > 1 && $13 == 1' "$work/relax.allocations.tsv" | wc -l)
outside=$(awk -F'\t' 'NR > 1 && $13 == 0' "$work/relax.allocations.tsv" | wc -l)
expect "relax: some pairs have a candidate in the interval and some have not ($inside, $outside)" \
    bash -c "test $inside -gt 100 && test $outside -gt 100"

for threads in 1 4; do
    run restrict$threads --regionsFile "$work/chrC.bed" --threads $threads
done
expect "restrict: the pairs without a candidate in the interval are outside_regions" \
    bash -c "paste <(cut -f1,13 '$work/relax.allocations.tsv') <(cut -f1,5 '$work/restrict1.allocations.tsv') |
             awk -F'\t' 'NR > 1 { if (\$1 != \$3) bad = 1; if ((\$2 == 0) != (\$4 == \"outside_regions\")) bad = 1 } END { exit bad || NR < 2 }'"
expect "restrict: the number of outside_regions pairs is the number of pairs with in_region 0 ($outside)" \
    test "$(awk -F'\t' 'NR > 1 && $5 == "outside_regions"' "$work/restrict1.allocations.tsv" | wc -l)" -eq "$outside"
expect "restrict: the pairs in the interval are allocated as often as without the restriction" \
    test "$(awk -F'\t' 'NR > 1 && $13 == 1 && $5 == "allocated"' "$work/restrict1.allocations.tsv" | wc -l)" -eq \
         "$(awk -F'\t' 'NR > 1 && $13 == 1 && $5 == "allocated"' "$work/relax.allocations.tsv" | wc -l)"
expect "restrict: the prior is the prior of the run without intervals (the unique contacts are all used)" \
    cmp -s "$work/restrict1.prior.tsv" "$work/base.prior.tsv"
expect "restrict: the posteriors are those of the pairs inside the interval only" \
    bash -c "cut -f1 '$work/restrict1.posteriors.tsv' | sort -u | while read q; do
                 awk -F'\t' -v q=\"\$q\" '\$1 == q { print \$13 }' '$work/relax.allocations.tsv'; done | sort -u | grep -qx 1 &&
             ! cut -f1 '$work/restrict1.posteriors.tsv' | sort -u | while read q; do
                 awk -F'\t' -v q=\"\$q\" '\$1 == q { print \$13 }' '$work/relax.allocations.tsv'; done | sort -u | grep -qx 0"
expect "restrict: the tables and the BAM files do not depend on the number of threads" \
    bash -c "cmp -s '$work/restrict1.allocations.tsv' '$work/restrict4.allocations.tsv' &&
             cmp -s '$work/restrict1.posteriors.tsv' '$work/restrict4.posteriors.tsv' &&
             cmp -s '$work/restrict1.mate1.bam' '$work/restrict4.mate1.bam' &&
             cmp -s '$work/restrict1.mate2.bam' '$work/restrict4.mate2.bam'"
expect "restrict: the summary counts the intervals and the pairs left out" \
    bash -c "grep -q '^region_intervals	1\$' '$work/restrict1.out' && grep -q '^pairs_multi_outside_regions	' '$work/restrict1.out'"
expect "the tool logs one line for the BED file it loaded" bash -c "test \$(wc -l < '$work/restrict1.err') -eq 1 && grep -q 'chrC.bed' '$work/restrict1.err'"

samtools=${SAMTOOLS:-$(command -v samtools || true)}
if [ -n "$samtools" ]; then
    awk -F'\t' 'NR > 1 && $5 == "outside_regions" { print $1 }' "$work/restrict1.allocations.tsv" | sort > "$work/outside_names.txt"
    for mate in 1 2; do
        input=$m1
        [ $mate = 2 ] && input=$m2
        "$samtools" view "$work/restrict1.mate$mate.bam" | awk 'NR == FNR { n[$1] = 1; next } ($1 in n)' "$work/outside_names.txt" - > "$work/out_alloc.sam"
        "$samtools" view "$input" | awk 'NR == FNR { n[$1] = 1; next } ($1 in n)' "$work/outside_names.txt" - > "$work/out_input.sam"
        expect "restrict: the records of the pairs outside the intervals are those of the input (mate $mate, $(wc -l < "$work/out_input.sam") records)" \
            bash -c "test -s '$work/out_input.sam' && cmp -s '$work/out_alloc.sam' '$work/out_input.sam'"
    done
else
    echo "skipped: records of the pairs outside the intervals (samtools not found)"
fi

# 3. problem regions
run flag --problemFile "$work/chrC.bed"
expect "problem regions: the column in_problem_region equals in_region of the same file" \
    bash -c "head -n 1 '$work/flag.allocations.tsv' | awk -F'\t' '{ exit !(NF == 13 && \$13 == \"in_problem_region\") }' &&
             cmp -s <(cut -f13 '$work/flag.allocations.tsv' | tail -n +2) <(cut -f13 '$work/relax.allocations.tsv' | tail -n +2)"
expect "problem regions: flagging changes no other column" \
    bash -c "cut -f1-12 '$work/flag.allocations.tsv' | cmp -s - '$work/base.allocations.tsv'"
run drop --problemFile "$work/chrC.bed" --dropProblemRegions
expect "problem regions: --dropProblemRegions marks exactly the flagged pairs problem_region" \
    bash -c "paste <(cut -f1,13 '$work/flag.allocations.tsv') <(cut -f1,5 '$work/drop.allocations.tsv') |
             awk -F'\t' 'NR > 1 { if ((\$2 == 1) != (\$4 == \"problem_region\")) bad = 1 } END { exit bad || NR < 2 }'"
run both --regionsFile "$work/breakend.bed" --problemFile "$work/chrC.bed" --regionsMode relax
expect "intervals and problem regions together give both columns" \
    bash -c "head -n 1 '$work/both.allocations.tsv' | awk -F'\t' '{ exit !(NF == 14 && \$13 == \"in_region\" && \$14 == \"in_problem_region\") }'"

# 4. --regionMinSupport
run junc_plain --junctions "$fixtures/lib.junctions.tsv" --minSupport 50
run junc_region --junctions "$fixtures/lib.junctions.tsv" --minSupport 50 --regionsFile "$work/breakend.bed" \
    --regionsMode relax --regionMinSupport 20
run junc_far --junctions "$fixtures/lib.junctions.tsv" --minSupport 50 --regionsFile "$work/chrC.bed" \
    --regionsMode relax --regionMinSupport 20
run junc_high --junctions "$fixtures/lib.junctions.tsv" --minSupport 50 --regionsFile "$work/breakend.bed" \
    --regionsMode relax --regionMinSupport 40
expect "no junction reaches --minSupport 50" grep -q '^junctions_used	0$' "$work/junc_plain.out"
expect "--regionMinSupport 20 admits the two junctions with a breakend in the interval" \
    grep -q '^junctions_used	2$' "$work/junc_region.out"
expect "a junction without a breakend in an interval keeps --minSupport" grep -q '^junctions_used	0$' "$work/junc_far.out"
expect "--regionMinSupport above the support of the junctions admits none" grep -q '^junctions_used	0$' "$work/junc_high.out"

# --walks with intervals: a multimapping segment of a walk (candidates chrA 3.0 Mb and 1.1 Mb) follows restrict
gzip -dc "$fixtures/lib.walks.tsv.gz" | awk -F'\t' -v OFS='\t' '
    /^#/ { print; next }
    {
        print
        if ($2 == "r369|chrA:1972263|chrA:2948758" && $4 == "m2") {
            print $1, $2, 2, "m2", "multi", "chrA", 3008758, 3008808, "+", 0, 50, 0, "chrA,+1108759,50M,0;", "-", ".", "."
        }
    }' > "$work/segment.walks.tsv"
printf 'chrA\t1000000\t1200000\n' > "$work/copy.bed"
prior=(--priorFile "$fixtures/oracle_prior.tsv")
run seg_out "${prior[@]}" --walks "$work/segment.walks.tsv" --regionsFile "$work/chrC.bed"
run seg_in "${prior[@]}" --walks "$work/segment.walks.tsv" --regionsFile "$work/copy.bed"
expect "walks and restrict: a segment without a candidate in the intervals is outside_regions" \
    bash -c "grep -q '^369.r369|chrA:1972263|chrA:2948758.2.outside_regions' '$work/seg_out.walk_allocations.tsv'"
expect "walks and restrict: a segment with a candidate in an interval is allocated" \
    bash -c "grep -q '^369.r369|chrA:1972263|chrA:2948758.2.allocated' '$work/seg_in.walk_allocations.tsv'"

# 5. failures
expect "--regionMinSupport without intervals fails" bash -c "! '$tool' ${common[*]} -o '$work/x' --noBam --regionMinSupport 2 2> '$work/e1.txt' && grep -q 'needs intervals' '$work/e1.txt'"
expect "--dropProblemRegions without problem regions fails" bash -c "! '$tool' ${common[*]} -o '$work/x' --noBam --dropProblemRegions 2> '$work/e2.txt' && grep -q 'needs problem regions' '$work/e2.txt'"
expect "a BED file with names that are not in the header fails" bash -c "! '$tool' ${common[*]} -o '$work/x' --noBam --regionsFile '$work/wrong.bed' 2> '$work/e3.txt'"
expect "an unknown resource name fails" bash -c "! '$tool' ${common[*]} -o '$work/x' --noBam --resources hg38:no_such_resource 2> '$work/e4.txt'"
expect "--help names the options" bash -c "'$tool' --help | grep -q -e '--regionsFile' && '$tool' --help | grep -q -e '--regionMinSupport' && '$tool' --help | grep -q -e '--dropProblemRegions'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
