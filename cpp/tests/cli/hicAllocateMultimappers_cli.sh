#!/usr/bin/env bash
# Command line behaviour of hicAllocateMultimappers and its agreement with the original
# mHi-C (github.com/yezhengSTAT/mHiC, MIT licence), which is the oracle of the model.
#
# The fixture (fixtures/sv_multimap) is a synthetic library: two copies of a segmental duplication
# on chrA, a repeat family on chrC and a reciprocal translocation chrA/chrB (cpp/tests/README of the
# generator is the scratch script gen_synth.py of the sv-multimap work; the reads carry their truth in
# the name). expected_oracle.* were written by mHi-C steps 4, 5 and 6 (python 3.10, scipy 1.11, bin
# size 20000, 60 spline bins) from the validPairs file this tool writes with --mhicDirectory.
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. The unique bin pair counts and the multi read bin pairs (step 4) equal the original byte for byte.
#  3. With the prior of the original (--priorFile) the posteriors (steps 6) equal the original byte for
#     byte, at --threads 1 and 4.
#  4. The prior fitted here (step 5) covers the same distances as the original and stays within a factor
#     of 4 of it (the knots of the spline can differ from FITPACK, see the tool page).
#  5. With --junctions the allocation table equals the stored one at --threads 1 and 4, and the BAM
#     files are identical for both thread counts.
#  6. A missing mate file and a file that is not a BAM fail.
#
# Usage: hicAllocateMultimappers_cli.sh <hicAllocateMultimappers binary> <fixture directory>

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
common=(--binSize 20000 --splineBins 60)

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicAllocateMultimappers\"'"

mkdir -p "$work/mhic"
"$tool" -s "$m1" "$m2" -o "$work/a" "${common[@]}" --mhicDirectory "$work/mhic" --noBam > "$work/out.txt" 2> "$work/err.txt"
expect "step 4: unique bin pair counts equal mHi-C" \
    cmp -s "$work/mhic/sample.validPairs.binPairCount.uni" "$fixtures/expected_oracle.binPairCount.uni"
expect "step 4: multi read bin pairs equal mHi-C" \
    cmp -s "$work/mhic/sample.validPairs.MULTI.binPair.multi" "$fixtures/expected_oracle.binPair.multi"

for threads in 1 4; do
    "$tool" -s "$m1" "$m2" -o "$work/p$threads" "${common[@]}" --priorFile "$fixtures/oracle_prior.tsv" --noBam \
        --threads $threads > /dev/null 2> "$work/err.txt"
    expect "step 6: posteriors with the prior of mHi-C equal mHi-C (threads=$threads)" \
        cmp -s "$work/p$threads.posteriors.tsv" "$fixtures/expected_oracle.posteriors.tsv"
done

# Step 5. The knots of the smoothing spline can differ from those of the original in some cases (see
# docs/tools/hicAllocateMultimappers.md); the fit has to cover the same distances and stay within a factor of 4.
expect "step 5: the fitted prior covers the distances of the prior of mHi-C within a factor of 4" bash -c "
paste '$work/a.prior.tsv' '$fixtures/oracle_prior.tsv' | awk -F'\t' '
    \$1 != \$3 { bad = 1 }
    { r = \$2 / \$4; if (r < 0.25 || r > 4) bad = 1 }
    END { exit (bad || NR < 10) }'"

for threads in 1 4; do
    "$tool" -s "$m1" "$m2" -o "$work/d$threads" "${common[@]}" --priorFile "$fixtures/oracle_prior.tsv" \
        --junctions "$fixtures/lib.junctions.tsv" --threads $threads > "$work/out$threads.txt" 2> "$work/err.txt"
    expect "derivative prior: allocations equal the stored table (threads=$threads)" \
        cmp -s "$work/d$threads.allocations.tsv" "$fixtures/expected_derivative.allocations.tsv"
    expect "derivative prior: posteriors equal the stored table (threads=$threads)" \
        cmp -s "$work/d$threads.posteriors.tsv" "$fixtures/expected_derivative.posteriors.tsv"
done
expect "the BAM files do not depend on the number of threads" \
    bash -c "cmp -s '$work/d1.mate1.bam' '$work/d4.mate1.bam' && cmp -s '$work/d1.mate2.bam' '$work/d4.mate2.bam'"
expect "standard output reports the junctions used" grep -q '^junctions_used	2$' "$work/out1.txt"

expect "a missing mate file fails" bash -c "! '$tool' -s '$m1' '$work/none.bam' -o '$work/x' 2> '$work/err.txt'"
expect "a mate file that is not a BAM fails" bash -c "! '$tool' -s '$m1' '$fixtures/lib.junctions.tsv' -o '$work/x' --noBam 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
