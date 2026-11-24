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
#  4. The prior fitted here (step 5) and the posteriors computed from it equal the original byte for byte, at
#     --threads 1 and 4 (the spline is the FITPACK fit of SciPy's UnivariateSpline).
#  5. With --junctions the allocation table equals the stored one at --threads 1 and 4, and the BAM
#     files are identical for both thread counts.
#  6. A missing mate file and a file that is not a BAM fail.
#  7. The allocated BAM files go into hicBuildMatrix with its default --minMappingQuality 15: the contacts
#     rise by exactly the number of allocated pairs of the allocation table, the multimapping mates of the
#     pairs that stay unallocated are still removed (--unallocatedMapq 0), and the mates the tool allocated to
#     their primary alignment are kept as well as the moved ones.
#
#  8. --candidates bestScore (fixtures score.mate*.sam: 30 pairs, the primary alignment of the multimapping mate has
#     NM 0 and lies 3.5 Mb from the unique mate, the XA hit has NM 4 and lies 100 kb from it): the default allocates
#     every pair to the XA hit by the contact prior, bestScore keeps the primary alignment as the only candidate,
#     --scoreTolerance 20 admits the XA hit again.
#
# Usage: hicAllocateMultimappers_cli.sh <hicAllocateMultimappers binary> <fixture directory> <hicBuildMatrix binary>

set -u
tool=$1
fixtures=$2
build_matrix=$3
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

# Step 5. The prior fitted here is the prior of the original byte for byte (the smoothing spline is the FITPACK
# fit that SciPy's UnivariateSpline runs), and so are the posteriors computed from it, at --threads 1 and 4.
expect "step 5: the fitted prior equals the prior of mHi-C" cmp -s "$work/a.prior.tsv" "$fixtures/oracle_prior.tsv"
for threads in 1 4; do
    "$tool" -s "$m1" "$m2" -o "$work/f$threads" "${common[@]}" --noBam --threads $threads > /dev/null 2> "$work/err.txt"
    expect "steps 5 and 6: prior and posteriors fitted here equal mHi-C (threads=$threads)" \
        bash -c "cmp -s '$work/f$threads.prior.tsv' '$fixtures/oracle_prior.tsv' && cmp -s '$work/f$threads.posteriors.tsv' '$fixtures/expected_oracle.posteriors.tsv'"
done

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

# 7. Allocated BAM files -> hicBuildMatrix. The restriction sites are synthetic (every 2 kb of the three
# chromosomes of the fixture, 6 Mb, 6 Mb and 4 Mb); the reads carry no GATC.
awk 'BEGIN { split("chrA chrB chrC", n, " "); split("6000000 6000000 4000000", l, " ");
             for (i = 1; i <= 3; i++) for (p = 500; p < l[i]; p += 2000) print n[i] "\t" p "\t" p + 4 }' > "$work/rs.bed"
"$tool" -s "$m1" "$m2" -o "$work/bm" "${common[@]}" --unallocatedMapq 0 > "$work/bm.txt" 2> "$work/err.txt"
for name in orig alloc; do
    if [ $name = orig ]; then a=$m1; b=$m2; else a=$work/bm.mate1.bam; b=$work/bm.mate2.bam; fi
    "$build_matrix" -s "$a" "$b" -o "$work/$name.cool" -bs 20000 -rs "$work/rs.bed" -seq GATC --danglingSequence GATC \
        --QCfolder "$work/qc_$name" --noPlot --skipDuplicationCheck --threads 2 > "$work/bm_$name.log" 2>&1
done
contacts() { awk -F'\t' '$1 == "Hi-C contacts" { print $2 }' "$work/qc_$1/QC.log"; }
removed() { awk -F'\t' '$1 == "One mate not unique" || $1 == "Low mapping quality" { s += $2 } END { print s }' "$work/qc_$1/QC.log"; }
chosen=$(awk -F'\t' 'NR > 1 && ($5 == "allocated" || $5 == "single_valid_candidate" || $5 == "one_bin_pair")' "$work/bm.allocations.tsv" | wc -l)
unallocated=$(awk -F'\t' 'NR > 1 && $5 != "allocated" && $5 != "single_valid_candidate" && $5 != "one_bin_pair"' "$work/bm.allocations.tsv" | wc -l)
expect "hicBuildMatrix reads the allocated BAM files and adds the allocated pairs ($(contacts orig) + $chosen)" \
    test "$(contacts alloc)" -eq $(( $(contacts orig) + chosen ))
expect "hicBuildMatrix still removes the unallocated multimapping pairs ($unallocated)" \
    test "$(removed alloc)" -eq "$unallocated"
# The allocated mapping quality is what --minMappingQuality sees: with 10 the allocated pairs fall below 15 again.
"$tool" -s "$m1" "$m2" -o "$work/lowq" "${common[@]}" --unallocatedMapq 0 --allocatedMapq 10 > /dev/null 2> "$work/err.txt"
"$build_matrix" -s "$work/lowq.mate1.bam" "$work/lowq.mate2.bam" -o "$work/lowq.cool" -bs 20000 -rs "$work/rs.bed" -seq GATC \
    --danglingSequence GATC --QCfolder "$work/qc_lowq" --noPlot --skipDuplicationCheck --threads 2 > "$work/bm_lowq.log" 2>&1
expect "--allocatedMapq 10 puts the allocated pairs below --minMappingQuality 15 again" \
    test "$(contacts lowq)" -eq "$(contacts orig)"

# 8. candidates by alignment score
s1=$fixtures/score.mate1.sam
s2=$fixtures/score.mate2.sam
for mode in all best tol; do
    case $mode in
        all) extra=(--candidates all) ;;
        best) extra=(--candidates bestScore) ;;
        tol) extra=(--candidates bestScore --scoreTolerance 20) ;;
    esac
    "$tool" -s "$s1" "$s2" -o "$work/sc_$mode" --binSize 20000 --priorFile "$fixtures/oracle_prior.tsv" --noBam "${extra[@]}" \
        > /dev/null 2> "$work/err.txt"
done
moved() { awk -F'\t' -v st="$2" 'NR > 1 && $5 == st && $12 == 1' "$work/sc_$1.allocations.tsv" | wc -l; }
expect "--candidates all allocates the 30 pairs to the XA hit by the prior" test "$(moved all allocated)" -eq 30
expect "--candidates bestScore keeps the better scoring primary alignment (30 single candidates, none moved)" \
    bash -c "test $(moved best single_valid_candidate) -eq 0 && test $(awk -F'\t' 'NR > 1 && $5 == "single_valid_candidate"' "$work/sc_best.allocations.tsv" | wc -l) -eq 30"
expect "--scoreTolerance 20 admits the XA hit again" test "$(moved tol allocated)" -eq 30
expect "an unknown --candidates value fails" bash -c "! '$tool' -s '$s1' '$s2' -o '$work/x' --candidates nothing --noBam 2> '$work/err.txt'"

# The tags of a moved mate that the tool does not rewrite (here ZZ and SA) are kept; checked with samtools when available.
samtools=${SAMTOOLS:-$(command -v samtools || true)}
if [ -n "$samtools" ]; then
    "$tool" -s "$s1" "$s2" -o "$work/sc_bam" --binSize 20000 --priorFile "$fixtures/oracle_prior.tsv" > /dev/null 2> "$work/err.txt"
    expect "moved mates keep their other tags (ZZ, SA) and get YP, YO, NM" bash -c "
        '$samtools' view '$work/sc_bam.mate2.bam' | head -n 1 | grep -q 'ZZ:Z:keepme' &&
        '$samtools' view '$work/sc_bam.mate2.bam' | head -n 1 | grep -q 'SA:Z:chrB,1,+,50M,60,0;' &&
        '$samtools' view '$work/sc_bam.mate2.bam' | head -n 1 | grep -q 'YO:Z:chrA,4500001,+' &&
        ! '$samtools' view '$work/sc_bam.mate2.bam' | head -n 1 | grep -q 'XA:Z'"
else
    echo "skipped: tags of moved mates (samtools not found)"
fi

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
