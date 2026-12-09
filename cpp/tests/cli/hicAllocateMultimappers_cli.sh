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
#  7. --walks (molecule walk table, lib.walks.tsv.gz = one unique or multi segment per mate of this library): with
#     one unique segment per molecule (the mate) every output equals the output without --walks, the BAM files
#     included (the model reduces to that of mHi-C). A further unique segment 100 kb from the true position of
#     the multimapping mate decides four pairs that are ambiguous without it; a multimapping segment that is not
#     the primary alignment of a mate is allocated and listed in walk_allocations.tsv; the results do not depend on
#     the number of threads; a walk table of a Pore-C source reports the multi segments without alternatives
#     and fails.
#  8. The allocated BAM files go into hicBuildMatrix with its default --minMappingQuality 15: the contacts
#     rise by exactly the number of allocated pairs of the allocation table, the multimapping mates of the
#     pairs that stay unallocated are still removed (--unallocatedMapq 0), and the mates the tool allocated to
#     their primary alignment are kept as well as the moved ones.
#
#  9. --candidates bestScore (fixtures score.mate*.sam: 30 pairs, the primary alignment of the multimapping mate has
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

# 7. walks
wprior=(--priorFile "$fixtures/oracle_prior.tsv")
"$tool" -s "$m1" "$m2" -o "$work/n0" "${common[@]}" "${wprior[@]}" --threads 1 > "$work/n0.out"
for threads in 1 4; do
    "$tool" -s "$m1" "$m2" -o "$work/w$threads" "${common[@]}" "${wprior[@]}" --walks "$fixtures/lib.walks.tsv.gz" \
        --threads $threads > "$work/w$threads.out"
done
for ext in posteriors.tsv allocations.tsv prior.tsv mate1.bam mate2.bam; do
    expect "walks with one anchor per molecule: $ext equals the output without --walks" \
        cmp -s "$work/n0.$ext" "$work/w1.$ext"
done
expect "walks with one anchor per molecule: no segment is allocated on its own" \
    bash -c "[ \$(wc -l < '$work/w1.walk_allocations.tsv') -eq 1 ]"
expect "the BAM files with --walks do not depend on the number of threads" \
    bash -c "cmp -s '$work/w1.mate1.bam' '$work/w4.mate1.bam' && cmp -s '$work/w1.mate2.bam' '$work/w4.mate2.bam'"
expect "standard output reports the walk survey" grep -q '^walks_segments_multi_with_alt	866$' "$work/w1.out"

# further anchor (unique, 50 bp, 100 kb right of the true position of the multimapping mate, truth in the read name)
# and a multimapping third segment (primary 3.01 Mb, alternative 1.11 Mb) of the molecule of r369, whose only unique
# segment is mate 1 at 1.97 Mb
gzip -dc "$fixtures/lib.walks.tsv.gz" | awk -F'\t' -v OFS='\t' -v reads='r369,r1364,r1154,r1797' '
    BEGIN { n = split(reads, r, ","); for (i = 1; i <= n; i++) want[r[i]] = 1 }
    /^#/ { print; next }
    {
        print
        split($2, nm, "|")
        if (!(nm[1] in want) || $13 == ".") next
        split(($4 == "m1") ? nm[2] : nm[3], t, ":")
        print $1, $2, 2, "m2", "unique", t[1], t[2] + 100000, t[2] + 100050, "+", 0, 50, 60, ".", "-", ".", "."
    }' > "$work/extra.walks.tsv"
gzip -dc "$fixtures/lib.walks.tsv.gz" | awk -F'\t' -v OFS='\t' '
    /^#/ { print; next }
    {
        print
        if ($2 == "r369|chrA:1972263|chrA:2948758" && $4 == "m2") {
            print $1, $2, 2, "m2", "multi", "chrA", 3008758, 3008808, "+", 0, 50, 0, "chrA,+1108759,50M,0;", "-", ".", "."
        }
    }' > "$work/segment.walks.tsv"
"$tool" -s "$m1" "$m2" -o "$work/x1" "${common[@]}" "${wprior[@]}" --walks "$work/extra.walks.tsv" --threads 1 > "$work/x1.out"
"$tool" -s "$m1" "$m2" -o "$work/x4" "${common[@]}" "${wprior[@]}" --walks "$work/extra.walks.tsv" --threads 4 > /dev/null
expect "four pairs have a further anchor" grep -q '^pairs_anchor_multi_with_further_anchors	4$' "$work/x1.out"
expect "ambiguous without --walks, the further anchor allocates the pair to the true copy" bash -c "
grep -F 'r369|' '$work/n0.allocations.tsv' | grep -q 'ambiguous' &&
grep -F 'r369|' '$work/x1.allocations.tsv' | grep -q 'allocated.chrA.1970000.chrA.2950000' &&
grep -F 'r1364|' '$work/x1.allocations.tsv' | grep -q 'allocated.chrA.1030000.chrA.2010000' &&
grep -F 'r1154|' '$work/x1.allocations.tsv' | grep -q 'allocated.chrA.2930000.chrB.5470000' &&
grep -F 'r1797|' '$work/x1.allocations.tsv' | grep -q 'allocated.chrA.2950000.chrB.5310000'"
"$tool" -s "$m1" "$m2" -o "$work/xa" "${common[@]}" "${wprior[@]}" --walks "$work/extra.walks.tsv" --walkAnchors adjacent > /dev/null
expect "--walkAnchors adjacent: the further anchor next to the mate in the walk gives the same four allocations" \
    bash -c "cmp -s <(grep -E '^r(369|1364|1154|1797)\\|' '$work/x1.allocations.tsv' | cut -f1-9,11,12) <(grep -E '^r(369|1364|1154|1797)\\|' '$work/xa.allocations.tsv' | cut -f1-9,11,12)"
expect "results with further anchors do not depend on the number of threads" \
    bash -c "cmp -s '$work/x1.posteriors.tsv' '$work/x4.posteriors.tsv' && cmp -s '$work/x1.mate2.bam' '$work/x4.mate2.bam'"
"$tool" -s "$m1" "$m2" -o "$work/s1" "${common[@]}" "${wprior[@]}" --walks "$work/segment.walks.tsv" > "$work/s1.out"
expect "a multimapping segment that is not a primary mate alignment is allocated to the copy nearer to its anchor" bash -c "
awk -F'\t' 'NR > 1' '$work/s1.walk_allocations.tsv' | grep -q '^369.r369|chrA:1972263|chrA:2948758.2.allocated.2.1.1.chrA.1108758.1108808.'"
expect "the allocations of the read pairs keep their status and bin pair with that segment" \
    bash -c "cmp -s <(cut -f1-9,11,12 '$work/n0.allocations.tsv') <(cut -f1-9,11,12 '$work/s1.allocations.tsv')"
expect "a walk table of a Pore-C source reports the multi segments without alternatives and fails" bash -c "
! '$tool' -s '$m1' '$m2' -o '$work/pc' --walks '$fixtures/lib.walks_porec.tsv' > /dev/null 2> '$work/pc.err' &&
grep -q '0 of 2 multi segments carry alternative placements' '$work/pc.err'"
expect "a file that is not a walk table fails" bash -c "! '$tool' -s '$m1' '$m2' -o '$work/bad' --walks '$fixtures/lib.junctions.tsv' > /dev/null 2> '$work/bad.err'"

expect "a missing mate file fails" bash -c "! '$tool' -s '$m1' '$work/none.bam' -o '$work/x' 2> '$work/err.txt'"
expect "a mate file that is not a BAM fails" bash -c "! '$tool' -s '$m1' '$fixtures/lib.junctions.tsv' -o '$work/x' --noBam 2> '$work/err.txt'"

# 8. Allocated BAM files -> hicBuildMatrix. The restriction sites are synthetic (every 2 kb of the three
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

# 9. candidates by alignment score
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
