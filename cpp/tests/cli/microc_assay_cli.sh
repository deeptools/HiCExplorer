#!/usr/bin/env bash
# Command line behaviour of --assay microc (Micro-C, Omni-C) of hicFindJunctions, hicFindSmallVariants
# and hicMoleculeWalks on the synthetic library of fixtures/sv_microc (make_fixture.py there):
#  * a junction at the identical base pair in several independent molecules (different outer ends and
#    mates) is genomic; 400 scattered ligations give no call,
#  * a molecule whose two mates read the same junction counts once (exact_molecules 3 where the other
#    assay counts 4 distinct molecules),
#  * the output is byte-identical for every thread count and task size,
#  * --assay hic (the default) is unchanged, and the microc-only options need --assay microc,
#  * a small deletion seen as soft clips is genomic in hicFindSmallVariants, and the walks mark the
#    called junction as genomic (=) and every other split as a ligation (~).
#
# Usage: microc_assay_cli.sh <bin directory> <fixture directory>

set -u
bin=$1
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
bam=$fixtures/microc.bam
ref=$fixtures/synthetic.fa
fj=$bin/hicFindJunctions

for threads in 1 4; do
    for chunk in 8000000 5000; do
        "$fj" -b "$bam" -r "$ref" --assay microc -o "$work/m_t${threads}_c${chunk}.tsv" --threads $threads \
            --chunkSize $chunk 2> "$work/err.txt"
    done
done
expect "microc output is identical for 1 and 4 threads and two task sizes" bash -c \
    "cmp -s '$work/m_t1_c8000000.tsv' '$work/m_t4_c8000000.tsv' && cmp -s '$work/m_t1_c8000000.tsv' '$work/m_t1_c5000.tsv' && cmp -s '$work/m_t1_c8000000.tsv' '$work/m_t4_c5000.tsv'"
m=$work/m_t1_c8000000.tsv
expect "the table has the assay columns" bash -c "sed -n 2p '$m' | grep -q 'exact_molecules.position_spread.partner_loci.multi_joint_molecules.ligation_expected.p_recurrence.q_recurrence.assay_class.cluster_molecules\$'"
expect "poly-G pieces are masked in microc mode (no call at chrA:55000)" bash -c \
    "! awk -F'\t' '\$1==\"chrA\" && \$2>=54990 && \$2<=55010' '$m' | grep -q ."
"$fj" -b "$bam" -r "$ref" --assay microc --polyGMask off -o "$work/g_off.tsv" --threads 2 2> "$work/err.txt"
expect "--polyGMask off keeps the poly-G junction" bash -c "awk -F'\t' '\$1==\"chrA\" && \$2>=54990 && \$2<=55010 && \$13>=3' '$work/g_off.tsv' | grep -q ."
expect "two calls: the deletion and the translocation, both genomic" bash -c \
    "[ \$(grep -vc '^#' '$m') -eq 3 ] && awk -F'\t' 'NR>2 && \$20!=\"genomic\"{bad=1} END{exit bad}' '$m'"
expect "deletion chrA:9999 L - chrA:20000 R has 5 exact molecules" bash -c \
    "awk -F'\t' '\$1==\"chrA\" && \$2==9999 && \$5==20000 && \$13==5 && \$20==\"genomic\"{f=1} END{exit !f}' '$m'"
expect "a molecule with both mates on the translocation counts once (exact 3, support_dedup 4)" bash -c \
    "awk -F'\t' '\$1==\"chrA\" && \$2==11999 && \$4==\"chrB\" && \$5==5000 && \$13==3 && \$8==4 && \$21==3{f=1} END{exit !f}' '$m'"

"$fj" -b "$bam" -r "$ref" --assay microc --keepLigation --minSupport 1 -o "$work/keep.tsv" --threads 2 2> "$work/err.txt"
expect "--keepLigation also writes the ligation clusters" bash -c \
    "[ \$(awk -F'\t' 'NR>2 && \$20==\"ligation\"' '$work/keep.tsv' | wc -l) -gt 100 ]"
"$fj" -b "$bam" -r "$ref" --assay microc --nullCurve "$work/null.tsv" --assaySummary "$work/summary.txt" \
    -o "$work/x.tsv" --threads 2 2> "$work/err.txt"
expect "null curve and summary are written" bash -c \
    "grep -q rho_independent '$work/null.tsv' && grep -q multi_joint_rate_of_split_pairs '$work/summary.txt'"

"$fj" -b "$bam" -r "$ref" --enzyme none --minSupport 2 -o "$work/h1.tsv" --threads 2 2> "$work/err.txt"
"$fj" -b "$bam" -r "$ref" --enzyme none --minSupport 2 --assay hic -o "$work/h2.tsv" --threads 2 2> "$work/err.txt"
expect "--assay hic equals the default" cmp -s "$work/h1.tsv" "$work/h2.tsv"
expect "--assay hic counts a pair with the junction in both mates once (support_dedup 3)" bash -c \
    "awk -F'\t' '\$1==\"chrA\" && \$2==11999 && \$5==5000 && \$8==3{f=1} END{exit !f}' '$work/h1.tsv'"
"$fj" -b "$bam" -r "$ref" --enzyme none --minSupport 2 --countMolecules outerEnds -o "$work/h3.tsv" --threads 2 2> "$work/err.txt"
expect "--countMolecules outerEnds counts it twice (support_dedup 4, the counting of the first version of the tool)" bash -c \
    "awk -F'\t' '\$1==\"chrA\" && \$2==11999 && \$5==5000 && \$8==4{f=1} END{exit !f}' '$work/h3.tsv'"
expect "--matrix needs --assay microc" bash -c "! '$fj' -b '$bam' -r '$ref' --matrix x.cool -o '$work/y2.tsv' 2> /dev/null"
expect "microc-only options need --assay microc" bash -c "! '$fj' -b '$bam' -r '$ref' --assayFDR 0.05 -o '$work/y.tsv' 2> /dev/null"

# small variants
sv=$bin/hicFindSmallVariants
"$sv" -b "$bam" -r "$ref" --assay microc --minSupport 2 -o "$work/s.tsv" --threads 2 2> "$work/err.txt"
expect "small deletion chrA:50000 DEL 150 is genomic with 4 clip molecules" bash -c \
    "awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if(\$i==\"assay_class\")c=i} \$1==\"chrA\" && \$2==50000 && \$3==\"DEL\" && \$4==150 && \$6==4 && \$c==\"genomic\"{f=1} END{exit !f}' '$work/s.tsv'"
expect "no other small event is reported" bash -c "[ \$(grep -vc '^chrom' '$work/s.tsv') -eq 1 ]"
"$sv" -b "$bam" -r "$ref" --assay microc --minSupport 2 -o "$work/s4.tsv" --threads 4 --chunkSize 7000 2> "$work/err.txt"
expect "small variant output is identical for 4 threads and another task size" cmp -s "$work/s.tsv" "$work/s4.tsv"
"$sv" -b "$bam" -r "$ref" --enzyme none --minSupport 2 -o "$work/sh1.tsv" 2> "$work/err.txt"
"$sv" -b "$bam" -r "$ref" --enzyme none --minSupport 2 --assay hic -o "$work/sh2.tsv" 2> "$work/err.txt"
expect "small variants --assay hic equals the default" cmp -s "$work/sh1.tsv" "$work/sh2.tsv"
expect "small variants --assay hic counts a pair with the event in both mates once (support 4)" bash -c \
    "awk -F'\t' '\$1==\"chrA\" && \$2==50000 && \$3==\"DEL\" && \$4==150 && \$6==4{f=1} END{exit !f}' '$work/sh1.tsv'"
"$sv" -b "$bam" -r "$ref" --enzyme none --minSupport 2 --countMolecules outerEnds -o "$work/sh3.tsv" 2> "$work/err.txt"
expect "small variants --countMolecules outerEnds counts it twice (support 5)" bash -c \
    "awk -F'\t' '\$1==\"chrA\" && \$2==50000 && \$3==\"DEL\" && \$4==150 && \$6==5{f=1} END{exit !f}' '$work/sh3.tsv'"

# walks
wk=$bin/hicMoleculeWalks
"$wk" --bam "$bam" --assay microc --junctions "$m" -o "$work/w" --threads 2 2> "$work/err.txt"
expect "walks: only the 9 reads of the two called junctions have a genomic edge" bash -c \
    "[ \$(gzip -dc '$work/w.walks.tsv.gz' | awk '\$3 ~ /=/' | wc -l) -eq 9 ]"
expect "walks: a scattered ligation is a ligation edge" bash -c "gzip -dc '$work/w.walks.tsv.gz' | grep -q '^LIG_1.*~'"
expect "walks: --assay microc needs --junctions" bash -c "! '$wk' --bam '$bam' --assay microc -o '$work/w2' 2> /dev/null"

# insertions: the option exists and the motif tests are off
expect "hicFindInsertions knows --assay" bash -c "'$bin/hicFindInsertions' --help | grep -q -- '--assay'"

exit $((failures > 0))
