#!/usr/bin/env bash
# The search modes of hicFindJunctions (docs/sv_resources_spec.md) on the synthetic library of
# fixtures/sv_junctions (see hicFindJunctions_cli.sh).
#
# Checks:
#  1. Without any new option the table is that of the release (expected_arima_clip20000.tsv).
#  2. restrict: only reads of the intervals are read, a call is kept when one breakend lies in an
#     interval, the calls equal those of the default search (counts of the reads of the interval),
#     the column in_region is appended; a read over two intervals counts once (split intervals equal
#     the union), and threads and task size do not change the table.
#  3. relax: --regionMinSupport lowers --minSupport inside the intervals only, --rescueSupport too.
#  4. Problem regions are flagged and --dropProblemRegions removes the calls.
#  5. The failures: --regions with restrict, --regionMinSupport without intervals, a BED of the
#     wrong naming, a negative threshold.
#
# Usage: hicFindJunctions_resources_cli.sh <hicFindJunctions binary> <fixture directory>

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

bam=$fixtures/split.bam
ref=$fixtures/synthetic.fa
common=(-b "$bam" -r "$ref" --enzyme arima --clipWindow 20000)
run() { # name, then the options; the output is $work/name.tsv
    local name=$1
    shift
    "$tool" "${common[@]}" -o "$work/$name.tsv" "$@" 2> "$work/$name.err"
}
# rows of a table (no counter and header line) of which a breakend lies in chrA:18300-18900
in_a() { awk -F'\t' 'NR>2 && (($1=="chrA" && $2>=18300 && $2<18900) || ($4=="chrA" && $5>=18300 && $5<18900))' "$1"; }

printf 'chrA\t18300\t18900\n' > "$work/a.bed"
printf 'chrA\t18380\t18391\nchrA\t18400\t18900\n' > "$work/split.bed"
printf 'chrA\t18380\t18900\n' > "$work/union.bed"
printf 'chrA\t20000\t21000\n' > "$work/problem.bed"
printf '1\t18300\t18900\n' > "$work/ucsc.bed"

# ---- 1. nothing new, nothing changed
run plain --minSupport 1
"$tool" "${common[@]}" -o "$work/release.tsv" --minSupport 1 --threads 2 2> /dev/null
expect "without new options the table equals the release's" cmp -s "$work/release.tsv" "$fixtures/expected_arima_clip20000.tsv"

# ---- 2. restrict
run restrict --minSupport 1 --regionsFile "$work/a.bed"
expect "restrict appends in_region to the header" \
    bash -c "[ \"\$(sed -n 2p '$work/restrict.tsv' | cut -f13-)\" = in_region ]"
expect "restrict keeps the call whose breakends lie in the interval, equal to the default call" \
    bash -c "diff <(tail -n +3 '$work/restrict.tsv' | awk -F'\t' '\$2==18390' | cut -f1-10) <(awk -F'\t' '\$2==18390' <(tail -n +3 '$work/plain.tsv') | cut -f1-10) > /dev/null"
expect "every call of restrict has a breakend in the interval" \
    bash -c "[ \"\$(tail -n +3 '$work/restrict.tsv' | wc -l)\" = \"\$(tail -n +3 '$work/restrict.tsv' | awk -F'\t' '\$13==1' | wc -l)\" ] && [ \"\$(tail -n +3 '$work/restrict.tsv' | wc -l)\" -ge 1 ]"
expect "restrict calls are calls of the default search" \
    bash -c "[ -z \"\$(comm -23 <(tail -n +3 '$work/restrict.tsv' | cut -f1-6 | sort) <(tail -n +3 '$work/plain.tsv' | cut -f1-6 | sort))\" ]"
run split --minSupport 1 --regionsFile "$work/split.bed"
run union --minSupport 1 --regionsFile "$work/union.bed"
expect "a read over two intervals is read once: split intervals equal the union (also support_reads)" \
    cmp -s "$work/split.tsv" "$work/union.tsv"
for threads in 1 4; do
    run restrict_t$threads --minSupport 1 --regionsFile "$work/split.bed" --threads $threads --chunkSize 100
done
expect "threads and task size do not change the restricted table" cmp -s "$work/restrict_t1.tsv" "$work/restrict_t4.tsv"
expect "the intervals are logged" grep -q "split.bed" "$work/split.err"

# ---- 3. relax and the lowered thresholds
run relax --minSupport 5 --regionMinSupport 1 --regionsFile "$work/a.bed" --regionsMode relax
run default5 --minSupport 1
expect "relax lowers --minSupport inside the interval only" \
    bash -c "diff <(tail -n +3 '$work/relax.tsv' | cut -f1-12) <(awk -F'\t' 'NR>2 && (\$8>=5 || (\$1==\"chrA\" && \$2>=18300 && \$2<18900) || (\$4==\"chrA\" && \$5>=18300 && \$5<18900))' '$work/default5.tsv' | cut -f1-12) > /dev/null"
expect "relax marks the calls of the interval" \
    bash -c "[ \"\$(tail -n +3 '$work/relax.tsv' | awk -F'\t' '\$13==1' | wc -l)\" = \"\$(tail -n +3 '$work/relax.tsv' | awk -F'\t' '(\$1==\"chrA\" && \$2>=18300 && \$2<18900) || (\$4==\"chrA\" && \$5>=18300 && \$5<18900)' | wc -l)\" ]"
run nolower --minSupport 5 --regionsFile "$work/a.bed" --regionsMode relax
expect "without --regionMinSupport the thresholds are the same inside and outside" \
    bash -c "diff <(cut -f1-12 '$work/nolower.tsv') <(cut -f1-12 <(\"$tool\" ${common[*]} -o /dev/stdout --minSupport 5 2> /dev/null)) > /dev/null"
printf 'chrA\t19900\t20600\n' > "$work/rep.bed"
printf 'chrA\t19980\t20020\tAluSx\tSINE\tAlu\nchrA\t20490\t20510\tL1PA2\tLINE\tL1\n' > "$work/rmsk.bed"
run rescue_off --minSupport 1 --repeatBed "$work/rmsk.bed" --rescueSupport 100 --largeEvent 300 --anchorReads 1000
run rescue_on --minSupport 1 --repeatBed "$work/rmsk.bed" --rescueSupport 100 --largeEvent 300 --anchorReads 1000 \
    --regionsFile "$work/rep.bed" --regionsMode relax --regionMinSupport 8
call_class() { awk -F'\t' -v back="$2" '$1=="chrA" && $2==19999 && $5==20500 {print $(NF-back)" "$(NF-back+1)}' "$1"; }
expect "a repeat-repeat call is low confidence with a high rescue threshold" test "$(call_class "$work/rescue_off.tsv" 1)" = "low repeat_both"
expect "--regionMinSupport lowers --rescueSupport inside the interval" test "$(call_class "$work/rescue_on.tsv" 2)" = "high ."

# ---- 4. problem regions
run problem --minSupport 3 --problemFile "$work/problem.bed"
run dropped --minSupport 3 --problemFile "$work/problem.bed" --dropProblemRegions
run plain3 --minSupport 3
expect "problem regions add in_problem_region and change no call" \
    bash -c "[ \"\$(sed -n 2p '$work/problem.tsv' | cut -f13-)\" = in_problem_region ] && cmp -s <(cut -f1-12 '$work/problem.tsv') '$work/plain3.tsv'"
expect "calls with a breakend in the problem region are flagged" \
    bash -c "[ \"\$(tail -n +3 '$work/problem.tsv' | awk -F'\t' '\$13==1' | cut -f2,5 | tr '\t' ' ' | tr '\n' ';')\" = '19999 20500;20300 20872;' ]"
expect "--dropProblemRegions removes exactly them" \
    bash -c "diff <(tail -n +3 '$work/problem.tsv' | awk -F'\t' '\$13==0' | cut -f1-13) <(tail -n +3 '$work/dropped.tsv' | cut -f1-13) > /dev/null"

# ---- 4b. --assay microc: --regionMinSupport lowers --minExactMolecules inside an interval
mc=$fixtures/../sv_microc
printf 'chrA\t11900\t12100\n' > "$work/mc_a.bed"
printf 'chrB\t4000\t6000\n' > "$work/mc_b.bed"
mcall() { # name, then options: calls of the microc fixture, columns chrom1 pos1 exact_molecules assay_class
    local name=$1
    shift
    "$tool" -b "$mc/microc.bam" -r "$mc/synthetic.fa" --assay microc -o "$work/$name.tsv" "$@" 2> "$work/$name.err"
    tail -n +3 "$work/$name.tsv" | awk -F'\t' '{print $2":"$13":"$20}' | tr '\n' ' '
}
expect "microc: five exact molecules are needed, the call with three is uncertain" \
    test "$(mcall mc_5 --minExactMolecules 5)" = "9999:5:genomic 11999:3:uncertain "
expect "microc: in an interval of a breakend three molecules are enough" \
    test "$(mcall mc_5a --minExactMolecules 5 --regionsMode relax --regionsFile "$work/mc_a.bed" --regionMinSupport 3)" = "9999:5:genomic 11999:3:genomic "
expect "microc: also when the interval holds the second breakend" \
    test "$(mcall mc_5b --minExactMolecules 5 --regionsMode relax --regionsFile "$work/mc_b.bed" --regionMinSupport 3)" = "9999:5:genomic 11999:3:genomic "
expect "microc: restrict keeps the call with a breakend in the interval" \
    test "$(mcall mc_r --regionsFile "$work/mc_a.bed")" = "11999:3:genomic "
expect "microc: the table has in_region as its last column" \
    bash -c "[ \"\$(sed -n 2p '$work/mc_r.tsv' | awk -F'\t' '{print \$NF}')\" = in_region ]"

# ---- 4c. sequence mode: the pieces at the breakends against a library
awk 'BEGIN{n=0} /^>/{p=($1==">chrA")} p&&!/^>/{printf "%s", $0}' "$ref" > "$work/chrA.seq"
seqpart() { cut -c"$(( $1 + 1 ))"-"$2" "$work/chrA.seq"; }
{ echo ">pieceX class=transposon species=human"; seqpart 20400 20700
  echo ">vecY class=vector"; seqpart 19700 20000; } > "$work/lib.fa"
{ echo ">pieceX class=transposon species=mouse"; seqpart 20400 20700
  echo ">vecY class=vector"; seqpart 19700 20000; } > "$work/lib_mouse.fa"
run seq --minSupport 1 --library "$work/lib.fa"
expect "sequence mode appends the six partner columns" \
    bash -c "[ \"\$(sed -n 2p '$work/seq.tsv' | cut -f13-)\" = \$'partner_class1\tpartner_element1\tpartner_reads1\tpartner_class2\tpartner_element2\tpartner_reads2' ]"
expect "the piece right of 20500 is the transposon, the piece left of 19999 the vector" \
    bash -c "[ \"\$(awk -F'\t' '\$2==19999 && \$5==20500' '$work/seq.tsv' | cut -f13-18 | tr '\t' ' ')\" = 'vector vecY 7 transposon pieceX 7' ]"
expect "the other columns are those of the run without the library" \
    bash -c "cmp -s <(cut -f1-12 '$work/seq.tsv') '$work/plain.tsv'"
run seq_mouse --minSupport 1 --library "$work/lib_mouse.fa" --species human
expect "a transposon of another species is transposon_other_species" \
    bash -c "[ \"\$(awk -F'\t' '\$2==19999 && \$5==20500 {print \$16}' '$work/seq_mouse.tsv')\" = transposon_other_species ]"
run seq_cls --minSupport 1 --classify "$work/lib.fa"
expect "--classify names library records too" cmp -s "$work/seq.tsv" "$work/seq_cls.tsv"
for threads in 1 4; do
    run seq_t$threads --minSupport 1 --library "$work/lib.fa" --threads $threads --chunkSize 3000
done
expect "threads and task size do not change the sequence mode table" cmp -s "$work/seq_t1.tsv" "$work/seq_t4.tsv"
run seq_region --minSupport 1 --library "$work/lib.fa" --regionsFile "$work/rep.bed" --problemFile "$work/problem.bed"
expect "sequence columns come before in_region and in_problem_region" \
    bash -c "[ \"\$(sed -n 2p '$work/seq_region.tsv' | cut -f19-)\" = \$'in_region\tin_problem_region' ]"
expect "a library with a bad header field is refused" \
    bash -c "printf '>x class=nothing\nACGTACGTACGTACGTACGTACGTACGTACGT\n' > '$work/badlib.fa'; ! '$tool' ${common[*]} -o '$work/x.tsv' --library '$work/badlib.fa' 2> '$work/err.txt' && grep -q x '$work/err.txt'"
expect "the sequence mode with --assay microc is refused" \
    bash -c "! '$tool' -b '$mc/microc.bam' -r '$mc/synthetic.fa' --assay microc --library '$work/lib.fa' -o '$work/x.tsv' 2> '$work/err.txt'"

# ---- 5. failures
expect "--regions together with intervals in restrict mode is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionsFile '$work/a.bed' --regions chrA 2> '$work/err.txt' && grep -q 'regionsMode relax' '$work/err.txt'"
expect "--regions with relax limits the search" \
    bash -c "'$tool' ${common[*]} -o '$work/x.tsv' --regionsFile '$work/a.bed' --regionsMode relax --regions chrB 2> /dev/null"
expect "--regionMinSupport without intervals is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionMinSupport 1 2> '$work/err.txt' && grep -q 'needs intervals' '$work/err.txt'"
expect "--dropProblemRegions without problem regions is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --dropProblemRegions 2> '$work/err.txt'"
expect "a BED with the naming of another assembly is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionsFile '$work/ucsc.bed' 2> '$work/err.txt' && grep -q 'ucsc.bed' '$work/err.txt'"
expect "a negative --regionMinSupport is refused" \
    bash -c "! '$tool' ${common[*]} -o '$work/x.tsv' --regionsFile '$work/a.bed' --regionMinSupport -1 2> /dev/null"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
