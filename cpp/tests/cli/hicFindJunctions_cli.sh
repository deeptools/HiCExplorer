#!/usr/bin/env bash
# Command line behaviour of hicFindJunctions, and its agreement with the
# prototype it ports: the expected tables in fixtures/sv_junctions were written
# by caller/call_junctions.py of the Hi-C discarded reads work on the same
# synthetic library (split reads with two and three pieces on both strands,
# soft and hard clipped supplementary records, ligation motifs, restriction
# sites, duplicates, soft clips; see tests/equiv_cpp_junctions.py there).
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. enzyme arima with clip realignment equals the prototype's table, at
#     --threads 1 and 4 and for several task sizes (byte identical).
#  3. enzyme none without clip realignment equals the prototype's table.
#  4. Annotation: repeat context, panel of normals and confidence on the synthetic
#     calls (a repeat BED and a panel table written here), the uniqueness columns,
#     the table-only mode equals the BAM mode, and the default columns stay the same.
#  5. A BAM without index, an unknown region and an unknown enzyme fail.
#
# Usage: hicFindJunctions_cli.sh <hicFindJunctions binary> <fixture directory>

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

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicFindJunctions\"'"

for threads in 1 4; do
    for chunk in 8000000 3000; do
        out=$work/arima_t${threads}_c${chunk}.tsv
        "$tool" -b "$bam" -r "$ref" -o "$out" --enzyme arima --clipWindow 20000 --minSupport 1 \
            --threads $threads --chunkSize $chunk 2> "$work/err.txt"
        expect "arima clip20000 threads=$threads chunk=$chunk equals the prototype" \
            cmp -s "$out" "$fixtures/expected_arima_clip20000.tsv"
    done
done

"$tool" -b "$bam" -r "$ref" -o "$work/none.tsv" --enzyme none --threads 2 2> "$work/err.txt"
expect "enzyme none equals the prototype" cmp -s "$work/none.tsv" "$fixtures/expected_none.tsv"

# --- annotation ---------------------------------------------------------------
printf 'chrA\t19980\t20020\tAluSx\tSINE\tAlu\nchrA\t20490\t20510\tL1PA2\tLINE\tL1\nchrA\t18300\t18400\tMIRb\tSINE\tMIR\n' > "$work/rmsk.bed"
# a panel library: the call chrA:18390-18786 L,R lies 400 bp away (written with the lower breakend first),
# chrA:20300-20872 lies 2 kb away, and a third entry has support 1 (below --ponMinSupport)
printf 'chrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\tpartners1\tpartners2\nchrA\t18400\tL\tchrA\t18790\tR\tdeletion-like\t5\t5\t0\t1\t1\nchrA\t20300\tL\tchrA\t22872\tR\tdeletion-like\t5\t5\t0\t1\t1\nchrA\t40926\tR\tchrA\t41355\tL\tduplication-like\t1\t1\t0\t1\t1\n' > "$work/panel.tsv"
common=(-b "$bam" -r "$ref" --enzyme arima --clipWindow 20000 --minSupport 1 --largeEvent 300)
for threads in 1 4; do
    "$tool" "${common[@]}" -o "$work/ann_t$threads.tsv" --threads $threads --chunkSize 3000 \
        --uniqueness --repeatBed "$work/rmsk.bed" --panelOfNormals "$work/panel.tsv" \
        --anchorReads 1000 --ponLowConfidence 2> "$work/err.txt"
done
expect "annotated output is byte identical for 1 and 4 threads" cmp -s "$work/ann_t1.tsv" "$work/ann_t4.tsv"
header=$(sed -n 2p "$work/ann_t1.tsv" | cut -f13- | tr '\t' ' ')
expect "annotation column names" test "$header" = "mapq_best xa_frac unique_reads dust repeat1 repeat2 repeat_context pon_libs pon_recurrent confidence filter_reason"
expect "default columns are unchanged by the annotation" bash -c "cut -f1-12 '$work/ann_t1.tsv' | cmp -s - '$fixtures/expected_arima_clip20000.tsv'"
# values(file, pos1, pos2, columns...): the columns of the call at chrA:pos1 - chrA:pos2, space separated
values() {
    local file=$1 p1=$2 p2=$3
    shift 3
    awk -F'\t' -v p1="$p1" -v p2="$p2" -v cols="$*" 'BEGIN { n = split(cols, c, " ") }
        $1 == "chrA" && $2 == p1 && $5 == p2 { s = ""; for (i = 1; i <= n; i++) s = s (i > 1 ? " " : "") $(c[i]); print s }' "$file"
}
expect "repeat-repeat call is low confidence" test "$(values "$work/ann_t1.tsv" 19999 20500 17 18 19 22 23)" = "Alu L1 both low repeat_both"
expect "a panel match within the tolerance is pon_recurrent" test "$(values "$work/ann_t1.tsv" 18390 18786 20 21 22 23)" = "1 yes low pon"
expect "a panel call 2 kb away does not match" test "$(values "$work/ann_t1.tsv" 20300 20872 21)" = "no"
"$tool" "${common[@]}" -o "$work/ann_rescue.tsv" --threads 2 --repeatBed "$work/rmsk.bed" --rescueSupport 8 2> "$work/err.txt"
expect "enough molecules rescue a repeat-repeat call" test "$(values "$work/ann_rescue.tsv" 19999 20500 16 17)" = "high ."
"$tool" --annotateTable "$work/ann_rescue.tsv.none" -o "$work/x.tsv" --repeatBed "$work/rmsk.bed" 2> "$work/err.txt"
expect "a missing table is refused" test $? -ne 0
"$tool" "${common[@]}" -o "$work/ann_noU.tsv" --threads 2 --repeatBed "$work/rmsk.bed" --panelOfNormals "$work/panel.tsv" --anchorReads 1000 2> "$work/err.txt"
"$tool" "${common[@]}" -o "$work/plain.tsv" --threads 2 2> "$work/err.txt"
"$tool" --annotateTable "$work/plain.tsv" -o "$work/ann_table.tsv" --repeatBed "$work/rmsk.bed" --panelOfNormals "$work/panel.tsv" --largeEvent 300 --anchorReads 1000 2> "$work/err.txt"
expect "pon_recurrent alone is a flag, not a filter" test "$(values "$work/ann_noU.tsv" 18390 18786 16 17 18)" = "1 yes high"
expect "table-only mode equals the BAM mode" cmp -s "$work/ann_noU.tsv" "$work/ann_table.tsv"

cp "$bam" "$work/noindex.bam"
expect "a BAM without index fails" bash -c "! '$tool' -b '$work/noindex.bam' -r '$ref' -o '$work/x.tsv' 2> '$work/err.txt'"
expect "an unknown region fails" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --regions chrZ 2> '$work/err.txt'"
expect "an unknown enzyme is refused" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --enzyme ecori 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
