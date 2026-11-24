#!/usr/bin/env bash
# hicMoleculeWalks search modes and resources (docs/sv_resources_spec.md section 6) on the
# synthetic Hi-C library of fixtures/sv_walks (proto_m1.bam, proto_m2.bam: three molecules m0-m2
# through chr1:999 / chr2:5000 and chr2:5259 / chr3:9000, two molecules l0 and l1 through
# chr1:3000 / chr2:7000).
#
#  1. restrict: only the walks with a piece in an interval are kept (walks file, junction table,
#     counter), the file identical for 1 and 4 threads and for batch sizes 1 and 2000.
#  2. relax: all walks, the columns in_region and in_problem_region; the other columns are those of
#     the run without options.
#  3. --regionMinSupport lowers the threshold of a junction with a breakend in an interval.
#  4. the run without these options is byte identical to the run of the options with an empty effect.
#  5. a BED file of another naming, --regionMinSupport without intervals and an unknown resource fail.
#
# Usage: hicMoleculeWalks_resources_cli.sh <hicMoleculeWalks binary> <fixture directory>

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

printf 'chr1\t900\t1100\n' > "$work/a.bed"
printf 'chr2\t5100\t5300\n' > "$work/b.bed"
printf 'chr3\t9020\t9030\n' > "$work/problem.bed"
printf 'chrZ\t10\t20\n' > "$work/wrong.bed"
base=(--hic "$fx/proto_m1.bam" "$fx/proto_m2.bam" -r "$fx/proto.fa" --enzyme arima)

walks() { gzip -dc "$1.walks.tsv.gz"; }

# the run without options
"$tool" "${base[@]}" -o "$work/plain" > "$work/plain.out" 2> "$work/plain.err"
expect "no option: the walks equal the expected table" bash -c "gzip -dc '$work/plain.walks.tsv.gz' | cmp -s - '$fx/expected_proto.walks.tsv'"
expect "no option: the junction table equals the expected table" cmp -s "$work/plain.junctions.tsv" "$fx/expected_proto.junctions.tsv"
expect "no option: nothing on the standard error stream" test ! -s "$work/plain.err"

# 1. restrict
for variant in "1 2000" "4 2000" "4 1"; do
    t=${variant% *}
    b=${variant#* }
    "$tool" "${base[@]}" --regionsFile "$work/a.bed" --problemFile "$work/problem.bed" --threads "$t" --batchSize "$b" \
        -o "$work/r_${t}_$b" > "$work/r_${t}_$b.out" 2> /dev/null
done
expect "restrict: the walks of m0, m1 and m2 only" bash -c "gzip -dc '$work/r_1_2000.walks.tsv.gz' | cut -f1 | tr '\n' ' ' | grep -q '^molecule m0 m1 m2 \$'"
expect "restrict: in_region is 1, in_problem_region marks the piece on chr3" bash -c "gzip -dc '$work/r_1_2000.walks.tsv.gz' | tail -n +2 | cut -f4,5 | sort -u | tr '\n' ' ' | grep -q '^1.1 \$'"
expect "restrict: the header names the columns" bash -c "gzip -dc '$work/r_1_2000.walks.tsv.gz' | head -1 | grep -q '^molecule.n_loci.walk.in_region.in_problem_region\$'"
expect "restrict: the counter of the walks outside" grep -q 'molecules_outside_regions=2' "$work/r_1_2000.junctions.tsv"
expect "restrict: both junctions of the kept walks" bash -c "[ \$(grep -c '^chr[0-9A-Z]' '$work/r_1_2000.junctions.tsv') -eq 2 ]"
expect "restrict: junction in_region 1 and 0, in_problem_region 0" bash -c "grep '^chr[0-9A-Z]' '$work/r_1_2000.junctions.tsv' | cut -f15,16 | tr '\n' ' ' | grep -q '^1.0 0.0 \$'"
expect "restrict: the walks do not depend on the threads and the batch size" bash -c "cmp -s <(gzip -dc '$work/r_1_2000.walks.tsv.gz') <(gzip -dc '$work/r_4_2000.walks.tsv.gz') && cmp -s <(gzip -dc '$work/r_1_2000.walks.tsv.gz') <(gzip -dc '$work/r_4_1.walks.tsv.gz')"
for table in junctions junction_contacts junction_pairs; do
    expect "restrict: $table does not depend on the threads and the batch size" \
        bash -c "cmp -s '$work/r_1_2000.$table.tsv' '$work/r_4_2000.$table.tsv' && cmp -s '$work/r_1_2000.$table.tsv' '$work/r_4_1.$table.tsv'"
done
expect "restrict: the standard output counts the molecules outside" grep -q "molecules_outside_regions': 2" "$work/r_1_2000.out"
"$tool" "${base[@]}" --regionsFile "$work/b.bed" -o "$work/r_b" > /dev/null 2>&1
expect "restrict on a piece in the middle of a walk keeps the whole walk of m0-m2" bash -c "[ \$(gzip -dc '$work/r_b.walks.tsv.gz' | tail -n +2 | wc -l) -eq 3 ] && gzip -dc '$work/r_b.walks.tsv.gz' | grep -q 'chr1:940-1000:+=chr2'"

# 2. relax
"$tool" "${base[@]}" --regionsFile "$work/a.bed" --problemFile "$work/problem.bed" --regionsMode relax -o "$work/relax" > /dev/null 2> /dev/null
expect "relax: all walks, the first three columns equal the run without options" \
    bash -c "cmp -s <(gzip -dc '$work/relax.walks.tsv.gz' | cut -f1-3) '$fx/expected_proto.walks.tsv'"
expect "relax: in_region 1 for m0 to m2 and 0 for l0 and l1" bash -c "gzip -dc '$work/relax.walks.tsv.gz' | tail -n +2 | cut -f1,4 | tr '\t\n' ': ' | grep -q '^m0:1 m1:1 m2:1 l0:0 l1:0 \$'"
expect "relax: the contacts and the pairs equal the run without options" \
    bash -c "cmp -s '$work/relax.junction_contacts.tsv' '$work/plain.junction_contacts.tsv' && cmp -s '$work/relax.junction_pairs.tsv' '$work/plain.junction_pairs.tsv'"
expect "relax: the junction table has the same rows" bash -c "cmp -s <(cut -f1-14 '$work/relax.junctions.tsv' | tail -n +2) <(tail -n +2 '$fx/expected_proto.junctions.tsv')"

# 3. --regionMinSupport
"$tool" "${base[@]}" --minSupport 4 -o "$work/s4" > /dev/null 2>&1
expect "minSupport 4 without intervals: no junction" bash -c "[ \$(grep -c '^chr[0-9A-Z]' '$work/s4.junctions.tsv') -eq 0 ]"
"$tool" "${base[@]}" --minSupport 4 --regionMinSupport 3 --regionsFile "$work/b.bed" --regionsMode relax -o "$work/s3" > /dev/null 2>&1
expect "regionMinSupport 3: the junction with a breakend in the interval is called" bash -c "[ \$(grep -c '^chr[0-9A-Z]' '$work/s3.junctions.tsv') -eq 1 ] && grep -q '^chr2.5259.L.chr3.9000.R' '$work/s3.junctions.tsv'"

# 5. refusals
expect "a BED file with other chromosome names fails" \
    bash -c "! '$tool' ${base[*]} --regionsFile '$work/wrong.bed' -o '$work/x' 2> '$work/err.txt' && grep -q 'wrong.bed' '$work/err.txt'"
expect "--regionMinSupport without intervals fails" \
    bash -c "! '$tool' ${base[*]} --regionMinSupport 1 -o '$work/x' 2> '$work/err.txt' && grep -q 'needs intervals' '$work/err.txt'"
expect "an unknown resource fails" \
    bash -c "! '$tool' ${base[*]} --resources nonexistent_resource -o '$work/x' 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
