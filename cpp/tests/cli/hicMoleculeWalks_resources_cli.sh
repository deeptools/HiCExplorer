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
#  4. --library: nodes of unaligned read pieces and of an unmapped mate (fixtures lib_m1.bam,
#     lib_m2.bam, lib_vector.fa from make_library_fixture.py), class column, counters; the loci,
#     junctions, contacts and pairs are those of the run without the library; the tables do not
#     depend on the threads and the batch size; with intervals the library nodes follow restrict.
#  5. a BED file of another naming, --regionMinSupport without intervals, an unknown resource,
#     a library with Pore-C input and an even k-mer size fail.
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

# 4. library
lib=(--hic "$fx/lib_m1.bam" "$fx/lib_m2.bam" --enzyme none --minSupport 2)
"$tool" "${lib[@]}" -o "$work/nolib" > /dev/null 2>&1
for variant in "1 2000" "4 2000" "4 1"; do
    t=${variant% *}
    b=${variant#* }
    "$tool" "${lib[@]}" --library "$fx/lib_vector.fa" --threads "$t" --batchSize "$b" -o "$work/lib_${t}_$b" > "$work/lib_${t}_$b.out" 2> /dev/null
done
expect "library: a node after an aligned piece (v0)" bash -c "gzip -dc '$work/lib_1_2000.walks.tsv.gz' | grep -q '^v0.2.chrA:1000-1060:+\*vecX:100-150:+|chrB:5000-5100:-.vector\$'"
expect "library: an unmapped mate is one node (m0)" bash -c "gzip -dc '$work/lib_1_2000.walks.tsv.gz' | grep -q '^m0.1.chrA:2000-2100:+|vecX:200-300:+.vector\$'"
expect "library: a node between two pieces (g0)" bash -c "gzip -dc '$work/lib_1_2000.walks.tsv.gz' | grep -q '^g0.3.chrA:3000-3040:+\*vecX:300-340:+\*chrB:7000-7040:+|chrA:9000-9100:-.vector\$'"
expect "library: reads without a node keep their walk and get the class ." bash -c "gzip -dc '$work/lib_1_2000.walks.tsv.gz' | grep -q '^c0.2.chrA:15000-15100:+|chrB:16000-16100:-..\$'"
expect "library: the header has library_class" bash -c "gzip -dc '$work/lib_1_2000.walks.tsv.gz' | head -1 | grep -q '^molecule.n_loci.walk.library_class\$'"
expect "library: the counters library_nodes and edge*" grep -q "'edge\*': 9.*'library_nodes': 9" "$work/lib_1_2000.out"
expect "library: the columns molecule, n_loci and the walk without nodes are those of the run without a library" \
    bash -c "cmp -s <(gzip -dc '$work/nolib.walks.tsv.gz' | cut -f1,2) <(gzip -dc '$work/lib_1_2000.walks.tsv.gz' | cut -f1,2)"
for table in junctions junction_contacts junction_pairs; do
    if [ "$table" = junctions ]; then
        expect "library: the junction rows equal the run without a library" \
            bash -c "cmp -s <(tail -n +2 '$work/nolib.junctions.tsv') <(tail -n +2 '$work/lib_1_2000.junctions.tsv')"
    else
        expect "library: $table equals the run without a library" cmp -s "$work/nolib.$table.tsv" "$work/lib_1_2000.$table.tsv"
    fi
    expect "library: $table does not depend on the threads and the batch size" \
        bash -c "cmp -s '$work/lib_1_2000.$table.tsv' '$work/lib_4_2000.$table.tsv' && cmp -s '$work/lib_1_2000.$table.tsv' '$work/lib_4_1.$table.tsv'"
done
expect "library: the walks do not depend on the threads and the batch size" \
    bash -c "cmp -s <(gzip -dc '$work/lib_1_2000.walks.tsv.gz') <(gzip -dc '$work/lib_4_2000.walks.tsv.gz') && cmp -s <(gzip -dc '$work/lib_1_2000.walks.tsv.gz') <(gzip -dc '$work/lib_4_1.walks.tsv.gz')"
printf 'chrA\t2000\t2100\n' > "$work/lib.bed"
"$tool" "${lib[@]}" --library "$fx/lib_vector.fa" --regionsFile "$work/lib.bed" -o "$work/libr" > /dev/null 2>&1
expect "library with intervals (restrict): only the walks of the interval, with their nodes" \
    bash -c "[ \$(gzip -dc '$work/libr.walks.tsv.gz' | tail -n +2 | wc -l) -eq 3 ] && gzip -dc '$work/libr.walks.tsv.gz' | tail -n +2 | grep -q '^m1.1.chrA:2005-2105:+|vecX:203-303:+.vector.1\$'"
expect "a library file with a k-mer size that is even fails" \
    bash -c "! '$tool' --hic '$fx/lib_m1.bam' '$fx/lib_m2.bam' --enzyme none --library '$fx/lib_vector.fa' --libraryKmer 24 -o '$work/x' 2> /dev/null"
expect "a library with Pore-C input fails" \
    bash -c "! '$tool' --poreCTable '$fx/porec_full.csv.gz' --library '$fx/lib_vector.fa' -o '$work/x' 2> '$work/err.txt' && grep -q 'BAM input' '$work/err.txt'"

# --outWalks describes the genomic walk: the table of a run with the library is the one without it
"$tool" "${lib[@]}" -o "$work/nolib_w" --outWalks "$work/nolib_w.tab" > /dev/null 2>&1
"$tool" "${lib[@]}" --library "$fx/lib_vector.fa" -o "$work/lib_w" --outWalks "$work/lib_w.tab" > /dev/null 2>&1
expect "library with --outWalks: the walk table equals the table without the library" cmp -s "$work/nolib_w.tab" "$work/lib_w.tab"
expect "library with --outWalks: the junction table is unchanged by --outWalks" cmp -s "$work/lib_w.junctions.tsv" "$work/lib_1_2000.junctions.tsv"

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
