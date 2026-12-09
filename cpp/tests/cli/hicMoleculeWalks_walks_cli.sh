#!/usr/bin/env bash
# hicMoleculeWalks --outWalks: the full molecule walk table (format
# hicexplorer-walks version 1).
#
# Checks:
#  1. The tables of the synthetic Hi-C mates, the synthetic long reads and the
#     Pore-C fragment tables equal the expected tables (fixtures/sv_walks_out;
#     the synthetic library is written by make_fixture.py there).
#  2. The table does not depend on --threads or --batchSize, and a name ending in
#     .gz gives the same rows compressed.
#  3. --outWalks changes none of the other outputs (the same files without it).
#  4. The number of rows with a junction id equals support_reads of that
#     junction in the junction table.
#  5. The synthetic cases are present: a multi segment with its XA alternatives,
#     an unplaced stretch with its bases, a fold-back edge, a ligation edge.
#
# Usage: hicMoleculeWalks_walks_cli.sh <hicMoleculeWalks binary> <tests/fixtures directory>

set -u
tool=$1
fixtures=$2
fx=$fixtures/sv_walks_out
old=$fixtures/sv_walks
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

run_case() {
    local name=$1
    shift
    local first=""
    for variant in "1 2000" "4 2000" "4 3"; do
        local threads=${variant% *}
        local batch=${variant#* }
        local table=$work/${name}_t${threads}_b${batch}.walks.tsv
        "$tool" "$@" -o "$work/${name}_t${threads}_b${batch}" --threads "$threads" --batchSize "$batch" \
            --outWalks "$table" > "$work/${name}_with.out" 2> "$work/err.txt"
        expect "$name threads=$threads batch=$batch: table equals the expected table" \
            cmp -s "$table" "$fx/expected_$name.walks.tsv"
    done
    # without the flag: the other outputs are the same
    "$tool" "$@" -o "$work/${name}_plain" --threads 4 > "$work/${name}_plain.out" 2> "$work/err.txt"
    for suffix in walks.tsv.gz junctions.tsv junction_contacts.tsv junction_pairs.tsv; do
        expect "$name: $suffix is the same with and without --outWalks" \
            cmp -s "$work/${name}_plain.$suffix" "$work/${name}_t1_b2000.$suffix"
    done
    expect "$name: standard output is the same with and without --outWalks" \
        cmp -s "$work/${name}_plain.out" "$work/${name}_with.out"
    # gzip
    "$tool" "$@" -o "$work/${name}_gz" --outWalks "$work/${name}.walks.tsv.gz" > /dev/null 2> "$work/err.txt"
    expect "$name: a .gz name gives the same rows" \
        bash -c "gzip -dc '$work/${name}.walks.tsv.gz' | cmp -s - '$fx/expected_$name.walks.tsv'"
    # junction ids
    expect "$name: rows per junction id equal support_reads" bash -c "
        awk -F'\t' '!/^#/ && \$15 != \".\" {c[\$15]++} END {for (k in c) print k \"\t\" c[k]}' '$work/${name}_t1_b2000.walks.tsv' | sort > '$work/c1.txt'
        awk -F'\t' 'NR > 2 {print \$13 \"\t\" \$9}' '$work/${name}_t1_b2000.junctions.tsv' | sort > '$work/c2.txt'
        cmp -s '$work/c1.txt' '$work/c2.txt'"
}

run_case hic --hic "$fx/walks_m1.bam" "$fx/walks_m2.bam" --enzyme mboi --minSupport 1
run_case long --bam "$fx/walks_long.bam" --enzyme mboi --minSupport 1
run_case porec --poreCTable "$old/porec_full.csv.gz" "$old/porec_full_2.csv" --enzyme arima --minSupport 1

hic=$fx/expected_hic.walks.tsv
long=$fx/expected_long.walks.tsv
expect "header line" bash -c "head -1 '$hic' | grep -q '^#format=hicexplorer-walks version=1 source=hic enzyme=mboi minMapq=20\$'"
expect "multi segment with XA alternatives" bash -c "awk -F'\t' '\$2==\"multi_3prime\" && \$5==\"multi\" && \$13 ~ /^chr2,\\+15001,60M,0;/' '$hic' | grep -q ."
expect "unplaced stretch in a mate with its 60 bases" bash -c "awk -F'\t' '\$2==\"unplaced_in_mate\" && \$5==\"unplaced\" && length(\$16)==60' '$hic' | grep -q ."
expect "unplaced insertion of a long read has 300 bases" bash -c "awk -F'\t' '\$2==\"insertion_300\" && \$5==\"unplaced\" && length(\$16)==300 && \$10==500 && \$11==800' '$long' | grep -q ."
expect "fold-back edge" bash -c "awk -F'\t' '\$2==\"fold_back\" && \$14==\"^\"' '$hic' | grep -q ."
expect "ligation edge" bash -c "awk -F'\t' '\$2==\"ligation\" && \$14==\"~\"' '$hic' | grep -q ."
expect "unmapped mate is one unplaced row" bash -c "awk -F'\t' '\$2==\"unmapped_mate2\" && \$4==\"m2\" && \$5==\"unplaced\"' '$hic' | grep -q ."

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
