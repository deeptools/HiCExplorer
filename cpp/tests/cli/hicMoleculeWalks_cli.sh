#!/usr/bin/env bash
# Command line behaviour of hicMoleculeWalks, and its agreement with the
# prototype it ports: the expected tables in fixtures/sv_walks were written by
# caller/molecule_walks.py of the Hi-C discarded reads work on the same
# synthetic libraries (the library of its own test, random Hi-C mate pairs,
# long reads with reverse primaries / fold-backs / ligation motifs / hard
# clipped SA records, reads over shared junctions, Pore-C tables with and
# without the LvdF_pdist/RvdF_pdist columns; see tests/equiv_cpp_walks.py there).
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. Every library equals the prototype's four outputs (the walks file after
#     decompression), at --threads 1 and 4 and for a batch size of 7 molecules.
#  3. The compressed walks file is byte-identical for every thread count (the
#     gzip members follow the batches, so it depends on --batchSize only).
#  4. Mate files out of order, a Pore-C table without pdist columns and without
#     --reference, two input kinds at once and an unknown enzyme fail.
#
# Usage: hicMoleculeWalks_cli.sh <hicMoleculeWalks binary> <fixture directory>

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

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicMoleculeWalks\"'"

# run_case NAME: runs the tool with case_args and compares with expected_NAME.*
run_case() {
    local name=$1
    local first=""
    for variant in "1 2000" "4 2000" "4 7"; do
        local threads=${variant% *}
        local batch=${variant#* }
        local pre=$work/${name}_t${threads}_b${batch}
        "$tool" "${case_args[@]}" -o "$pre" --threads "$threads" --batchSize "$batch" > "$work/stdout.txt" 2> "$work/err.txt"
        expect "$name threads=$threads batch=$batch: walks equal the prototype" \
            bash -c "gzip -dc '$pre.walks.tsv.gz' | cmp -s - '$fx/expected_$name.walks.tsv'"
        for table in junctions junction_contacts junction_pairs; do
            expect "$name threads=$threads batch=$batch: $table equals the prototype" \
                cmp -s "$pre.$table.tsv" "$fx/expected_$name.$table.tsv"
        done
        if [ -z "$first" ]; then
            first=$pre
        elif [ "$batch" = 2000 ]; then
            expect "$name threads=$threads batch=$batch: compressed walks identical to the 1 thread run" \
                cmp -s "$pre.walks.tsv.gz" "$first.walks.tsv.gz"
        fi
    done
}

case_args=(--hic "$fx/proto_m1.bam" "$fx/proto_m2.bam" -r "$fx/proto.fa" --enzyme arima)
run_case proto
case_args=(--hic "$fx/hic_m1.bam" "$fx/hic_m2.bam" -r "$fx/synthetic.fa" --enzyme mboi --minSupport 1 --resolution 5000)
run_case hic_mboi
case_args=(--bam "$fx/long.bam" -r "$fx/synthetic.fa" --enzyme arima --readMotif --minSupport 1)
run_case long_motif
case_args=(--bam "$fx/repeat.bam" -r "$fx/synthetic.fa" --enzyme arima --minSupport 3 --clusterDistance 30)
run_case repeat
case_args=(--poreCTable "$fx/porec_full.csv.gz" "$fx/porec_full_2.csv" --enzyme arima --minSupport 1)
run_case porec_full
case_args=(--poreCTable "$fx/porec_min.csv.gz" "$fx/porec_min_2.csv" -r "$fx/synthetic.fa" --enzyme mboi --minSupport 1)
run_case porec_min

# refusals
expect "mate files out of order fail" \
    bash -c "! '$tool' --hic '$fx/hic_m1.bam' '$fx/proto_m2.bam' -o '$work/x' 2> '$work/err.txt' && grep -q 'out of order' '$work/err.txt'"
expect "a table without pdist columns and without --reference fails" \
    bash -c "! '$tool' --poreCTable '$fx/porec_min.csv.gz' -o '$work/x' 2> '$work/err.txt' && grep -q 'give --reference' '$work/err.txt'"
expect "a table without pdist columns and enzyme none fails" \
    bash -c "! '$tool' --poreCTable '$fx/porec_min.csv.gz' -r '$fx/synthetic.fa' --enzyme none -o '$work/x' 2> '$work/err.txt'"
expect "two input kinds at once are refused" \
    bash -c "! '$tool' --bam '$fx/long.bam' --poreCTable '$fx/porec_min.csv.gz' -o '$work/x' 2> '$work/err.txt'"
expect "an unknown enzyme is refused" \
    bash -c "! '$tool' --bam '$fx/long.bam' --enzyme ecori -o '$work/x' 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
