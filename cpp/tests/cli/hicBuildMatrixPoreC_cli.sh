#!/usr/bin/env bash
# Command line behaviour of hicBuildMatrixPoreC on the synthetic HiPore-C table of
# fixtures/porec_matrix (values computed independently by oracle.py there; the
# unit test test_porec_matrix.cpp checks every pixel and the molecule arrays).
#
# Checks:
#  1. --help-json is a tool spec.
#  2. The pixel columns count_all, count_adjacent and n_molecules of the 20 kb
#     resolution have the exact values; count is the chosen decomposition.
#  3. The datasets of the matrix and of the molecule extension are identical for
#     --threads 1 and 8, for a batch of one molecule, and for a sort that spills
#     every run to disk, and for two runs at once into outputs of the same name
#     with one --tmpDir.
#  3b. --correctionMethod ICE adds the bin column weight to every resolution.
#  4. hicInfo reads the file; the molecules group has the format attributes.
#  5. The 4DN pairs file has the header, 23 pairs, walk_distance 1 for the 15
#     adjacent pairs, and is sorted.
#  6. QC.log is written.
#  7. Bad calls fail: several resolutions into a .cool, a name without .cool/.mcool,
#     a chromosome that is not in the table.
#
# Usage: hicBuildMatrixPoreC_cli.sh <hicBuildMatrixPoreC> <fixture directory> <hicx deps root (h5dump)>

set -u
tool=$1
fx=$2
deps=${3:-}
h5dump=$deps/bin/h5dump
[ -x "$h5dump" ] || h5dump=$(command -v h5dump || true)
hicinfo=$(dirname "$tool")/hicInfo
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

dump() {  # file dataset -> the values on one line
    "$h5dump" -d "$2" -y -w 100000 "$1" | sed -n '/DATA {/,/^   }/p' | sed '1d;$d' | tr -d ' \n'
}

args=(--poreCTable "$fx/synthetic_porec.csv" -cs "$fx/synthetic_porec.sizes" --resolutions 20000 50000 --keepReadNames --triplets 1 --tripletsMinResolution 20000)

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicBuildMatrixPoreC\"'"

"$tool" "${args[@]}" -o "$work/a.mcool" --threads 1 --outPairs "$work/a.pairs" --QCfolder "$work/qc" > "$work/stdout.txt" 2> "$work/err.txt"
expect "the build succeeds" test $? -eq 0

if [ -n "$h5dump" ]; then
    g=/resolutions/20000
    expect "count_all of the 20 kb resolution is exact" test "$(dump "$work/a.mcool" $g/pixels/count_all)" = "2,2,6,1,1,1,1,1,1,2,1,1,1,1,1"
    expect "count_adjacent of the 20 kb resolution is exact" test "$(dump "$work/a.mcool" $g/pixels/count_adjacent)" = "2,2,4,0,0,0,1,0,1,1,1,0,1,1,1"
    expect "count is the adjacent decomposition by default" test "$(dump "$work/a.mcool" $g/pixels/count)" = "2,2,4,0,0,0,1,0,1,1,1,0,1,1,1"
    expect "n_molecules of the 20 kb resolution is exact" test "$(dump "$work/a.mcool" $g/pixels/n_molecules)" = "2,2,5,1,1,1,1,1,1,2,1,1,1,1,1"
    expect "molecules/offset is the CSR array" test "$(dump "$work/a.mcool" $g/molecules/offset)" = "0,2,5,10,13,15,17,19,21,23,25"
    expect "bin_index/offset has n_bins + 1 entries" test "$(dump "$work/a.mcool" $g/molecules/bin_index/offset)" = "0,7,11,16,17,18,19,22,23"
    expect "the 50 kb group links the positions of the 20 kb group" bash -c "'$h5dump' -H -d /resolutions/50000/molecules/fragments/start '$work/a.mcool' | grep -q 'DATASET'"

    # decomposition all: count equals count_all
    "$tool" "${args[@]}" -o "$work/all.mcool" --decomposition all --threads 2 > /dev/null 2>&1
    expect "--decomposition all stores count_all as count" test "$(dump "$work/all.mcool" $g/pixels/count)" = "2,2,6,1,1,1,1,1,1,2,1,1,1,1,1"

    # balancing: one weight per bin of every resolution
    "$tool" "${args[@]}" -o "$work/ice.mcool" --correctionMethod ICE --decomposition all --threads 2 > /dev/null 2>&1
    expect "--correctionMethod ICE writes a weight per bin (8 at 20 kb)" bash -c "'$h5dump' -d /resolutions/20000/bins/weight '$work/ice.mcool' | grep -q 'SIMPLE { ( 8 ) / ( 8 ) }'"
    expect "--correctionMethod ICE writes a weight per bin (4 at 50 kb)" bash -c "'$h5dump' -d /resolutions/50000/bins/weight '$work/ice.mcool' | grep -q 'SIMPLE { ( 4 ) / ( 4 ) }'"

    # determinism
    "$tool" "${args[@]}" -o "$work/b.mcool" --threads 8 > /dev/null 2>&1
    "$tool" "${args[@]}" -o "$work/c.mcool" --threads 4 --batchSize 1 > /dev/null 2>&1
    "$tool" "${args[@]}" -o "$work/d.mcool" --threads 3 --batchSize 2 --memoryGB 0 > /dev/null 2>&1
    # two runs at once, outputs of the same name, one --tmpDir, every run spilled: own sort files
    mkdir -p "$work/sA" "$work/sB" "$work/sharedtmp"
    "$tool" "${args[@]}" -o "$work/sA/m.mcool" --threads 2 --batchSize 1 --memoryGB 0 --tmpDir "$work/sharedtmp" > /dev/null 2>&1 &
    "$tool" "${args[@]}" -o "$work/sB/m.mcool" --threads 2 --batchSize 1 --memoryGB 0 --tmpDir "$work/sharedtmp" > /dev/null 2>&1 &
    wait
    cp "$work/sA/m.mcool" "$work/e.mcool"; cp "$work/sB/m.mcool" "$work/f.mcool"
    expect "the shared --tmpDir is empty afterwards" test -z "$(ls -A "$work/sharedtmp")"
    for variant in b c d e f; do
        same=1
        for res in 20000 50000; do
            for name in pixels/bin1_id pixels/bin2_id pixels/count pixels/count_all pixels/count_adjacent pixels/n_molecules \
                molecules/offset molecules/n_fragments molecules/mapq_min molecules/fragments/bin_id molecules/fragments/chrom_id \
                molecules/fragments/start molecules/fragments/end molecules/fragments/strand molecules/fragments/edge_type \
                molecules/bin_index/offset molecules/bin_index/molecule_id molecules/triplets/bin1_id molecules/triplets/count; do
                [ "$(dump "$work/a.mcool" /resolutions/$res/$name)" = "$(dump "$work/$variant.mcool" /resolutions/$res/$name)" ] || { echo "differs: $variant $res $name"; same=0; }
            done
        done
        expect "datasets of variant $variant equal the 1 thread run" test $same -eq 1
    done
fi

expect "hicInfo reads the 20 kb resolution" bash -c "'$hicinfo' -m '$work/a.mcool::/resolutions/20000' | grep -q 'Size:.*8'"
if [ -n "$h5dump" ]; then
    expect "the molecules group carries the format attributes" bash -c "'$h5dump' -A -g /resolutions/20000/molecules '$work/a.mcool' | grep -q 'hicexplorer-multiway'"
fi

# BAM and Hi-C mate input (the fixtures of hicMoleculeWalks); lengths from the BAM header
sv=$fx/../sv_walks
expect "a long read BAM is built (chromosome lengths from the header)" \
    bash -c "'$tool' --bam '$sv/long.bam' -r '$sv/synthetic.fa' --enzyme arima --readMotif --resolutions 2000 -o '$work/long.cool' > '$work/long.txt' && grep -q '^molecules read.80' '$work/long.txt' && grep -q '^pixels at 2000 bp' '$work/long.txt'"
expect "Hi-C mates are built" \
    bash -c "'$tool' --hic '$sv/hic_m1.bam' '$sv/hic_m2.bam' -r '$sv/synthetic.fa' --enzyme mboi --resolutions 2000 5000 -o '$work/hic.mcool' > '$work/hic.txt' && grep -q '^molecules read.200' '$work/hic.txt'"

# pairs file
expect "pairs file starts with the 4DN format line" bash -c "head -1 '$work/a.pairs' | grep -q '^## pairs format v1.0'"
expect "pairs file declares the walk_distance column" bash -c "grep -q '^#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type walk_distance\$' '$work/a.pairs'"
expect "pairs file has 23 pairs" test "$(grep -vc '^#' "$work/a.pairs")" -eq 23
expect "15 pairs are adjacent in the walk" test "$(grep -v '^#' "$work/a.pairs" | awk -F'\t' '$9 == 1' | wc -l)" -eq 15
expect "pairs file is sorted" bash -c "grep -v '^#' '$work/a.pairs' | LC_ALL=C sort -c -t \$'\t' -k2,2 -k4,4 -k3,3n -k5,5n"
"$tool" "${args[@]}" -o "$work/z.mcool" --outPairs "$work/z.pairs.gz" > /dev/null 2>&1
expect "a .gz pairs file is compressed" bash -c "gzip -dc '$work/z.pairs.gz' | grep -vc '^#' | grep -q '^23\$'"

# QC
expect "QC.log counts the molecules read" bash -c "grep -q '^molecules read.11' '$work/qc/QC.log'"
expect "QC.log counts the fragment on the unknown chromosome" bash -c "grep -q '^fragments on a chromosome outside the matrix.1.' '$work/qc/QC.log'"

# refusals
expect "several resolutions into a .cool are refused" \
    bash -c "! '$tool' --poreCTable '$fx/synthetic_porec.csv' -cs '$fx/synthetic_porec.sizes' --resolutions 20000 50000 -o '$work/x.cool' 2> '$work/err.txt' && grep -q 'mcool' '$work/err.txt'"
expect "an output name without .cool or .mcool is refused" \
    bash -c "! '$tool' --poreCTable '$fx/synthetic_porec.csv' -cs '$fx/synthetic_porec.sizes' --resolutions 20000 -o '$work/x.txt' 2> '$work/err.txt'"
expect "a chromosome that is not in the input is refused" \
    bash -c "! '$tool' --poreCTable '$fx/synthetic_porec.csv' -cs '$fx/synthetic_porec.sizes' --chromosomes chrA chrQ --resolutions 20000 -o '$work/x.cool' 2> '$work/err.txt' && grep -q 'chrQ' '$work/err.txt'"
expect "two input kinds at once are refused" \
    bash -c "! '$tool' --bam '$fx/none.bam' --poreCTable '$fx/synthetic_porec.csv' --resolutions 20000 -o '$work/x.cool' 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
