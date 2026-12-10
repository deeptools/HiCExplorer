#!/usr/bin/env bash
# Command line behaviour of hicCorrectRandomLigation (no Python counterpart,
# so checked here rather than through cpp/scripts/equiv.py). The estimator and
# the correction are checked on synthetic matrices by
# cpp/tests/test_random_ligation.cpp.
#
# Checks:
#  1. --help-json succeeds and names the tool.
#  2. A matrix built from the test BAM files gives phi between 0 and its bound,
#     and the JSON report holds the same numbers.
#  3. -o writes a cool file with the estimate in its metadata; with --phi 0
#     the floor is zero.
#  3b. --phi on one chromosome writes valid JSON (undefined statistics as null).
#  4. A missing file and matrices with different bins exit non-zero.
#
# Usage: hicCorrectRandomLigation_cli.sh <hicCorrectRandomLigation> <hicBuildMatrix> <test_data directory>

set -u
tool=$1
build=$2
data=$3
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

# value of a key in a flat JSON object
json() {
    sed -E 's/.*"'"$1"'": *"?([^,"}]*)"?.*/\1/' "$2"
}

cd "$work" || exit 1

# 1
"$tool" --help-json > help.json 2> help.err
expect "--help-json exits 0" [ $? -eq 0 ]
expect "--help-json names the tool" grep -q '"tool": "hicCorrectRandomLigation"' help.json

# 2
"$build" -s "$data/small_test_R1_unsorted.bam" "$data/small_test_R2_unsorted.bam" \
    --outFileName built.cool -bs 50000 --QCfolder qc --threads 4 \
    --restrictionSequence GATC --danglingSequence GATC -rs "$data/DpnII.bed" --noPlot > /dev/null 2>&1
expect "the test matrix is built" [ -s built.cool ]
"$tool" -m built.cool --report rl.json > run.out 2> run.err
expect "the estimate runs" [ $? -eq 0 ]
expect "the report is written" [ -s rl.json ]
expect "the method is the trans intercept" [ "$(json method rl.json)" = "trans_intercept" ]
expect "phi lies between 0 and its bound" awk -v p="$(json phi rl.json)" -v c="$(json phi_cap rl.json)" \
    'BEGIN { exit !(p >= 0 && p <= c + 1e-9 && c <= 1) }'
expect "stdout and report agree on phi" awk -v p="$(json phi rl.json)" \
    -v s="$(awk -F'\t' '$1 == "random-ligation fraction (phi)" { print $2 }' run.out)" \
    'BEGIN { d = p - s; exit !(d < 5e-5 && d > -5e-5) }'

# 3
"$tool" -m built.cool -o corrected.cool > /dev/null 2> corr.err
expect "-o writes a cool file" [ -s corrected.cool ]
expect "the corrected file stores the estimate" bash -c "h5dump -a /info/metadata corrected.cool 2>/dev/null | grep -q random_ligation || strings corrected.cool | grep -q random_ligation"
"$tool" -m built.cool --phi 0 --report zero.json -o zero.cool > /dev/null 2> zero.err
expect "--phi 0 gives a zero floor" awk -v c="$(json c zero.json)" 'BEGIN { exit !(c == 0) }'
expect "--phi 0 reports the given method" [ "$(json method zero.json)" = "given" ]
# one chromosome has no trans pairs: phi_cap is not defined and must be JSON null, not nan
"$tool" -m built.cool --phi 0.1 --chromosomes chr2L --report one.json > /dev/null 2> one.err
expect "--phi on one chromosome runs" [ $? -eq 0 ]
expect "the report has no nan" bash -c "! grep -qi nan one.json"
expect "the report is valid JSON" python3 -c 'import json, sys; json.load(open(sys.argv[1]))' one.json

# 4
# The reference estimator needs an independent library: a matrix against
# itself shares its counting noise with both halves of the split and gives a
# negative phi. It is checked on synthetic matrices in test_random_ligation.cpp.

# 4b
"$tool" -m "$work/missing.cool" --report miss.json > /dev/null 2> miss.err
expect "a missing file exits non-zero" [ $? -ne 0 ]
"$build" -s "$data/small_test_R1_unsorted.bam" "$data/small_test_R2_unsorted.bam" \
    --outFileName other.cool -bs 100000 --QCfolder qc2 --threads 4 \
    --restrictionSequence GATC --danglingSequence GATC -rs "$data/DpnII.bed" --noPlot > /dev/null 2>&1
"$tool" -m built.cool --reference other.cool > /dev/null 2> bins.err
expect "different bins exit non-zero" [ $? -ne 0 ]
expect "different bins are named in the message" grep -q "different bins" bins.err

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
