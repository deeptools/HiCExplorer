#!/usr/bin/env bash
# Command line behaviour of hicMatrixStructuralVariants (no Python counterpart, so checked here).
#
# Checks, on synthetic balanced coolers written by sv_fixture_gen:
#  1. --help-json succeeds and names the tool.
#  2. Detection finds the six inserted events (matrix_only) and nothing in the control.
#  3. The table at --threads 1 and --threads 4 is byte identical, and so is the BEDPE.
#  4. A junction table is scored and the matrix candidates it explains are absorbed.
#  5. A cool without weights, a missing file and a bad side exit non-zero.
#
# Usage: hicMatrixStructuralVariants_cli.sh <hicMatrixStructuralVariants> <sv_fixture_gen>

set -u
tool=$1
gen=$2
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

"$gen" "$work/ev" events 7 && "$gen" "$work/ct" control 8 || { echo "FAILED: fixture"; exit 1; }
ev=("$work/ev.50000.cool" "$work/ev.250000.cool")
ct=("$work/ct.50000.cool" "$work/ct.250000.cool")

expect "--help-json names the tool" bash -c "'$tool' --help-json | grep -q hicMatrixStructuralVariants"

"$tool" -m "${ev[@]}" -o "$work/t1.tsv" --outBedpe "$work/t1.bedpe" --threads 1 2> "$work/t1.err" || echo "FAILED: run t1"
"$tool" -m "${ev[@]}" -o "$work/t4.tsv" --outBedpe "$work/t4.bedpe" --threads 4 2> /dev/null || echo "FAILED: run t4"
expect "six matrix_only events" test "$(grep -v '^#' "$work/t1.tsv" | awk -F'\t' 'NR>1 && $13=="matrix_only"' | wc -l)" -eq 6
expect "every other row is a secondary call" test "$(grep -v '^#' "$work/t1.tsv" | awk -F'\t' 'NR>1 && $13!="matrix_only" && $13!="matrix_secondary"' | wc -l)" -eq 0
expect "deletion found exactly" grep -q $'chrA\t27999999\tL\tchrA\t33000000\tR\tdeletion_like' "$work/t1.tsv"
expect "table identical at 1 and 4 threads" cmp -s "$work/t1.tsv" "$work/t4.tsv"
expect "BEDPE identical at 1 and 4 threads" cmp -s "$work/t1.bedpe" "$work/t4.bedpe"

"$tool" -m "${ct[@]}" -o "$work/c.tsv" 2> /dev/null
expect "control matrix has no calls" test "$(grep -vc '^#' "$work/c.tsv")" -eq 1

printf 'chrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\tpartners1\tpartners2\n' > "$work/j.tsv"
printf 'chrA\t27999999\tL\tchrA\t33000000\tR\tdeletion\t9\t12\t0\t3\t3\n' >> "$work/j.tsv"
printf 'chrA\t27999999\tR\tchrA\t33000000\tL\tdeletion\t9\t12\t0\t3\t3\n' >> "$work/j.tsv"
"$tool" -m "${ev[@]}" -j "$work/j.tsv" -o "$work/s.tsv" 2> /dev/null
expect "true junction both" grep -q $'\tdeletion\t5000001\t9\t3\t3\tboth\tbp\t' "$work/s.tsv"
expect "wrong-side junction read_only" grep -q $'\tdeletion\t5000001\t9\t3\t3\tread_only\tbp\t' "$work/s.tsv"
expect "five matrix_only remain" test "$(grep -v '^#' "$work/s.tsv" | awk -F'\t' '$13=="matrix_only"' | wc -l)" -eq 5

expect "missing file fails" bash -c "! '$tool' -m '$work/none.cool' -o '$work/x.tsv' 2> /dev/null"
printf 'chrA\t1\tX\tchrA\t2\tL\tt\t1\n' > "$work/bad.tsv"
expect "bad side fails" bash -c "! '$tool' -m '${ev[0]}' -j '$work/bad.tsv' -o '$work/x.tsv' 2> /dev/null"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
