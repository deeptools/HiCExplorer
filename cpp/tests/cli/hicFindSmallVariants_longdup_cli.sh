#!/usr/bin/env bash
# hicFindSmallVariants: the junction k-mers of a tandem duplication longer than
# the 300 bp read window around the event start. The reference k-mer lies at
# start + length, outside that window, so its molecules must be searched too.
# fixtures/sv_longdup (make_fixture.py): 500 bp duplication at chrL:1000, 6 alternative
# molecules (100 bp clip reads at the start, so no read of the start window reaches the
# junction) and 10 molecules across the junction at 1500, 4 of the reference allele and 6
# of the duplicated allele (the end of its second copy has the reference k-mer, so ref_reads
# is the carriers of the reference k-mer minus the carriers of the alternative k-mer).
# Expected: ref_reads 4, af 0.6 (the window around the start alone gave 0, 1.0).
#
#
# Usage: hicFindSmallVariants_longdup_cli.sh <hicFindSmallVariants binary> <fixture directory>

set -u
tool=$1
fixtures=$2
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
failures=0

for threads in 1 4; do
    "$tool" -b "$fixtures/longdup.bam" -r "$fixtures/longdup.fa" -o "$work/out.tsv" --enzyme arima \
        --threads $threads 2> "$work/err.txt"
    row=$(awk -F'\t' 'NR > 1 && $3 == "DUP" && $4 == 500 {print $2 "\t" $6 "\t" $9 "\t" $10}' "$work/out.tsv")
    if [ "$row" == "$(printf '1000\t6\t4\t0.6')" ]; then
        echo "ok: threads=$threads long duplication counts its reference molecules (af 0.6)"
    else
        echo "FAILED: threads=$threads long duplication row: '$row' (expected 1000, support 6, ref_reads 4, af 0.6)"
        failures=$((failures + 1))
    fi
done

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
