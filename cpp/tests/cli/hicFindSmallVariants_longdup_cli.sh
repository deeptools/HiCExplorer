#!/usr/bin/env bash
# hicFindSmallVariants: the reference count and the allele fraction of tandem duplications.
# fixtures/sv_longdup (make_fixture.py): a 500 bp and a 40 bp duplication, each with 6
# alternative molecules and 10 molecules across the junction (4 of the reference allele, 6 of
# the duplicated allele, which has the reference k-mer at the end of its second copy):
# ref_reads = carriers of the reference k-mer - carriers of the alternative k-mer = 4, af 0.6.
# The 500 bp junction is outside the 300 bp window around the start, and no read of that
# window reaches it, so the window around the junction must be searched (release: 0, 1.0).
# The 40 bp case counted the duplicated allele as reference in the release (10, 0.375).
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
    for length in 500 40; do
        row=$(awk -F'\t' -v l=$length 'NR > 1 && $3 == "DUP" && $4 == l {print $2 "\t" $6 "\t" $9 "\t" $10}' "$work/out.tsv")
        if [ "$row" == "$(printf '%s\t6\t4\t0.6' $([ $length == 500 ] && echo 1000 || echo 2100))" ]; then
            echo "ok: threads=$threads $length bp duplication, ref_reads 4, af 0.6"
        else
            echo "FAILED: threads=$threads $length bp duplication row: '$row' (expected start, support 6, ref_reads 4, af 0.6)"
            failures=$((failures + 1))
        fi
    done
done

# Support columns (outward_pairs, copy_ratio) of the 500 bp duplication; the expected values are
# counted independently in make_fixture.py: 3 outward pairs, one more pair with the same outer
# positions under another name (a molecule only with --countMolecules pair), pairs that face
# inward, have MAPQ 10 or a mate outside [start - 50, end + 50] are not counted.
for mode in pair:4:3.429 outerEnds:3:2.571; do
    IFS=: read -r name pairs ratio <<< "$mode"
    "$tool" -b "$fixtures/longdup.bam" -r "$fixtures/longdup.fa" -o "$work/out.tsv" --enzyme arima \
        --countMolecules $name 2> "$work/err.txt"
    row=$(awk -F'\t' '$3 == "DUP" && $4 == 500 {print $(NF-1) "\t" $NF}' "$work/out.tsv")
    header=$(head -1 "$work/out.tsv" | awk -F'\t' '{print $(NF-1) "\t" $NF}')
    if [ "$row" == "$(printf '%s\t%s' $pairs $ratio)" ] && [ "$header" == "$(printf 'outward_pairs\tcopy_ratio')" ]; then
        echo "ok: --countMolecules $name outward_pairs $pairs, copy_ratio $ratio"
    else
        echo "FAILED: --countMolecules $name '$row' (expected $pairs, $ratio)"
        failures=$((failures + 1))
    fi
done
nondup=$("$tool" -b "$fixtures/longdup.bam" -r "$fixtures/longdup.fa" -o /dev/stdout --enzyme arima 2> /dev/null | awk -F'\t' 'NR > 1 && $3 == "DUP" && $4 == 40 {print $(NF-1) "\t" $NF}')
expect_na=$(printf '0\tNA')
if [ "$nondup" == "$expect_na" ]; then echo "ok: no flank reads, copy_ratio NA"; else echo "FAILED: 40 bp row '$nondup'"; failures=$((failures + 1)); fi

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
