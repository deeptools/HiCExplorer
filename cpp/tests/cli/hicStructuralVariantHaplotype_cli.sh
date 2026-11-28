#!/usr/bin/env bash
# Command line behaviour of hicStructuralVariantHaplotype, and its agreement with the prototype it
# ports: the expected tables in fixtures/sv_haplo were written by
# caller/event_haplotype.py of the Hi-C discarded reads work on the same synthetic
# library (tests/equiv_cpp_haplo.py there): phased SNVs in several phase blocks,
# breakends of both sides (other chromosome, more than 1 Mb apart on one
# chromosome, less than 1 Mb apart), insertions, deletions, SNVs, an MNV, a phased
# SNV, duplicates, QC-fail, secondary and supplementary records, low MAPQ, low
# base quality and unmapped mates.
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. Default options equal the prototype's table at --threads 1 and 4 (byte identical).
#  3. --farOnly, --holdout and --top/--minSupport equal the prototype's tables.
#  4. A BAM without index, a missing event source and an unknown chromosome fail.
#
# Usage: hicStructuralVariantHaplotype_cli.sh <hicStructuralVariantHaplotype binary> <fixture directory>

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

bam=$fixtures/s1.bam
vcf=$fixtures/s1.phased.vcf
junc=$fixtures/s1.junctions.tsv
events=$fixtures/s1.events.vcf

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicStructuralVariantHaplotype\"'"

for threads in 1 4; do
    "$tool" --bam "$bam" --phasedVcf "$vcf" -o "$work/default_t$threads.tsv" --junctions "$junc" \
        --eventsVcf "$events" --threads $threads > "$work/out.txt" 2> "$work/err.txt"
    expect "default threads=$threads equals the prototype" \
        cmp -s "$work/default_t$threads.tsv" "$fixtures/expected_s1_default.tsv"
done
expect "standard output reports events and assigned" grep -q '^events 18, assigned ' "$work/out.txt"

"$tool" --bam "$bam" --phasedVcf "$vcf" -o "$work/far.tsv" --junctions "$junc" --eventsVcf "$events" \
    --farOnly --threads 2 > /dev/null 2> "$work/err.txt"
expect "--farOnly equals the prototype" cmp -s "$work/far.tsv" "$fixtures/expected_s1_farOnly.tsv"

"$tool" --bam "$bam" --phasedVcf "$vcf" -o "$work/holdout.tsv" --junctions "$junc" --eventsVcf "$events" \
    --holdout --threads 2 > /dev/null 2> "$work/err.txt"
expect "--holdout equals the prototype" cmp -s "$work/holdout.tsv" "$fixtures/expected_s1_holdout.tsv"

"$tool" --bam "$bam" --phasedVcf "$vcf" -o "$work/top.tsv" --junctions "$junc" --eventsVcf "$events" \
    --top 2 --minSupport 8 --threads 2 > /dev/null 2> "$work/err.txt"
expect "--top 2 --minSupport 8 equals the prototype" cmp -s "$work/top.tsv" "$fixtures/expected_s1_top2.tsv"

cp "$bam" "$work/noindex.bam"
expect "a BAM without index fails" bash -c "! '$tool' --bam '$work/noindex.bam' --phasedVcf '$vcf' -o '$work/x.tsv' --junctions '$junc' 2> '$work/err.txt'"
expect "no event source fails" bash -c "! '$tool' --bam '$bam' --phasedVcf '$vcf' -o '$work/x.tsv' 2> '$work/err.txt'"
printf '#x\nchrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\nchrZ\t100\tL\tchr1\t200\tR\tx\t9\n' > "$work/badchrom.tsv"
expect "an unknown chromosome fails" bash -c "! '$tool' --bam '$bam' --phasedVcf '$vcf' -o '$work/x.tsv' --junctions '$work/badchrom.tsv' 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
