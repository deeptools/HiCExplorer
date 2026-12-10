#!/usr/bin/env bash
# Command line behaviour of hicHaplotypeContacts, and its agreement with the
# prototype it ports: the expected tables in fixtures/sv_haplo were written by
# caller/hap_contacts.py of the Hi-C discarded reads work on the synthetic library
# of hicStructuralVariantHaplotype_cli.sh (tests/equiv_cpp_haplo.py there compares the cool files
# pixel by pixel with cooler).
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. pixels and links tables equal the prototype's at --threads 1 and 4 and for
#     several task sizes (byte identical).
#  2b. Every label names the chromosome of its phase block (chr1:1111:1,
#      chr1:1111:1|chr2:3333:1), because phase-set numbers belong to one chromosome; the
#      prototype labelled by number alone (1111:1), so the expected tables differ from its
#      tables in the labels only (and so in the row order), not in any pixel or count.
#  3. The cool files are those of the prototype (one per label with enough pairs).
#  4. Unknown chromosome, bad region and missing index fail.
#
# Usage: hicHaplotypeContacts_cli.sh <hicHaplotypeContacts binary> <fixture directory>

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
regions="chr1:0-100000 chr2:0-500000 chr1:1250000-1350000 chr3:0-200000"

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicHaplotypeContacts\"'"

for threads in 1 4; do
    for chunk in 4000000 30000; do
        p=$work/t${threads}_c${chunk}
        "$tool" --bam "$bam" --phasedVcf "$vcf" -o "$p" --regions $regions --resolution 5000 --minCoolPairs 15 \
            --link chr1:20000-45000 chr2:50000-70000 --link chr1:1290000-1310000 chr1:20000-45000 \
            --link chr3:140000-160000 chr3:40000-60000 --threads $threads --chunkSize $chunk \
            > "$work/out.txt" 2> "$work/err.txt"
        expect "pixels threads=$threads chunk=$chunk equal the prototype" \
            cmp -s "$p.pixels.tsv" "$fixtures/expected_s1_hapc.pixels.tsv"
        expect "links threads=$threads chunk=$chunk equal the prototype" \
            cmp -s "$p.links.tsv" "$fixtures/expected_s1_hapc.links.tsv"
    done
done
# overlapping and repeated regions: a read is collected once, for the first region holding its start
"$tool" --bam "$bam" --phasedVcf "$vcf" -o "$work/ov" --regions $regions chr1:0-100000 chr1:20000-45000 \
    --resolution 5000 --minCoolPairs 15 > /dev/null 2> "$work/ov.err"
expect "overlapping regions give the same pixels" cmp -s "$work/ov.pixels.tsv" "$fixtures/expected_s1_hapc.pixels.tsv"
expect "eight cool files, one per label with >= 15 pairs" \
    bash -c "[ \$(ls '$work'/t1_c4000000.*.cool | wc -l) -eq 8 ]"
expect "cool file names (':' -> '_')" bash -c "ls '$work'/t1_c4000000.chr1_1111_1.cool '$work'/t1_c4000000.chr3_5555_2.cool > /dev/null"
expect "standard output lists the labels" grep -q "^pairs per label: {'" "$work/out.txt"

cp "$bam" "$work/noindex.bam"
expect "a BAM without index fails" bash -c "! '$tool' --bam '$work/noindex.bam' --phasedVcf '$vcf' -o '$work/y' --regions chr1:0-1000 2> '$work/err.txt'"
expect "an unknown chromosome fails" bash -c "! '$tool' --bam '$bam' --phasedVcf '$vcf' -o '$work/y' --regions chrZ:0-1000 2> '$work/err.txt'"
expect "a region without range fails" bash -c "! '$tool' --bam '$bam' --phasedVcf '$vcf' -o '$work/y' --regions chr1 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
