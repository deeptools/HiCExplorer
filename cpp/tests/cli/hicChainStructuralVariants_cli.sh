#!/usr/bin/env bash
# Command line behaviour of hicChainStructuralVariants, and its agreement with the prototype it
# ports: the expected tables in fixtures/sv_haplo were written by
# caller/chain_junctions.py of the Hi-C discarded reads work (candidate links kept in
# generation order, see docs/tools/hicChainStructuralVariants.md) on a synthetic contact library:
# a templated insertion, a chain of three junctions, adjacent deletions, a cycle,
# a hub breakend, a near duplicate call and a weak call, with filtered contact reads
# (duplicates, low MAPQ, MQ tag). tests/equiv_cpp_haplo.py there has the full
# comparison, also on MOLM-13 data.
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. Default options and --minSupport 7 equal the prototype's tables at
#     --threads 1 and 4 (byte identical).
#  3. A second calls table is read; a BAM without index and an unknown breakend
#     chromosome fail.
#
# Usage: hicChainStructuralVariants_cli.sh <hicChainStructuralVariants binary> <fixture directory>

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

bam=$fixtures/chain1.bam
calls=$fixtures/chain1.calls.tsv

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicChainStructuralVariants\"'"

for threads in 1 4; do
    "$tool" --contactBam "$bam" --calls "$calls" -o "$work/d$threads" --threads $threads \
        > "$work/out.txt" 2> "$work/err.txt"
    expect "default links threads=$threads equal the prototype" \
        cmp -s "$work/d$threads.links.tsv" "$fixtures/expected_chain_default.links.tsv"
    expect "default chains threads=$threads equal the prototype" \
        cmp -s "$work/d$threads.chains.tsv" "$fixtures/expected_chain_default.chains.tsv"
    "$tool" --contactBam "$bam" --calls "$calls" -o "$work/s$threads" --minSupport 7 --threads $threads > /dev/null \
        2> "$work/err.txt"
    expect "--minSupport 7 links threads=$threads equal the prototype" \
        cmp -s "$work/s$threads.links.tsv" "$fixtures/expected_chain_support7.links.tsv"
    expect "--minSupport 7 chains threads=$threads equal the prototype" \
        cmp -s "$work/s$threads.chains.tsv" "$fixtures/expected_chain_support7.chains.tsv"
done
expect "standard output counts junctions, candidates, links and chains" \
    grep -q '^junctions [0-9]*, candidate links [0-9]*, links 6, chains 4$' "$work/out.txt"

"$tool" --contactBam "$bam" --calls "$calls" "$fixtures/chain1.calls2.tsv" -o "$work/two" --threads 2 > /dev/null 2> "$work/err.txt"
expect "two calls tables are read" test -s "$work/two.links.tsv"

cp "$bam" "$work/noindex.bam"
expect "a BAM without index fails" bash -c "! '$tool' --contactBam '$work/noindex.bam' --calls '$calls' -o '$work/x' 2> '$work/err.txt'"
printf 'chrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\nchrZ\t100\tL\tchr1\t200\tR\tx\t9\nchr1\t300\tR\tchr1\t400\tL\tx\t9\n' > "$work/badchrom.tsv"
expect "an unknown breakend chromosome fails" bash -c "! '$tool' --contactBam '$bam' --calls '$work/badchrom.tsv' -o '$work/x' 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
