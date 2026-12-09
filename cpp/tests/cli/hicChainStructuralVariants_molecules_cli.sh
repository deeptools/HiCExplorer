#!/usr/bin/env bash
# Molecule evidence of hicChainStructuralVariants (--junctionPairs, --walks).
#
# fixtures/sv_walks_chain/mol.*: three junctions that form A - [X..Y] - B - [X'..Y'] - C
# (J1, J2, J3) and a decoy J4 that competes for the breakend of J1 but never lies on one
# molecule with it (one molecule at most, below --minPairMolecules). The junction table of
# hicMoleculeWalks has positions a few bp off the calls and one junction with swapped breakends.
# The walk table has a reversed walk and a molecule whose segment between J1 and J2 lies on
# another chromosome (not counted). bam.*: the contact library of fixtures/sv_haplo with
# junction pairs: a molecule link that takes a breakend from a contact link, a link with both
# kinds of evidence, one pair below the threshold and a pair of a call below --minSupport.
# The expected tables were checked by hand against the fixture design.
#
# Checks:
#  1. Without the new options the output equals that of the tables in sv_haplo (byte identical).
#  2. --junctionPairs, --walks and both (same run: the larger count) give the expected tables,
#     without a contact BAM, at --threads 1 and 4.
#  3. With the contact BAM the tables equal the expected ones at --threads 1 and 4; the evidence
#     column holds contacts, molecules, both and uninformative.
#  4. --minPairMolecules 5 removes the molecule links of the decoy case; --matchTolerance 1
#     matches no junction; a missing contact BAM without molecule input and a wrong
#     --moleculeJunctions count fail.
#
# Usage: hicChainStructuralVariants_molecules_cli.sh <hicChainStructuralVariants binary> <fixture directory (tests/fixtures)>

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

w=$fixtures/sv_walks_chain
h=$fixtures/sv_haplo

for threads in 1 4; do
    "$tool" --contactBam "$h/chain1.bam" --calls "$h/chain1.calls.tsv" -o "$work/plain$threads" --threads $threads \
        > "$work/out.txt" 2> "$work/err.txt"
    expect "without molecule options links equal the plain tables threads=$threads" \
        cmp -s "$work/plain$threads.links.tsv" "$h/expected_chain_default.links.tsv"
    expect "without molecule options chains equal the plain tables threads=$threads" \
        cmp -s "$work/plain$threads.chains.tsv" "$h/expected_chain_default.chains.tsv"

    "$tool" --calls "$w/mol.calls.tsv" --junctionPairs "$w/mol.junction_pairs.tsv" -o "$work/p$threads" \
        --threads $threads > "$work/out.txt" 2> "$work/err.txt"
    expect "junction pairs without a BAM: links threads=$threads" \
        cmp -s "$work/p$threads.links.tsv" "$w/expected_pairs.links.tsv"
    expect "junction pairs without a BAM: chains threads=$threads" \
        cmp -s "$work/p$threads.chains.tsv" "$w/expected_pairs.chains.tsv"

    "$tool" --calls "$w/mol.calls.tsv" --walks "$w/mol.walks.tsv" -o "$work/w$threads" --threads $threads \
        > /dev/null 2> "$work/err.txt"
    expect "walks without a BAM: links threads=$threads" \
        cmp -s "$work/w$threads.links.tsv" "$w/expected_walks.links.tsv"
    expect "walks without a BAM: chains threads=$threads" \
        cmp -s "$work/w$threads.chains.tsv" "$w/expected_walks.chains.tsv"

    "$tool" --calls "$w/mol.calls.tsv" --junctionPairs "$w/mol.junction_pairs.tsv" --walks "$w/mol.walks.tsv" \
        -o "$work/pw$threads" --threads $threads > /dev/null 2> "$work/err.txt"
    expect "pairs and walks of one run use the larger count threads=$threads" \
        cmp -s "$work/pw$threads.links.tsv" "$w/expected_walks.links.tsv"

    "$tool" --contactBam "$h/chain1.bam" --calls "$h/chain1.calls.tsv" --junctionPairs "$w/bam.junction_pairs.tsv" \
        -o "$work/b$threads" --threads $threads > "$work/outb$threads.txt" 2> "$work/err.txt"
    expect "contacts and molecules: links threads=$threads" \
        cmp -s "$work/b$threads.links.tsv" "$w/expected_bam.links.tsv"
    expect "contacts and molecules: chains threads=$threads" \
        cmp -s "$work/b$threads.chains.tsv" "$w/expected_bam.chains.tsv"
done

expect "the decoy junction is not linked" bash -c "! grep -q 'chr6' '$work/p1.links.tsv'"
expect "without a BAM only links with molecules are kept" bash -c "! grep -q 'uninformative' '$work/p1.links.tsv'"
expect "three junctions form one chain" bash -c "grep -q '^C1	3	' '$work/p1.chains.tsv'"
expect "walk table counts four molecules for J1-J2 (reversed walk included, off-segment walk not)" \
    bash -c "grep -q 'chr1:1000000-1000800	800	chr1:3000000R	templated_insertion	9	8	NA	NA	NA	NA	molecules	4	800' '$work/w1.links.tsv'"
expect "evidence kinds are counted on standard output" \
    grep -q '^links by evidence: contacts 1, molecules 2, both 1, uninformative 2$' "$work/outb1.txt"
expect "a molecule link takes the breakend of a contact link" \
    bash -c "grep -q 'chr1:1000000L	chr2:100000-102000.*molecules	3	2000' '$work/b1.links.tsv'"

"$tool" --calls "$w/mol.calls.tsv" --junctionPairs "$w/mol.junction_pairs.tsv" --minPairMolecules 5 -o "$work/m5" > "$work/out.txt" 2> "$work/err.txt"
expect "--minPairMolecules 5 links nothing" bash -c "[ \$(wc -l < '$work/m5.links.tsv') -eq 1 ]"
"$tool" --calls "$w/mol.calls.tsv" --junctionPairs "$w/mol.junction_pairs.tsv" --matchTolerance 1 -o "$work/t1" > /dev/null 2> "$work/err.txt"
expect "--matchTolerance 1 matches no junction" bash -c "[ \$(wc -l < '$work/t1.links.tsv') -eq 1 ]"
"$tool" --calls "$w/mol.calls.tsv" --junctionPairs "$w/mol.junction_pairs.tsv" --moleculeJunctions "$w/mol.junctions.tsv" "$w/mol.junctions.tsv" -o "$work/x" > /dev/null 2> "$work/err.txt"
expect "a wrong number of --moleculeJunctions fails" test $? -ne 0
"$tool" --calls "$w/mol.calls.tsv" -o "$work/x" > /dev/null 2> "$work/err.txt"
expect "neither a BAM nor molecule input fails" test $? -ne 0
"$tool" --calls "$w/mol.calls.tsv" --junctionPairs "$w/mol.junction_pairs.tsv" --moleculeJunctions "$w/mol.junctions.tsv" -o "$work/ex" > /dev/null 2> "$work/err.txt"
expect "--moleculeJunctions names the table explicitly" cmp -s "$work/ex.links.tsv" "$w/expected_pairs.links.tsv"
printf '#format=hicexplorer-walks version=2\n' > "$work/v2.walks.tsv"
"$tool" --calls "$w/mol.calls.tsv" --walks "$work/v2.walks.tsv" --moleculeJunctions "$w/mol.junctions.tsv" -o "$work/x" > /dev/null 2> "$work/err.txt"
expect "an unknown walk table version fails" test $? -ne 0

# intervals together with molecule evidence: the columns of the intervals come before the columns of the molecules
printf 'chr2\t100000\t100100\nchr4\t150000\t150500\n' > "$work/a.bed"
"$tool" --contactBam "$h/chain1.bam" --calls "$h/chain1.calls.tsv" --junctionPairs "$w/bam.junction_pairs.tsv" \
    --regionsFile "$work/a.bed" --regionsMode relax -o "$work/rb" > /dev/null 2> "$work/err.txt"
expect "intervals and molecules: the header has in_region before evidence" \
    bash -c "head -n 1 '$work/rb.links.tsv' | awk -F'\t' '{ exit !(\$12 == \"in_region\" && \$13 == \"evidence\" && NF == 15) }'"
expect "intervals and molecules: the other columns equal the run without intervals" \
    bash -c "paste <(cut -f1-11 '$work/rb.links.tsv') <(cut -f13- '$work/rb.links.tsv') | cmp -s - '$w/expected_bam.links.tsv'"
"$tool" --calls "$w/mol.calls.tsv" --junctionPairs "$w/mol.junction_pairs.tsv" --regionsFile "$work/a.bed" -o "$work/rn" \
    > /dev/null 2> "$work/err.txt"
expect "intervals without --contactBam fail" test $? -ne 0

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
