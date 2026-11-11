#!/usr/bin/env bash
# Command line behaviour of hicFindInsertions and its agreement with the oracle of the
# parts that have one.
#
# Fixtures (fixtures/sv_insert; the simulation is tests/synth_insertions.py of the Hi-C
# discarded reads work, the equivalence script tests/equiv_cpp_insertions.py there):
#  * synthetic.bam: 40 kb of hg19 with four insertions (an AluY consensus with poly-A tail
#    and a 14 bp target site duplication, heterozygous; an L1HS 3' end fragment in reverse
#    orientation, 12 bp TSD; a lentiviral vector segment, 5 bp TSD, heterozygous; 300 random
#    bases without TSD), 12,000 simulated Hi-C pairs of 2 x 100 bp with GATCGATC ligation
#    junctions, each mate aligned alone with bwa mem; truth.tsv has the insertions,
#  * control.bam: the same library without insertions,
#  * kmer.bam: 3,000 unmapped reads (substrings of kmer_lib.fa on both strands, with
#    substitutions, Ns and flanks); expected_kmer_hits.txt are the reads bbduk 39.01
#    (k=25, hdist=0, the search of scripts/transgene.py) reports as hits.
#
# Checks:
#  1. --help-json succeeds and looks like a tool spec.
#  2. The events and the library table of the synthetic library equal the expected files at
#     --threads 1 and 4 and for several task sizes (byte identical).
#  3. Every simulated insertion is found within 5 bp, with the right library sequence and
#     orientation (none for the random sequence).
#  4. The control library has no event.
#  5. The k-mer hits equal bbduk's, at 1 and 4 threads.
#  6. A BAM without index, an unknown region and an unknown enzyme fail, as do an even k-mer
#     size and --libraryTables without a library.
#
# Usage: hicFindInsertions_cli.sh <hicFindInsertions binary> <fixture directory>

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

bam=$fixtures/synthetic.bam
ref=$fixtures/ref.fa
lib=$fixtures/library.fa

expect "--help-json is a tool spec" bash -c "'$tool' --help-json | grep -q '\"tool\": *\"hicFindInsertions\"'"

for threads in 1 4; do
    for chunk in 8000000 3000; do
        out=$work/ev_t${threads}_c${chunk}
        "$tool" -b "$bam" -r "$ref" -o "$out.tsv" --library "$lib" --libraryTables "$out" \
            --threads $threads --chunkSize $chunk 2> "$work/err.txt"
        expect "events threads=$threads chunk=$chunk equal the expected table" \
            cmp -s "$out.tsv" "$fixtures/expected_events.tsv"
        expect "low confidence events threads=$threads chunk=$chunk equal the expected table" \
            cmp -s "$out.low_confidence.tsv" "$fixtures/expected_low_confidence.tsv"
        expect "library table threads=$threads chunk=$chunk equals the expected table" \
            cmp -s "$out.library.tsv" "$fixtures/expected_library.tsv"
    done
done

"$tool" -b "$bam" -r "$ref" -o "$work/nolow.tsv" --library "$lib" --noLowConfidence 2> "$work/err.txt"
expect "--noLowConfidence writes no low confidence file and the same confident events" \
    bash -c "[ ! -e '$work/nolow.low_confidence.tsv' ] && cmp -s '$work/nolow.tsv' '$fixtures/expected_events.tsv'"
expect "every low confidence event has one junction or anchors only, no library sequence" \
    bash -c "! awk -F'\t' 'NR>2 && (\$5==\"pair\" || \$7!=\".\")' '$fixtures/expected_low_confidence.tsv' | grep -q ."

# Every insertion of truth.tsv (name chrom pos right_pos tsd element strand ...) is an event
# whose pos or right_pos is within 5 bp, with the element and strand of the truth.
truth_found() {
    awk -F'\t' -v tol=5 '
        NR == FNR { if (FNR > 1) { n++; p[n] = $3; r[n] = $4; e[n] = $6; s[n] = $7 } next }
        /^#/ || $1 == "chrom" { next }
        {
            for (i = 1; i <= n; i++) {
                near = ($2 != "NA" && ($2 - p[i] <= tol && p[i] - $2 <= tol || $2 - r[i] <= tol && r[i] - $2 <= tol)) ||
                       ($3 != "NA" && ($3 - p[i] <= tol && p[i] - $3 <= tol || $3 - r[i] <= tol && r[i] - $3 <= tol))
                if (near && $7 == (e[i] == "." ? "." : e[i]) && $6 == s[i]) { found[i] = 1 }
            }
        }
        END { for (i = 1; i <= n; i++) if (!found[i]) { print "missing insertion " i > "/dev/stderr"; bad = 1 } exit bad }
    ' "$fixtures/truth.tsv" "$1"
}
expect "all four simulated insertions are found with element and orientation" \
    truth_found "$fixtures/expected_events.tsv"

"$tool" -b "$fixtures/control.bam" -r "$ref" -o "$work/control.tsv" --library "$lib" --threads 2 2> "$work/err.txt"
expect "the control library has no event" \
    bash -c "[ \$(grep -vc '^#\\|^chrom' '$work/control.tsv') -eq 0 ]"

for threads in 1 4; do
    "$tool" -b "$fixtures/kmer.bam" -r "$fixtures/kmer_ref.fa" -o "$work/k.tsv" --library "$fixtures/kmer_lib.fa" \
        --libraryTables "$work/k" --detailTables --clipWindow 0 --threads $threads 2> "$work/err.txt"
    tail -n +2 "$work/k.hit_reads.tsv" | cut -f1 | LC_ALL=C sort > "$work/k_hits.txt"
    expect "k-mer hits equal bbduk's at threads=$threads" cmp -s "$work/k_hits.txt" "$fixtures/expected_kmer_hits.txt"
done

cp "$bam" "$work/noindex.bam"
expect "a BAM without index fails" bash -c "! '$tool' -b '$work/noindex.bam' -r '$ref' -o '$work/x.tsv' 2> '$work/err.txt'"
expect "an unknown region fails" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --regions chrZ 2> '$work/err.txt'"
expect "an unknown enzyme is refused" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --enzyme ecori 2> '$work/err.txt'"
expect "an even k-mer size is refused" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --library '$lib' --kmer 24 2> '$work/err.txt'"
expect "--libraryTables needs a library" bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --libraryTables '$work/x' 2> '$work/err.txt'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
