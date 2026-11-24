#!/usr/bin/env bash
# The search modes of hicPrepareVariantBam (docs/sv_resources_spec.md) on the synthetic library of
# fixtures/sv_prepare (see hicPrepareVariantBam_cli.sh).
#
# Checks:
#  1. restrict (default with intervals): only the read pairs of which a mapped record overlaps an
#     interval, and the pairs without a mapped record, are written, whole (the mates outside
#     the intervals stay by name); the file does not depend on the thread count.
#  2. relax writes every pair: the records equal those of a run without intervals.
#  3. Problem regions: the aligned bases inside them get base quality 2, nothing else changes.
#  4. The failures.
#
# Usage: hicPrepareVariantBam_resources_cli.sh <hicPrepareVariantBam binary> <fixture directory>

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

m1=$fixtures/synth_m1.bam
m2=$fixtures/synth_m2.bam
samtools=${SAMTOOLS:-$(command -v samtools || true)}
have_samtools=false
if [ -n "$samtools" ] && [ -x "$samtools" ]; then have_samtools=true; fi
run() { # name, then the options; the output is $work/name.bam and the log $work/name.err
    local name=$1
    shift
    "$tool" --mate1 "$m1" --mate2 "$m2" -o "$work/$name.bam" --tmpDir "$work" "$@" 2> "$work/$name.err"
}
pairs_of() { sed -n 's/^hicPrepareVariantBam: \([0-9]*\) pairs, .*/\1/p' "$1"; }

printf 'chrA\t3000\t4000\nchrB\t2400\t2500\n' > "$work/i.bed"
printf 'chrA\t3000\t3500\nchrA\t3520\t4000\nchrB\t2400\t2500\n' > "$work/gap.bed"
printf 'chrA\t3000\t4000\n' > "$work/problem.bed"
printf '7\t3000\t4000\n' > "$work/bad.bed"

run plain
run restrict --regionsFile "$work/i.bed"
run restrict_t1 --regionsFile "$work/gap.bed" --threads 1
run restrict_t4 --regionsFile "$work/gap.bed" --threads 4
run relax --regionsFile "$work/i.bed" --regionsMode relax
expect "the run without intervals writes 1115 pairs" test "$(pairs_of "$work/plain.err")" = 1115
expect "restrict writes the pairs of the intervals only" \
    bash -c "[ \"\$(sed -n 's/^hicPrepareVariantBam: \([0-9]*\) pairs, .*/\1/p' '$work/restrict.err')\" -lt 1115 ] && grep -q 'pairs outside the intervals left out' '$work/restrict.err'"
expect "the pairs written and the pairs left out are all pairs" \
    bash -c "[ \$(( $(pairs_of "$work/restrict.err") + $(sed -n 's/.*: \([0-9]*\) pairs outside.*/\1/p' "$work/restrict.err") )) = 1115 ]"
expect "the restricted file does not depend on the thread count" cmp -s "$work/restrict_t1.bam" "$work/restrict_t4.bam"
expect "the intervals are logged" grep -q "i.bed" "$work/restrict.err"
expect "relax writes every pair, as without intervals" bash -c "[ \"\$(sed -n 's/^hicPrepareVariantBam: \([0-9]*\) pairs, .*/\1/p' '$work/relax.err')\" = 1115 ]"

if $have_samtools; then
    "$samtools" view "$work/plain.bam" > "$work/plain.sam"
    "$samtools" view "$work/relax.bam" > "$work/relax.sam"
    "$samtools" view "$work/restrict.bam" > "$work/restrict.sam"
    expect "relax records equal the records without intervals" cmp -s "$work/plain.sam" "$work/relax.sam"
    # the read names with a mapped record that overlaps an interval, or without a mapped record (from the input)
    for m in "$m1" "$m2"; do "$samtools" view "$m"; done | awk -F'\t' '
        function span(cigar,   n, op, len) { n = 0; while (match(cigar, /^[0-9]+[MIDNSHP=X]/)) { len = substr(cigar, 1, RLENGTH - 1) + 0; op = substr(cigar, RLENGTH, 1); if (op ~ /[MDN=X]/) n += len; cigar = substr(cigar, RLENGTH + 1) } return n }
        { name = $1; seen[name] = 1
          if (int($2 / 4) % 2 == 0 && $3 != "*") { mapped[name] = 1; e = $4 - 1 + span($6); if (($3=="chrA" && $4-1 < 4000 && e > 3000) || ($3=="chrB" && $4-1 < 2500 && e > 2400)) inside[name] = 1 } }
        END { for (n in seen) if (!(n in mapped) || (n in inside)) print n }' | sort > "$work/expected_names.txt"
    cut -f1 "$work/restrict.sam" | sort -u > "$work/names.txt"
    expect "the restricted file has the read pairs of the intervals and the unplaced tail" cmp -s "$work/names.txt" "$work/expected_names.txt"
    expect "the pairs are whole: every read has both mates" \
        bash -c "[ -z \"\$(awk -F'\t' '{ if (int(\$2 / 64) % 2) a[\$1]=1; if (int(\$2 / 128) % 2) b[\$1]=1 } END { for (n in a) if (!(n in b)) print n; for (n in b) if (!(n in a)) print n }' '$work/restrict.sam')\" ]"
    expect "there are records far away from the intervals (the mates by name)" \
        bash -c "awk -F'\t' '\$3==\"chrA\" && \$4 < 2000 { found = 1 } END { exit !found }' '$work/restrict.sam'"
    expect "without problem regions the base qualities are those of the run without options" bash -c "cmp -s <(cut -f11 '$work/plain.sam') <(cut -f11 '$work/relax.sam')"

    # ---- 3. problem regions
    run problem --problemFile "$work/problem.bed"
    "$samtools" view "$work/problem.bam" > "$work/problem.sam"
    # the mate score tag ms (sum of the qualities of at least 15) follows the qualities, so it may differ
expect "problem regions change the base qualities, not the placement, cigar or sequence of a record" \
    bash -c "cmp -s <(cut -f1,3-10 '$work/plain.sam') <(cut -f1,3-10 '$work/problem.sam')"
    expect "the log counts the masked bases" grep -q "bases in problem regions masked" "$work/problem.err"
    # the quality string of an aligned base at chrA:3000-4000 (0-based) is # (quality 2) in the problem run
    expect "every aligned base in the problem region has quality 2" \
        bash -c "awk -F'\t' '
            \$3==\"chrA\" && int(\$2 / 4) % 2 == 0 && \$11 != \"*\" {
                cigar = \$6; ref = \$4 - 1; q = 0
                while (match(cigar, /^[0-9]+[MIDNSHP=X]/)) {
                    len = substr(cigar, 1, RLENGTH - 1) + 0; op = substr(cigar, RLENGTH, 1); cigar = substr(cigar, RLENGTH + 1)
                    if (op ~ /[M=X]/) { for (i = 0; i < len; i++) { if (ref + i >= 3000 && ref + i < 4000) { total++; if (substr(\$11, q + i + 1, 1) != \"#\") bad++ } } }
                    if (op ~ /[MIS=X]/) q += len
                    if (op ~ /[MDN=X]/) ref += len
                }
            }
            END { exit !(total > 0 && bad == 0) }' '$work/problem.sam'"
    expect "bases outside the problem region keep their quality" \
        bash -c "[ \"\$(awk -F'\t' '\$3==\"chrB\"' '$work/problem.sam' | cut -f11 | md5sum)\" = \"\$(awk -F'\t' '\$3==\"chrB\"' '$work/plain.sam' | cut -f11 | md5sum)\" ]"
else
    echo "skipped: no samtools, records not compared"
fi
run problem_none --problemFile "$work/problem.bed" --mask 0
expect "problem regions are masked also without --mask" grep -q "bases in problem regions masked" "$work/problem_none.err"

# ---- 4. failures
expect "a BED with the naming of another assembly is refused" \
    bash -c "! '$tool' --mate1 '$m1' --mate2 '$m2' -o '$work/x.bam' --regionsFile '$work/bad.bed' 2> '$work/err.txt' && grep -q 'bad.bed' '$work/err.txt'"
expect "a missing BED is refused" \
    bash -c "! '$tool' --mate1 '$m1' --mate2 '$m2' -o '$work/x.bam' --regionsFile '$work/none.bed' 2> /dev/null"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
