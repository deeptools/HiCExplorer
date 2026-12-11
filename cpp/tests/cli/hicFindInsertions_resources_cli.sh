#!/usr/bin/env bash
# The search modes and resources of hicFindInsertions (docs/sv_resources_spec.md) on the
# synthetic library of fixtures/sv_insert (see hicFindInsertions_cli.sh for what it holds):
# an AluY insertion at chrS:8001, an L1HS 3' end insertion at chrS:16000, a lentiviral
# vector segment at chrS:24000 and 300 random bases at chrS:32600.
#
# Checks:
#  1. Without any new option the tables are those of the release (expected_*.tsv), and a
#     library with class= fields changes no column of them, it only appends element_class
#     and the class and use columns of the library table.
#  2. use=START-END keeps the events of the used range and removes the hits outside it.
#  3. A transposon of the species is not labelled as the vector that contains it; the
#     class of another species is not preferred; --classify labels the events.
#  4. Intervals: restrict and relax, --regionMinSupport, split intervals count a read once,
#     threads and task size do not change the output.
#  5. Resource names through a manifest (with checksums), the environment variable and
#     the failures: wrong build or naming, wrong checksum, unknown name, bad header fields.
#
# Usage: hicFindInsertions_resources_cli.sh <hicFindInsertions binary> <fixture directory>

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
data=$fixtures/../../../../data/sv_resources
sha() { if command -v sha256sum > /dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
run() { # name, then the options; the outputs are $work/name.tsv ...
    local name=$1
    shift
    "$tool" -b "$bam" -r "$ref" -o "$work/$name.tsv" "$@" 2> "$work/$name.err"
}
fasta_record() { awk -v name="$2" '/^>/{p=($1==">" name)} p' "$1"; }

# ---- 1. nothing new, nothing changed
run plain --library "$lib" --libraryTables "$work/plain"
expect "without new options the events equal the expected table" cmp -s "$work/plain.tsv" "$fixtures/expected_events.tsv"
expect "without new options the library table equals the expected table" cmp -s "$work/plain.library.tsv" "$fixtures/expected_library.tsv"

sed -e 's/^>AluY.*/>AluY class=transposon species=human/' \
    -e 's/^>L1HS_\(.\)end.*/>L1HS_\1end class=transposon species=human/' \
    -e 's/^>lentiCRISPRv2.*/>lentiCRISPRv2 class=vector source=synthetic/' \
    -e 's/^>decoy_random500.*/>decoy_random500 class=other/' "$lib" > "$work/meta.fa"
run meta --library "$work/meta.fa" --libraryTables "$work/meta"
expect "class fields change none of the 20 columns of the events" \
    bash -c "cmp -s <(cut -f1-20 '$work/meta.tsv') '$fixtures/expected_events.tsv'"
expect "element_class is appended: transposon for AluY and L1HS, vector for the vector" \
    bash -c "[ \"\$(tail -n +3 '$work/meta.tsv' | awk -F'\t' '{print \$7\":\"\$21}' | sort -u | tr '\n' ' ')\" = '.:. AluY:transposon L1HS_3end:transposon lentiCRISPRv2:vector ' ]"
expect "the library table gets class and use" \
    bash -c "head -1 '$work/meta.library.tsv' | grep -q 'events	class	use$' && grep -q '^lentiCRISPRv2	.*	vector	\.$' '$work/meta.library.tsv'"
expect "the library table without class fields has the old columns" \
    bash -c "[ \"\$(head -1 '$work/plain.library.tsv' | awk -F'\t' '{print NF}')\" = 7 ]"

# ---- 2. use ranges
fasta_record "$lib" lentiCRISPRv2 | sed '1s/.*/>lentiCRISPRv2 class=vector/' > "$work/lenti.fa"
lenti_with() { sed "1s/.*/>lentiCRISPRv2 class=vector $1/" "$work/lenti.fa" > "$work/$2.fa"; }
lenti_with "" whole
lenti_with "use=2600-3300" in
lenti_with "use=1-2000" out
for v in whole in out; do
    run lenti_$v --library "$work/$v.fa" --libraryTables "$work/lenti_$v" --noLowConfidence
done
expect "the whole plasmid has 239 reads" bash -c "[ \$(awk -F'\t' '\$1==\"lentiCRISPRv2\"{print \$3}' '$work/lenti_whole.library.tsv') = 239 ]"
expect "use=2600-3300 drops the reads outside the range" \
    bash -c "[ \$(awk -F'\t' '\$1==\"lentiCRISPRv2\"{print \$3}' '$work/lenti_in.library.tsv') = 204 ]"
expect "use=1-2000 removes every hit (the insertions lie outside it)" \
    bash -c "[ \$(awk -F'\t' '\$1==\"lentiCRISPRv2\"{print \$3}' '$work/lenti_out.library.tsv') = 0 ] && ! tail -n +3 '$work/lenti_out.tsv' | cut -f7 | grep -q lentiCRISPRv2"
expect "the library table shows the use range, whole record coordinates stay" \
    bash -c "grep -q '	2600-3300\$' '$work/lenti_in.library.tsv' && grep -q '	1-2000\$' '$work/lenti_out.library.tsv'"
expect "the events of the used range keep their element coordinates" \
    bash -c "diff <(awk -F'\t' '\$7==\"lentiCRISPRv2\" && \$8>0' '$work/lenti_whole.tsv' | cut -f1-9) <(awk -F'\t' '\$7==\"lentiCRISPRv2\" && \$8>0' '$work/lenti_in.tsv' | cut -f1-9) > /dev/null"
expect "the events with a use range are the same for 1 and 4 threads" bash -c "
    '$tool' -b '$bam' -r '$ref' -o '$work/u1.tsv' --library '$work/in.fa' --threads 1 2> /dev/null &&
    '$tool' -b '$bam' -r '$ref' -o '$work/u4.tsv' --library '$work/in.fa' --threads 4 --chunkSize 3000 2> /dev/null &&
    cmp -s '$work/u1.tsv' '$work/u4.tsv'"

# ---- 3. the transposon of the species and the classification
# a vector record that contains the AluY consensus, listed before AluY
{ echo ">pChimera class=vector"
  fasta_record "$lib" AluY | tail -n +2
  fasta_record "$lib" lentiCRISPRv2 | tail -n +2 | head -10
  fasta_record "$work/meta.fa" AluY; } > "$work/chimera.fa"
sed -e 's/ class=[a-z]*//' -e 's/ species=[a-z]*//' "$work/chimera.fa" > "$work/chimera_plain.fa"
alu_row() { awk -F'\t' '$2==8001{print $7 ":" $21}' "$1"; }
run chim_plain --library "$work/chimera_plain.fa"
run chim_human --library "$work/chimera.fa" --species human
run chim_mouse --library "$work/chimera.fa" --species mouse
run chim_build --library "$work/chimera.fa"
expect "without classes the vector record that is listed first takes the AluY event" \
    bash -c "[ \"\$(awk -F'\t' '\$2==8001{print \$7}' '$work/chim_plain.tsv')\" = pChimera ]"
expect "with classes the transposon of the species wins the tie and is labelled transposon" \
    bash -c "[ \"\$(awk -F'\t' '\$2==8001{print \$7\":\"\$21}' '$work/chim_human.tsv')\" = AluY:transposon ]"
expect "a human transposon in a mouse sample does not win against the vector" \
    bash -c "[ \"\$(awk -F'\t' '\$2==8001{print \$7\":\"\$21}' '$work/chim_mouse.tsv')\" = pChimera:vector ]"
expect "the species of an unrecognised build is unknown: the transposon class applies" \
    bash -c "[ \"\$(awk -F'\t' '\$2==8001{print \$7\":\"\$21}' '$work/chim_build.tsv')\" = AluY:transposon ]"

run cls_human --library "$lib" --classify "$work/meta.fa" --species human
run cls_mouse --library "$lib" --classify "$work/meta.fa" --species mouse
expect "--classify does not change the 20 columns of the events" \
    bash -c "cmp -s <(cut -f1-20 '$work/cls_human.tsv') '$fixtures/expected_events.tsv'"
expect "--classify adds the label columns" \
    bash -c "head -2 '$work/cls_human.tsv' | tail -1 | grep -q 'consensus	element_class	inserted_class	inserted_element	inserted_species	inserted_kmers\$'"
expect "--classify labels the AluY event transposon, the vector events vector, the random event nothing" \
    bash -c "[ \"\$(awk -F'\t' '\$2==8001{print \$22\":\"\$23}' '$work/cls_human.tsv')\" = transposon:AluY ] &&
             [ \"\$(awk -F'\t' '\$3==23995{print \$22\":\"\$23}' '$work/cls_human.tsv')\" = vector:lentiCRISPRv2 ] &&
             [ \"\$(awk -F'\t' '\$2==32600{print \$22\":\"\$25}' '$work/cls_human.tsv')\" = .:0 ]"
expect "the human transposons of a mouse sample are transposon_other_species" \
    bash -c "[ \"\$(awk -F'\t' '\$2==8001{print \$22}' '$work/cls_mouse.tsv')\" = transposon_other_species ] &&
             [ \"\$(awk -F'\t' '\$3==23995{print \$22}' '$work/cls_mouse.tsv')\" = vector ]"
expect "the low confidence table has the same columns" \
    bash -c "head -2 '$work/cls_human.low_confidence.tsv' | tail -1 | grep -q 'inserted_kmers\$'"

# ---- 4. intervals
printf 'chrS\t7000\t9000\n' > "$work/alu.bed"
printf 'chrS\t7000\t9000\nchrS\t15000\t17000\nchrS\t8500\t9500\n' > "$work/two.bed"
run restrict --library "$lib" --regionsFile "$work/alu.bed"
run relax --library "$lib" --regionsFile "$work/alu.bed" --regionsMode relax
expect "restrict reports only the event of the interval, marked in_region" \
    bash -c "[ \"\$(tail -n +3 '$work/restrict.tsv' | cut -f2,3,7,21 | tr '\t' ' ')\" = '8001 7986 AluY 1' ]"
expect "relax searches the genome as before: the 20 columns are those of the release" \
    bash -c "cmp -s <(tail -n +2 '$work/relax.tsv' | cut -f1-20) <(tail -n +2 '$fixtures/expected_events.tsv')"
expect "relax marks only the event of the interval" \
    bash -c "[ \"\$(tail -n +3 '$work/relax.tsv' | cut -f21 | sort | uniq -c | tr -s ' ' | tr '\n' ';')\" = ' 11 0; 1 1;' ]"
for threads in 1 4; do
    for chunk in 8000000 3000; do
        run two_${threads}_${chunk} --library "$lib" --regionsFile "$work/two.bed" --threads $threads --chunkSize $chunk
    done
done
expect "intervals give the same table for any thread count and task size" bash -c "
    cmp -s '$work/two_1_8000000.tsv' '$work/two_4_8000000.tsv' && cmp -s '$work/two_1_8000000.tsv' '$work/two_1_3000.tsv' &&
    cmp -s '$work/two_1_8000000.tsv' '$work/two_4_3000.tsv'"
expect "overlapping intervals are merged: AluY and L1HS events" \
    bash -c "[ \"\$(tail -n +3 '$work/two_1_8000000.tsv' | cut -f2,7 | tr '\t' ' ' | tr '\n' ';')\" = '8001 AluY;16000 L1HS_3end;' ]"
printf 'chrS\t7900\t7999\nchrS\t8001\t8100\n' > "$work/split.bed"
printf 'chrS\t7900\t8100\n' > "$work/joined.bed"
run split --library "$lib" --regionsFile "$work/split.bed"
run joined --library "$lib" --regionsFile "$work/joined.bed"
expect "a read that overlaps two intervals is counted once" \
    bash -c "[ -s '$work/split.tsv' ] && cmp -s <(tail -n +2 '$work/split.tsv' | cut -f1-20) <(tail -n +2 '$work/joined.tsv' | cut -f1-20)"

# thresholds: the AluY event has 30 molecules, above 40 nothing of it is reported genome wide
common="--library $lib --minSupport 40 --minSingleSupport 40 --minAnchorSupport 40 --noLowConfidence"
run high $common
run high_region $common --regionsFile "$work/alu.bed" --regionsMode relax --regionMinSupport 3
run high_restrict $common --regionsFile "$work/alu.bed" --regionMinSupport 3
expect "above the thresholds the AluY event is not reported" \
    bash -c "! tail -n +3 '$work/high.tsv' | cut -f2 | grep -qx 8001"
expect "--regionMinSupport reports it inside the interval and keeps the other events" \
    bash -c "tail -n +3 '$work/high_region.tsv' | cut -f2 | grep -qx 8001 &&
             [ \$(tail -n +3 '$work/high_region.tsv' | awk -F'\t' '\$21==0' | cut -f1-20 | sort | comm -12 - <(tail -n +3 '$work/high.tsv' | cut -f1-20 | sort) | wc -l) = \$(tail -n +3 '$work/high.tsv' | wc -l) ]"
expect "the lowered threshold gives the evidence below it inside the interval (events with fewer molecules)" \
    bash -c "[ \$(tail -n +3 '$work/high_region.tsv' | awk -F'\t' '\$21==1 && \$14<40' | wc -l) -ge 2 ]"
expect "restrict with --regionMinSupport has the events of the interval only" \
    bash -c "[ \$(tail -n +3 '$work/high_restrict.tsv' | awk -F'\t' '\$21==0' | wc -l) = 0 ] && tail -n +3 '$work/high_restrict.tsv' | cut -f2 | grep -qx 8001"

# problem regions: flagged, not searched
printf 'chrS\t15000\t17000\n' > "$work/problem.bed"
run prob --library "$lib" --problemFile "$work/problem.bed"
run prob_drop --library "$lib" --problemFile "$work/problem.bed" --dropProblemRegions
expect "problem regions leave the 20 columns, add in_problem_region and mark the L1HS event" \
    bash -c "cmp -s <(tail -n +2 '$work/prob.tsv' | cut -f1-20) <(tail -n +2 '$fixtures/expected_events.tsv') &&
             [ \"\$(awk -F'\t' 'NR>2 && \$21==1{print \$2}' '$work/prob.tsv' | tr '\n' ' ')\" = '16000 ' ]"
expect "--dropProblemRegions removes it" \
    bash -c "! tail -n +3 '$work/prob_drop.tsv' | cut -f2 | grep -qx 16000 && [ \$(tail -n +3 '$work/prob_drop.tsv' | wc -l) = 11 ]"

# ---- 5. resources
res=$work/res
mkdir -p "$res/hg19" "$res/sequences"
cp "$work/alu.bed" "$res/hg19/alu_hot.bed"
cp "$lib" "$res/sequences/te.fa"
{ printf 'name\tbuild\ttype\tclass\tspecies\tfile\tsource\taccession\tlicence\tchecksum\n'
  printf 'alu_hot\thg19\tregions\t-\t-\thg19/alu_hot.bed\ttest\t-\tCC0\tsha256:%s\n' "$(sha "$res/hg19/alu_hot.bed")"
  printf 'te\tall\tsequences\ttransposon\thuman\tsequences/te.fa\ttest\t-\tCC0\tsha256:%s\n' "$(sha "$res/sequences/te.fa")"
} > "$res/manifest.tsv"
run res_regions --library "$lib" --resourceDir "$res" --resources hg19:alu_hot
expect "a region resource acts as the BED file" cmp -s "$work/res_regions.tsv" "$work/restrict.tsv"
run res_both --resourceDir "$res" --resources hg19:alu_hot,te
expect "a sequence resource is the library: the same events as --library" \
    bash -c "cmp -s <(cut -f1-20 '$work/res_both.tsv') <(cut -f1-20 '$work/restrict.tsv')"
expect "the default class of the manifest labels the records of the resource" \
    bash -c "[ \"\$(tail -n +3 '$work/res_both.tsv' | cut -f21)\" = transposon ]"
expect "the resource folder is found by HICX_SV_RESOURCES" bash -c "
    HICX_SV_RESOURCES='$res' '$tool' -b '$bam' -r '$ref' -o '$work/env.tsv' --resources hg19:alu_hot,te 2> /dev/null &&
    cmp -s '$work/env.tsv' '$work/res_both.tsv'"
expect "--resourceDir wins over the environment variable" bash -c "
    HICX_SV_RESOURCES='$work/nowhere' '$tool' -b '$bam' -r '$ref' -o '$work/env2.tsv' --resourceDir '$res' --resources hg19:alu_hot,te 2> /dev/null &&
    cmp -s '$work/env2.tsv' '$work/res_both.tsv'"
run res_tables --resourceDir "$res" --resources te --libraryTables "$work/res_tables"
expect "--libraryTables works with a sequence resource instead of --library" \
    bash -c "[ -s '$work/res_tables.library.tsv' ] && [ \$(wc -l < '$work/res_tables.library.tsv') -eq \$(wc -l < '$work/plain.library.tsv') ]"
expect "--libraryTables with only a region resource is refused" \
    bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/x.tsv' --resourceDir '$res' --resources hg19:alu_hot --libraryTables '$work/xt' 2> '$work/xt.err' && grep -q 'needs a sequence library' '$work/xt.err'"
run res_classify --library "$lib" --resourceDir "$res" --classify te --species human
expect "--classify takes a sequence resource" \
    bash -c "[ \"\$(awk -F'\t' '\$2==8001{print \$22}' '$work/res_classify.tsv')\" = transposon ]"
for shipped in fusion_breakpoints problem_blacklist_v2 problem_segdups; do
    expect "the shipped $shipped (gzip BED) loads and is refused for this BAM only by its chromosome names" \
        bash -c "! '$tool' -b '$bam' -r '$ref' -o '$work/ph.tsv' --resourceDir '$data' --resources hg19:$shipped 2> '$work/ph.err' && grep -q 'wrong chromosome naming' '$work/ph.err'"
done

fails() { # description, expected message, command...
    local description=$1 message=$2
    shift 2
    expect "$description" bash -c "! \"\$@\" 2> '$work/f.err' && grep -q -- \"\$0\" '$work/f.err'" "$message" "$@"
}
fails "an unknown resource lists the names" "available: alu_hot (hg19, regions), te" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --resourceDir "$res" --resources hg19:nothing
fails "a region resource without a build is refused" "write BUILD:alu_hot" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --resourceDir "$res" --resources alu_hot
echo "# changed" >> "$res/hg19/alu_hot.bed"
fails "a changed resource file fails the checksum" "checksum" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --resourceDir "$res" --resources hg19:alu_hot
fails "a folder without manifest is refused" "has no manifest.tsv" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --resourceDir "$work" --resources te
printf '1\t100\t200\n' > "$work/naming.bed"
fails "a BED with other chromosome names is refused" "wrong chromosome naming" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --regionsFile "$work/naming.bed"
printf 'chrS\t30000\t90000\n' > "$work/beyond.bed"
fails "a BED beyond the chromosome ends is refused" "wrong genome build" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --regionsFile "$work/beyond.bed"
fails "--regions and intervals in restrict mode are refused" "--regionsMode relax" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --regionsFile "$work/alu.bed" --regions chrS
expect "--regions with intervals in relax mode is accepted" run reg_relax --library "$lib" --regionsFile "$work/alu.bed" --regionsMode relax --regions chrS
fails "--regionMinSupport needs intervals" "needs intervals" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --regionMinSupport 2
sed '1s/.*/>lentiCRISPRv2 use=5-99999/' "$work/lenti.fa" > "$work/badrange.fa"
fails "a use range beyond the record is refused" "library record 'lentiCRISPRv2'" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --library "$work/badrange.fa"
sed '1s/.*/>lentiCRISPRv2 class=plasmid/' "$work/lenti.fa" > "$work/badclass.fa"
fails "an unknown class is refused" "unknown class 'plasmid'" \
    "$tool" -b "$bam" -r "$ref" -o "$work/x.tsv" --library "$work/badclass.fa"
expect "--help names the options" bash -c "'$tool' --help | grep -q -e '--regionsFile' && '$tool' --help | grep -q -e '--classify' && '$tool' --help | grep -q -e '--regionMinSupport'"

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
