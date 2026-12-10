#!/usr/bin/env bash
# The search modes and resources of hicMatrixStructuralVariants (docs/sv_resources_spec.md, section 6) on the
# synthetic coolers of sv_fixture_gen (events: six matrix-only candidates, two of them with a
# breakend at 10.25 Mb of chrA, two inversion breakends at 7.5 Mb of chrC).
#
# Checks:
#  1. Without a new option there is no new column and no new comment line.
#  2. Intervals: restrict keeps the candidates with a breakend in them, relax keeps all rows and
#     only adds in_region; a resource name is the BED file; the threads do not matter.
#  3. Problem regions: the events in them are artefacts (in_problem_region), --problemMode and
#     --dropProblemRegions.
#  4. Failures: unknown resource, wrong chromosome naming, --regionMinSupport without intervals.
#
# Usage: hicMatrixStructuralVariants_resources_cli.sh <hicMatrixStructuralVariants> <sv_fixture_gen>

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
sha() { if command -v sha256sum > /dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
colnum() { grep -v '^#' "$1" | head -1 | tr '\t' '\n' | grep -n -x "$2" | cut -d: -f1; }
count_where() { # file, column name, value: rows (without the header) whose column has the value
    local n
    n=$(colnum "$1" "$2")
    grep -v '^#' "$1" | awk -F'\t' -v n="$n" -v v="$3" 'NR>1 && $n==v' | wc -l | tr -d ' '
}
rows() { grep -vc '^#' "$1"; }

"$gen" "$work/ev" events 7 || { echo "FAILED: fixture"; exit 1; }
ev=("$work/ev.50000.cool" "$work/ev.250000.cool")
run() { # name, then the options; the output is $work/name.tsv
    local name=$1
    shift
    "$tool" -m "${ev[@]}" -o "$work/$name.tsv" "$@" 2> "$work/$name.err"
}

# ---- 1. nothing new, nothing changed
run plain --threads 4
expect "no in_region column without intervals" bash -c "! grep -v '^#' '$work/plain.tsv' | head -1 | grep -q in_region"
expect "no in_problem_region column without problem regions" bash -c "! grep -q in_problem_region '$work/plain.tsv'"
expect "no regions comment line" bash -c "! grep -q '^# regions:' '$work/plain.tsv'"
expect "the help lists the new options" bash -c "'$tool' --help | grep -q -- '--regionsFile' && '$tool' --help | grep -q -- '--problemMode' && '$tool' --help | grep -q -- '--dropProblemRegions'"

# ---- 2. intervals
printf 'chrA\t10000000\t10500000\n' > "$work/hot.bed"
run restrict --regionsFile "$work/hot.bed" --threads 1
run restrict4 --regionsFile "$work/hot.bed" --threads 4
expect "restrict keeps the two candidates with a breakend in the interval" test "$(($(rows "$work/restrict.tsv") - 1))" -eq 2
expect "every row of restrict has in_region 1" bash -c "[ \"\$(grep -v '^#' '$work/restrict.tsv' | awk -F'\t' 'NR>1{print \$NF}' | sort -u)\" = 1 ]"
expect "restrict is a subset of the plain rows" bash -c "
    cut -f2-8 <(grep -v '^#' '$work/restrict.tsv' | tail -n +2) | sort > '$work/a.txt'
    cut -f2-8 <(grep -v '^#' '$work/plain.tsv' | tail -n +2) | sort > '$work/b.txt'
    [ -z \"\$(comm -23 '$work/a.txt' '$work/b.txt')\" ]"
expect "the table does not depend on the threads" cmp -s "$work/restrict.tsv" "$work/restrict4.tsv"
run relax --regionsFile "$work/hot.bed" --regionsMode relax
expect "relax keeps all rows" test "$(rows "$work/relax.tsv")" -eq "$(rows "$work/plain.tsv")"
expect "relax changes no other column" bash -c "
    cmp -s <(grep -v '^#' '$work/relax.tsv' | rev | cut -f2- | rev) <(grep -v '^#' '$work/plain.tsv')"
expect "relax flags exactly the two events of the interval" bash -c "[ \"\$(grep -v '^#' '$work/relax.tsv' | awk -F'\t' 'NR>1 && \$NF==1' | wc -l)\" -eq 2 ]"
expect "the stderr names the files" bash -c "grep -q 'hot.bed' '$work/restrict.err'"

res=$work/res
mkdir -p "$res/hg19"
cp "$work/hot.bed" "$res/hg19/hot.bed"
printf 'chrC\t7400000\t7600000\n' > "$res/hg19/bad.bed"
{ printf 'name\tbuild\ttype\tclass\tspecies\tfile\tsource\taccession\tlicence\tchecksum\n'
  printf 'hot\thg19\tregions\t-\t-\thg19/hot.bed\ttest\t-\tCC0\tsha256:%s\n' "$(sha "$res/hg19/hot.bed")"
  printf 'bad\thg19\tregions\tproblem\t-\thg19/bad.bed\ttest\t-\tCC0\tsha256:%s\n' "$(sha "$res/hg19/bad.bed")"
} > "$res/manifest.tsv"
run named --resourceDir "$res" --resources hg19:hot
expect "a region resource is the BED file" bash -c "cmp -s <(grep -v '^#' '$work/named.tsv') <(grep -v '^#' '$work/restrict.tsv')"
expect "the folder is found by HICX_SV_RESOURCES" bash -c "
    HICX_SV_RESOURCES='$res' '$tool' -m '${ev[0]}' '${ev[1]}' -o '$work/env.tsv' --resources hg19:hot 2> /dev/null &&
    cmp -s <(grep -v '^#' '$work/env.tsv') <(grep -v '^#' '$work/restrict.tsv')"

# ---- 3. problem regions (read junctions: a candidate in a problem region is dropped like one of the panel of normals)
printf 'chrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\tpartners1\tpartners2\n' > "$work/j.tsv"
printf 'chrC\t7499999\tL\tchrC\t10499999\tL\tinversion\t9\t12\t0\t3\t3\n' >> "$work/j.tsv"
printf 'chrA\t27999999\tL\tchrA\t33000000\tR\tdeletion\t9\t12\t0\t3\t3\n' >> "$work/j.tsv"
run problem --junctions "$work/j.tsv" --problemFile "$res/hg19/bad.bed"
expect "problem regions add the column in_problem_region" test -n "$(colnum "$work/problem.tsv" in_problem_region)"
expect "the events of the problem region are artefacts" bash -c "
    $(declare -f colnum count_where)
    [ \"\$(count_where '$work/problem.tsv' in_problem_region 1)\" -ge 1 ] &&
    [ \"\$(count_where '$work/problem.tsv' in_problem_region 1)\" = \"\$(count_where '$work/problem.tsv' artefact_blacklist yes)\" ]"
run problem_res --junctions "$work/j.tsv" --resourceDir "$res" --resources hg19:bad
expect "a resource of the role problem is a problem region" bash -c "cmp -s <(grep -v '^#' '$work/problem_res.tsv') <(grep -v '^#' '$work/problem.tsv')"
run dropped --junctions "$work/j.tsv" --problemFile "$res/hg19/bad.bed" --dropProblemRegions
expect "--dropProblemRegions removes the events" bash -c "
    $(declare -f colnum count_where)
    [ \"\$(count_where '$work/dropped.tsv' in_problem_region 1)\" = 0 ] &&
    [ \$(( \$(grep -vc '^#' '$work/dropped.tsv') )) -lt \$(( \$(grep -vc '^#' '$work/problem.tsv') )) ]"
printf 'chrA\t10000000\t10500000\n' > "$work/hot.bed"
run restrict --regionsFile "$work/hot.bed" --threads 1
run restrict4 --regionsFile "$work/hot.bed" --threads 4
expect "restrict keeps the two candidates with a breakend in the interval" test "$(($(rows "$work/restrict.tsv") - 1))" -eq 2
expect "every row of restrict has in_region 1" bash -c "[ \"\$(grep -v '^#' '$work/restrict.tsv' | awk -F'\t' 'NR>1{print \$NF}' | sort -u)\" = 1 ]"
expect "restrict is a subset of the plain rows" bash -c "
    cut -f2-8 <(grep -v '^#' '$work/restrict.tsv' | tail -n +2) | sort > '$work/a.txt'
    cut -f2-8 <(grep -v '^#' '$work/plain.tsv' | tail -n +2) | sort > '$work/b.txt'
    [ -z \"\$(comm -23 '$work/a.txt' '$work/b.txt')\" ]"
expect "the table does not depend on the threads" cmp -s "$work/restrict.tsv" "$work/restrict4.tsv"
run relax --regionsFile "$work/hot.bed" --regionsMode relax
expect "relax keeps all rows" test "$(rows "$work/relax.tsv")" -eq "$(rows "$work/plain.tsv")"
expect "relax changes no other column" bash -c "
    cmp -s <(grep -v '^#' '$work/relax.tsv' | rev | cut -f2- | rev) <(grep -v '^#' '$work/plain.tsv')"
expect "relax flags exactly the two events of the interval" bash -c "[ \"\$(grep -v '^#' '$work/relax.tsv' | awk -F'\t' 'NR>1 && \$NF==1' | wc -l)\" -eq 2 ]"
expect "the stderr names the files" bash -c "grep -q 'hot.bed' '$work/restrict.err'"

res=$work/res
mkdir -p "$res/hg19"
cp "$work/hot.bed" "$res/hg19/hot.bed"
printf 'chrC\t7400000\t7600000\n' > "$res/hg19/bad.bed"
{ printf 'name\tbuild\ttype\tclass\tspecies\tfile\tsource\taccession\tlicence\tchecksum\n'
  printf 'hot\thg19\tregions\t-\t-\thg19/hot.bed\ttest\t-\tCC0\tsha256:%s\n' "$(sha "$res/hg19/hot.bed")"
  printf 'bad\thg19\tregions\tproblem\t-\thg19/bad.bed\ttest\t-\tCC0\tsha256:%s\n' "$(sha "$res/hg19/bad.bed")"
} > "$res/manifest.tsv"
run named --resourceDir "$res" --resources hg19:hot
expect "a region resource is the BED file" bash -c "cmp -s <(grep -v '^#' '$work/named.tsv') <(grep -v '^#' '$work/restrict.tsv')"
expect "the folder is found by HICX_SV_RESOURCES" bash -c "
    HICX_SV_RESOURCES='$res' '$tool' -m '${ev[0]}' '${ev[1]}' -o '$work/env.tsv' --resources hg19:hot 2> /dev/null &&
    cmp -s <(grep -v '^#' '$work/env.tsv') <(grep -v '^#' '$work/restrict.tsv')"

# ---- 3. problem regions (read junctions: a candidate in a problem region is dropped like one of the panel of normals)
printf 'chrom1\tpos1\tside1\tchrom2\tpos2\tside2\ttype\tsupport_dedup\tsupport_reads\tgap\tpartners1\tpartners2\n' > "$work/j.tsv"
printf 'chrC\t7499999\tL\tchrC\t10499999\tL\tinversion\t9\t12\t0\t3\t3\n' >> "$work/j.tsv"
printf 'chrA\t27999999\tL\tchrA\t33000000\tR\tdeletion\t9\t12\t0\t3\t3\n' >> "$work/j.tsv"
run problem --junctions "$work/j.tsv" --problemFile "$res/hg19/bad.bed"
expect "problem regions add the column in_problem_region" test -n "$(colnum "$work/problem.tsv" in_problem_region)"
expect "the events of the problem region are artefacts" bash -c "
    $(declare -f colnum count_where)
    [ \"\$(count_where '$work/problem.tsv' in_problem_region 1)\" -ge 1 ] &&
    [ \"\$(count_where '$work/problem.tsv' in_problem_region 1)\" = \"\$(count_where '$work/problem.tsv' artefact_blacklist yes)\" ]"
run problem_res --junctions "$work/j.tsv" --resourceDir "$res" --resources hg19:bad
expect "a resource of the role problem is a problem region" bash -c "cmp -s <(grep -v '^#' '$work/problem_res.tsv') <(grep -v '^#' '$work/problem.tsv')"
run dropped --junctions "$work/j.tsv" --problemFile "$res/hg19/bad.bed" --dropProblemRegions
expect "--dropProblemRegions removes the events" bash -c "
    [ \"\$(grep -v '^#' '$work/dropped.tsv' | awk -F'\t' 'NR>1 && \$NF==1' | wc -l)\" -eq 0 ] &&
    [ \$(( \$(grep -vc '^#' '$work/dropped.tsv') )) -lt \$(( \$(grep -vc '^#' '$work/problem.tsv') )) ]"
printf 'chrA\t1000000\t1000001\tchrC\t1000000\t1000001\tother\t1\t.\t.\n' > "$work/excl.bedpe"
run addmode --junctions "$work/j.tsv" --problemFile "$res/hg19/bad.bed" --excludeJunctions "$work/excl.bedpe"
run replace --junctions "$work/j.tsv" --problemFile "$res/hg19/bad.bed" --excludeJunctions "$work/excl.bedpe" --problemMode replace
expect "an unrelated panel of normals changes nothing in add mode" cmp -s <(grep -v '^#' "$work/addmode.tsv") <(grep -v '^#' "$work/problem.tsv")
expect "replace mode runs" test -s "$work/replace.tsv"

# ---- 4. failures
fails() { # description, expected message, command...
    local description=$1 message=$2
    shift 2
    expect "$description" bash -c "! \"\$@\" 2> '$work/f.err' && grep -q -- \"\$0\" '$work/f.err'" "$message" "$@"
}
fails "an unknown resource lists the names" "available: " \
    "$tool" -m "${ev[@]}" -o "$work/x.tsv" --resourceDir "$res" --resources hg19:nothing
fails "a region resource without a build is refused" "write BUILD:hot" \
    "$tool" -m "${ev[@]}" -o "$work/x.tsv" --resourceDir "$res" --resources hot
printf '1\t100\t200\n' > "$work/naming.bed"
fails "a BED with other chromosome names is refused" "wrong chromosome naming" \
    "$tool" -m "${ev[@]}" -o "$work/x.tsv" --regionsFile "$work/naming.bed"
fails "--regionMinSupport needs intervals" "needs intervals" \
    "$tool" -m "${ev[@]}" -o "$work/x.tsv" --regionMinSupport 2
fails "--dropProblemRegions needs problem regions" "needs problem regions" \
    "$tool" -m "${ev[@]}" -o "$work/x.tsv" --dropProblemRegions
echo "# changed" >> "$res/hg19/hot.bed"
fails "a changed resource file fails the checksum" "checksum" \
    "$tool" -m "${ev[@]}" -o "$work/x.tsv" --resourceDir "$res" --resources hg19:hot

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
