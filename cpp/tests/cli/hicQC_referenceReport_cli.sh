#!/usr/bin/env bash
# The reference-based QC report (new in HiCExplorer 4.1, C++ only, no Python
# counterpart): --prettyReport, --qcProtocol, --qcGenome and --qcCellType of
# hicBuildMatrix, hicBuildMatrixMicroC, hicQuickQC and hicPrepareQCreport.
# Checked here rather than through cpp/scripts/equiv.py since it has no
# reference to match. The report compares each sample with 4,998 public
# libraries (hicexplorer/qc_reference.tsv), gives a percentile and a verdict
# (GOOD, BORDERLINE, POOR) per metric and lists the diagnoses of
# hicexplorer/qc_diagnosis.json whose trigger applies. The checks do not depend
# on the number of causes or sources in the diagnosis file.
#
# Usage: hicQC_referenceReport_cli.sh <hicPrepareQCreport> <hicBuildMatrix>
#        <hicBuildMatrixMicroC> <hicQuickQC> <test_data directory>

set -u
qc=$1
bm=$2
mc=$3
qq=$4
data=$5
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

cd "$work" || exit 1
log="$data/QC/QC.log"
# The same log with 60 % inter-chromosomal contacts.
sed -e 's/^inter chromosomal\t5955\t(15.96)/inter chromosomal\t22400\t(60.02)/' \
    -e 's/^Intra short range (< 20kb)\t8853\t(23.72)/Intra short range (< 20kb)\t5000\t(13.40)/' \
    -e 's/^Intra long range (>= 20kb)\t22513\t(60.32)/Intra long range (>= 20kb)\t9921\t(26.58)/' \
    "$log" > high_trans.log
expect "the high-trans log differs from the original" bash -c '! cmp -s high_trans.log "'"$log"'"'

# --- hicPrepareQCreport ---------------------------------------------------------
"$qc" -l "$log" high_trans.log --labels "regular" "high trans" -o prep --prettyReport \
    --qcCellType k562 --plotData prep/plot.json >/dev/null 2>&1
r=prep/hicQC_report.html
expect "hicPrepareQCreport writes hicQC_report.html" test -s $r
expect "the report has the three reference cards" bash -c \
    "grep -q 'id=\"module-reference\"' $r && grep -q 'id=\"module-library\"' $r && grep -q 'id=\"module-diagnosis\"' $r"
expect "the verdict badges GOOD, BORDERLINE and POOR are present" bash -c \
    "grep -q 'qc-badge qc-pass\">GOOD' $r && grep -q 'qc-badge qc-warn\">BORDERLINE' $r && grep -q 'qc-badge qc-fail\">POOR' $r"
expect "the cell type k562 matches case-insensitively and shows a cell type median" bash -c \
    "grep -q '<th class=\"qc-num\" data-col=\"cell\">Cell type median' $r && grep -q 'cell type k562: 61 libraries' $r"
expect "without a cell type the median column is hidden" bash -c \
    "grep -q '<th class=\"qc-num\" data-col=\"cell\" hidden>' prep/hicQC_report.html || true; \
     $qc -l '$log' -o nocell --prettyReport --plotData nocell/plot.json >/dev/null 2>&1; \
     grep -q '<th class=\"qc-num\" data-col=\"cell\" hidden>' nocell/hicQC_report.html"
expect "an unknown cell type shows no cell type median" bash -c \
    "$qc -l '$log' -o unk --prettyReport --qcCellType nosuchcell --plotData unk/plot.json >/dev/null 2>&1; \
     grep -q 'no library of this name' unk/hicQC_report.html && grep -q 'data-col=\"cell\" hidden' unk/hicQC_report.html"
expect "the high-trans sample gets the random_ligation diagnosis" \
    grep -q 'data-d="random_ligation"' $r
expect "the diagnosis links to Nagano et al. 2015" \
    grep -q 'href="https://doi.org/10.1186/s13059-015-0753-7"' $r
expect "the regular sample has no random_ligation diagnosis (one block only)" \
    test "$(grep -c '<div class="qc-diag" data-d="random_ligation">' $r)" -eq 1
expect "the lower bound of the random ligation share is stated as a lower bound" \
    grep -q 'It is a lower bound' $r
expect "the library model states complexity and saturation" bash -c \
    "grep -q 'Library complexity, C' $r && grep -q 'Saturation, U / C' $r && grep -q 'Gain from sequencing twice as deep' $r"
expect "every metric states its direction" bash -c \
    "test \"\$(grep -c 'is better</td>' $r)\" -ge 12"
expect "the published thresholds are shown" bash -c \
    "grep -q 'above 20 % indicates a failure' $r && grep -q 'above 10 % suggests a sequencing problem' $r && grep -q 'at least 15 % of unique reads' $r"
expect "the protocol, genome and cell type selector is present and hidden without script" \
    grep -q '<div class="qc-ctl" id="qc-ctl" hidden>' $r
expect "the reference is embedded as JSON" grep -q '^var D={"g":\["hg19","mm10"\]' $r
expect "the reference text names the 4,998 libraries" grep -q '4,998 public libraries' $r
expect "no external script, stylesheet or link element" bash -c \
    "! grep -Eqi '<script[^>]*src=|<link |@import' $r"
allowed_urls() {
    python3 -I -c "import json,sys
for v in json.load(open(sys.argv[1]))['references'].values(): print(v['url'])" "$data/../../qc_diagnosis.json"
    echo "http://www.w3.org/2000/svg"
}
foreign_urls() {
    # Every URL outside the embedded reference data (its cell type names can
    # hold a URL) that is neither the documentation nor a reference link.
    grep -v '^\[' "$1" | grep -v '^var D=' | grep -oE "https?://[^\"<>' )]*" | sort -u |
        grep -v '^https://hicexplorer\.readthedocs\.io/' | grep -vxFf <(allowed_urls)
}
expect "every URL is the documentation, a reference link or an XML namespace" \
    test -z "$(foreign_urls $r)"
expect "the report contains no em dash" bash -c "! grep -q $'\xe2\x80\x94' $r"
expect "the inline script is wrapped in an HTML comment" bash -c \
    "test \"\$(grep -c '^<script><!--' $r)\" -ge 3"
# A wrong protocol is refused by the option parser.
expect "an unknown --qcProtocol is refused" bash -c \
    "! $qc -l '$log' -o bad --prettyReport --qcProtocol nonsense --plotData bad/plot.json >/dev/null 2>&1"
# A micro-c reference shows the nuclease notes.
"$qc" -l "$log" -o mcr --prettyReport --qcProtocol micro-c --qcGenome hg19 --plotData mcr/plot.json >/dev/null 2>&1
expect "protocol micro-c shows the nuclease notes diagnosis" grep -q 'data-d="nuclease_notes"' mcr/hicQC_report.html
expect "protocol micro-c and genome hg19 are named in the reference" \
    grep -q 'protocol micro-c, genome hg19' mcr/hicQC_report.html
# hicQC.html is not changed by --prettyReport.
"$qc" -l "$log" -o plain --plotData plain/plot.json >/dev/null 2>&1
expect "hicQC.html is the same with and without --prettyReport, up to the table ids" \
    cmp -s <(sed -E 's/T_[0-9a-f]{5}/T_xxxxx/g' plain/hicQC.html) \
           <(sed -E 's/T_[0-9a-f]{5}/T_xxxxx/g' nocell/hicQC.html)

# --- the three tools that build the QC log --------------------------------------
check_tool_report() {
    local name=$1 folder=$2 protocol=$3 genome=${4:-any}
    expect "$name writes hicQC_report.html" test -s "$folder/hicQC_report.html"
    expect "$name: the report has the verdict badges and the three cards" bash -c \
        "grep -Eq 'qc-badge qc-(pass|warn|fail)\">(GOOD|BORDERLINE|POOR)' $folder/hicQC_report.html && \
         grep -q 'id=\"module-diagnosis\"' $folder/hicQC_report.html"
    expect "$name: the reference is protocol $protocol, genome $genome" \
        grep -q "protocol $protocol, genome $genome" "$folder/hicQC_report.html"
}

"$bm" -s "$data/R1_1000.bam" "$data/R2_1000.bam" --outFileName bm.h5 -bs 100000 --QCfolder bmqc \
    --threads 2 --restrictionSequence AAGCTT --danglingSequence AGCT -rs "$data/hicFindRestSite/hindIII.bed" \
    --prettyReport --noPlot --qcCellType K562 >/dev/null 2>&1
check_tool_report hicBuildMatrix bmqc hic-unspecified
expect "hicBuildMatrix --noPlot writes no hicQC.html" test ! -e bmqc/hicQC.html

"$bm" -s "$data/R1_1000.bam" "$data/R2_1000.bam" --outFileName bm.h5 -bs 100000 --QCfolder bmqc2 \
    --threads 2 --restrictionSequence AAGCTT --danglingSequence AGCT -rs "$data/hicFindRestSite/hindIII.bed" \
    --prettyReport --qcProtocol arima --qcGenome mm10 >/dev/null 2>&1
check_tool_report "hicBuildMatrix (with figures)" bmqc2 arima mm10
expect "hicBuildMatrix with figures also writes hicQC.html" test -s bmqc2/hicQC.html
"$bm" -s "$data/R1_1000.bam" "$data/R2_1000.bam" --outFileName bm.h5 -bs 100000 --QCfolder bmqc3 \
    --threads 2 --restrictionSequence AAGCTT --danglingSequence AGCT -rs "$data/hicFindRestSite/hindIII.bed" \
    >/dev/null 2>&1
expect "hicQC.html of hicBuildMatrix is unchanged by --prettyReport" \
    cmp -s <(sed -E 's/T_[0-9a-f]{5}/T_xxxxx/g' bmqc2/hicQC.html) \
           <(sed -E 's/T_[0-9a-f]{5}/T_xxxxx/g' bmqc3/hicQC.html)
expect "without --prettyReport hicBuildMatrix writes no hicQC_report.html" test ! -e bmqc3/hicQC_report.html

"$mc" -s "$data/small_test_R1_unsorted.bam" "$data/small_test_R2_unsorted.bam" --outFileName mc.h5 \
    -bs 5000 --QCfolder mcqc --threads 2 --prettyReport >/dev/null 2>&1
check_tool_report hicBuildMatrixMicroC mcqc micro-c
expect "hicBuildMatrixMicroC: the nuclease notes apply by default" \
    grep -q 'data-d="nuclease_notes"' mcqc/hicQC_report.html

"$qq" -s "$data/small_test_R1_unsorted.bam" "$data/small_test_R2_unsorted.bam" --QCfolder qqqc \
    -seq GATC --danglingSequence GATC --restrictionCutFile "$data/DpnII.bed" --lines 1000 \
    --prettyReport >/dev/null 2>&1
check_tool_report hicQuickQC qqqc hic-unspecified

if [ "$failures" -ne 0 ]; then
    echo "$failures check(s) failed"
    exit 1
fi
echo "all checks passed"
