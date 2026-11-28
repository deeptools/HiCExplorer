#!/usr/bin/env bash
# hicPlotStructuralVariants on real data (not run in CI): MOLM-13 Arima, hg19.
# Usage: plot_sv_molm13.sh HICPLOTSTRUCTURALVARIANTS MATRIX.mcool GENOME_1MB.cool OUT_FOLDER
# The SV table is made from the read level junction calls (support >= 10,
# partners <= 3, layer read_only, matrix columns NA) by plot_sv_molm13_inputs.py,
# until hicMatrixStructuralVariants output exists; the small variant table holds the FLT3-ITD (chr13:28608260 DUP 21 bp, 56 molecules, AF 0.397).
set -eu
tool=$1; matrix=$2; genome=$3; out=$4
here=$(cd "$(dirname "$0")" && pwd)
calls=/mnt/processed/wolffjoa/flt3itd_hic/junctions/MOLM13_Arima_calls.tsv
mkdir -p "$out"
python3 "$here/plot_sv_molm13_inputs.py" "$calls" "$out/MOLM13_Arima_svs.tsv" "$out/MOLM13_Arima_small.tsv" 10 3
"$tool" --matrix "$matrix" --svs "$out/MOLM13_Arima_svs.tsv" --smallVariants "$out/MOLM13_Arima_small.tsv" \
    --genomeMatrix "$genome" --outFolder "$out" --sampleName MOLM13_Arima_sgCtrl
