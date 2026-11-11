#!/usr/bin/env bash
# Builds a merged exclusion BED for hicPlotSV --excludeRegions (not part of the package):
# segmental duplications (genomicSuperDups), satellites (rmsk class Satellite) and simple repeats
# (simpleRepeat, UCSC tandem repeats finder) of hg19.
# Usage: make_exclude_bed_hg19.sh REPEATS_DIR OUT.bed
set -eu
dir=$1; out=$2
{
  zcat "$dir/segdups.bed.gz" | cut -f1-3
  zcat "$dir/rmsk.bed.gz" | awk -F'\t' '$5=="Satellite"{print $1"\t"$2"\t"$3}'
  zcat "$dir/simpleRepeat.bed.gz" | cut -f1-3
} | LC_ALL=C sort -k1,1 -k2,2n | python3 -c '
import sys
cur=None
for line in sys.stdin:
    c,s,e=line.split()[:3]; s=int(s); e=int(e)
    if cur and cur[0]==c and s<=cur[2]:
        cur[2]=max(cur[2],e)
    else:
        if cur: print("%s\t%d\t%d"%tuple(cur))
        cur=[c,s,e]
if cur: print("%s\t%d\t%d"%tuple(cur))
' > "$out"
wc -l "$out"
