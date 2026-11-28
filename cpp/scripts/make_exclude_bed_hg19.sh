#!/usr/bin/env bash
# Builds a merged exclusion BED for hicPlotStructuralVariants --excludeRegions (not part of the package):
# segmental duplications (genomicSuperDups) and satellites (rmsk class Satellite) of hg19; simple repeats
# (simpleRepeat, UCSC tandem repeats finder) only with WITH_SIMPLE=1, since VNTR changes and ITD-like
# duplications lie there.
# Usage: [WITH_SIMPLE=1] make_exclude_bed_hg19.sh REPEATS_DIR OUT.bed
set -eu
dir=$1; out=$2
{
  zcat "$dir/segdups.bed.gz" | cut -f1-3
  zcat "$dir/rmsk.bed.gz" | awk -F'\t' '$5=="Satellite"{print $1"\t"$2"\t"$3}'
  if [ "${WITH_SIMPLE:-0}" = 1 ]; then zcat "$dir/simpleRepeat.bed.gz" | cut -f1-3; fi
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
