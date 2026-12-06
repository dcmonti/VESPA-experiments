#!/usr/bin/env bash
# Over-dispersion alpha of the read depth of the two normals, for the negative binomial of the error-correction
# threshold (Supplementary Section "Somatic variant preserving error correction"). Depth of the raw normal alignments of
# the pairs hg008 and colo829_s200 (run_pair.sh) at 100 000 random autosomal positions outside N bases, centromeres and
# telomeres, the same for both samples (fixed seed); method in dispersion.py.
#
# Output, in $RESULTS/depth_dispersion/<dataset>/:
#   positions.tsv.gz      sampled positions (0-based)
#   normal.depth.tsv.gz   depth of the raw normal at each position
#   summary.tsv           mean, variance, alpha (moments and ML) with bootstrap 95% intervals,
#                         on all positions and outside tandem repeats
#
# Usage: bash run.sh
set -euo pipefail
source "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../../../config.sh"
HERE=$(cd "$(dirname "$0")" && pwd)
REF=$REFS/GRCh38_GIABv3.fasta.gz
EXCL=$REFS/grch38_centromers.bed
TRF=$REFS/human_GRCh38_no_alt_analysis_set.trf.bed

declare -A PAIR=([hg008]=hg008 [colo829]=colo829_s200)
for ds in hg008 colo829; do
  [[ -s $RESULTS/${PAIR[$ds]}/align/normal.raw.hp.bam.bai ]] || { echo "missing normal alignment of ${PAIR[$ds]}: bash run_pair.sh ${PAIR[$ds]} calls" >&2; exit 1; }
done

for ds in hg008 colo829; do
  OUT=$RESULTS/depth_dispersion/$ds
  mkdir -p $OUT
  [[ -s $OUT/positions.tsv.gz ]] || \
    $PYTHON $HERE/dispersion.py positions --ref $REF --exclude $EXCL --n 100000 --out $OUT/positions.tsv.gz
  [[ -s $OUT/normal.depth.tsv.gz ]] || \
    gtime -v -o $OUT/time.depth.txt \
    $PYTHON $HERE/dispersion.py depth --bam $RESULTS/${PAIR[$ds]}/align/normal.raw.hp.bam \
      --positions $OUT/positions.tsv.gz --threads $THREADS --out $OUT/normal.depth.tsv.gz
  $PYTHON $HERE/dispersion.py fit --depth $OUT/normal.depth.tsv.gz --trf $TRF --sample $ds.normal \
    --boot 200 --out $OUT/summary.tsv
  cat $OUT/summary.tsv
done
