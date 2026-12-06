#!/usr/bin/env bash
# HG002, autosomes: per-read detection rate q of LOWPOWER and over-dispersion alpha of the depth (Supplementary Section
# on the germline filters), on a dataset that is not one of the evaluation datasets. chrX and chrY are left out: HG002
# is male, and the two-homolog model does not apply to them.
#   01_data_align.sh        truth (GIAB v5.0q, T2T-HG002-Q100 v1.1) and the reads of PacBio Revio HG002-rep1, minimap2
#   02_haplotag.sh          reads tagged by homolog with the truth phasing
#   03_visibility.py        per SV, spanning reads of each homolog and those that show it, against the truth record
#   06_visibility_reads.py  the same against the representation of the SV in the reads
#   07_summary.py           q and its checks, per subset of SVs
#   05_alpha.sh             alpha of the depth
# Needs: the reference of the pair hg008 (run_pair.sh hg008), $INPUTS/hg002/truth (download.sh).
# Output: $RESULTS/hg002_q/autosomes/ (visibility.<chrom>.tsv, visibility_reads.<chrom>.tsv, q_summary.tsv),
#   $RESULTS/hg002_q/depth_dispersion/summary.autosomes.tsv.
# Usage: bash run_autosomes.sh
set -euo pipefail
source "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../../../config.sh"
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${OUT:-$RESULTS/hg002_q}
CHROMS=$(echo chr{1..22})
export OUT CHROMS TAG=autosomes JOBS=${JOBS:-11}
bash $HERE/01_data_align.sh
bash $HERE/02_haplotag.sh
printf "%s\n" $CHROMS | xargs -P 11 -I{} bash -c "$PYTHON $HERE/03_visibility.py $OUT {} autosomes 2> $OUT/logs/visibility.autosomes.{}.log"
printf "%s\n" $CHROMS | xargs -P 11 -I{} bash -c "$PYTHON $HERE/06_visibility_reads.py $OUT {} autosomes > $OUT/logs/visibility_reads.autosomes.{}.log 2>&1"
$PYTHON $HERE/07_summary.py $OUT/autosomes $CHROMS
bash $HERE/05_alpha.sh
