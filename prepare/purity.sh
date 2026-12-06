#!/usr/bin/env bash
# HG008 at reduced tumor purity: the reads of the tumor sample (HG008-T) mixed with those of a second normal sample of
# the same patient (HG008-N-D, duodenal tissue, BCM Revio 20240313) at a fixed total depth, tumor read fraction
# rho = 0.5, 0.25, 0.125. Figure 4, Supplementary Tables "purity-grid" (pairs hg008_rho50, hg008_rho25, hg008_rho12;
# rho = 1 is pair hg008).
#
# Depths: mean coverage of the primary alignments over chr1-22, X of the NIST BAMs, tumor C_T = 79.81x, N-D
# C_ND = 69.21x. The lowest point takes all of N-D, so the total depth is C_tot = C_ND / (1 - 0.125) = 79.10x, that of
# the full tumor. At each point the mixture takes the fraction rho C_tot / C_T of the tumor reads and
# (1 - rho) C_tot / C_ND of the N-D reads (4 decimals):
#   point   rho     tumor (samtools -s)   N-D (samtools -s)
#   rho50   0.5     42.4956               42.5714
#   rho25   0.25    42.2478               42.8572
#   rho12   0.125   42.1239               all reads
# samtools -s SEED.FRACTION keeps a read by a hash of its name with seed 42, so the selection does not depend on the
# alignment the reads are taken from, and the points are nested: the tumor reads of a point are a subset of those of
# every point with a higher rho, the N-D reads a subset of those of every point with a lower rho.
#
# The mixture is one sample: one FASTQ per chromosome with the reads whose primary alignment in the NIST BAM is on it,
# the tumor part first, then the N-D part. run_pair.sh corrects it as the tumor (--het-cov 3 / 2 / 2), aligns it,
# and haplotags it against the phasing of the HG008 normal (HG008-N-P), whose germline N-D shares.
#
# Inputs:  $INPUTS/hg008/HG008-T.jan2024.bam, $INPUTS/hg008/HG008-N-D.bcm2024.bam (download.sh hg008 hg008_nd)
# Output:  $RESULTS/reads/hg008_<point>/<chrom>.fq.gz
# Usage:   bash prepare/purity.sh [rho50] [rho25] [rho12]      (no argument: all three)
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
source $HERE/config.sh

CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"
TUMOR_BAM=$INPUTS/hg008/HG008-T.jan2024.bam
ND_BAM=$INPUTS/hg008/HG008-N-D.bcm2024.bam
declare -A T_SUB=([rho50]=42.4956 [rho25]=42.2478 [rho12]=42.1239)
declare -A ND_SUB=([rho50]=42.5714 [rho25]=42.8572 [rho12]=all)
JOBS=${JOBS:-4}   # chromosomes at a time

[[ -s $TUMOR_BAM.bai ]] || { echo "missing $TUMOR_BAM (download.sh hg008)" >&2; exit 1; }
[[ -s $ND_BAM.bai ]] || { echo "missing $ND_BAM (download.sh hg008_nd)" >&2; exit 1; }

# mix_chrom OUTDIR TUMOR_SUB ND_SUB CHROM
mix_chrom() {
  local o=$1 ts=$2 ns=$3 c=$4 fq=$1/$4.fq.gz nd_opt=""
  [[ -s $fq ]] && return 0
  [[ $ns == all ]] || nd_opt="-s $ns"
  { $SAMTOOLS view -u -F 0x900 -s $ts $TUMOR_BAM $c | $SAMTOOLS fastq - 2>/dev/null
    $SAMTOOLS view -u -F 0x900 $nd_opt $ND_BAM $c | $SAMTOOLS fastq - 2>/dev/null; } | gzip -1 > $fq.part
  mv $fq.part $fq
}
export -f mix_chrom; export SAMTOOLS TUMOR_BAM ND_BAM

for p in ${@:-rho50 rho25 rho12}; do
  [[ -n ${T_SUB[$p]:-} ]] || { echo "unknown point $p (rho50 rho25 rho12)" >&2; exit 1; }
  o=$RESULTS/reads/hg008_$p
  mkdir -p $o
  printf "%s\n" $CHROMS | xargs -P $JOBS -I{} bash -o pipefail -c "set -eu; mix_chrom $o ${T_SUB[$p]} ${ND_SUB[$p]} {}"
  for c in $CHROMS; do [[ -s $o/$c.fq.gz ]] || { echo "$p: $c not written" >&2; exit 1; }; done
  echo "$p: $o"
done
