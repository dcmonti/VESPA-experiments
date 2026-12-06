#!/usr/bin/env bash
# Reads of the reduced-coverage pairs: a fraction of the reads of one sample, chosen by read name with samtools
# view -s SEED.FRACTION (seed 42), written as one FASTQ per chromosome with the reads whose primary alignment is on it
# (input of run_pair.sh as reads:DIR).
#   set                  reads of                                       -s       coverage   pair
#   hg008_n18            HG008-N-P, NIST BAM                            42.5     17.8x      hg008_n18 (normal)
#   hg008_n8             HG008-N-P, NIST BAM                            42.24    8.5x       hg008_n8 (normal)
#   hg008_t40            HG008-T, NIST BAM                              42.4956  39.6x      hg008_t40n18 (tumor)
#   hg008_t10            HG008-T, NIST BAM                              42.1239  9.9x       hg008_t10n8 (tumor)
#   colo829_h50_tumor    COLO829, -s50 alignment of pair colo829_s50    42.5                colo829_h50
#   colo829_h50_normal   COLO829-BL, idem                               42.5                colo829_h50
#   colo829_h25_tumor    COLO829, idem                                  42.25               colo829_h25
#   colo829_h25_normal   COLO829-BL, idem                               42.25               colo829_h25
# The hash depends only on the read name and the seed, so the same reads are kept from any alignment of a sample and
# the sets are nested (n8 within n18, t10 within t40, h25 within h50); hg008_t40 and hg008_t10 are the tumor reads of
# the purity mixtures at rho = 0.5 and 0.125 (prepare/purity.sh) without the second normal.
#
# Inputs:  $INPUTS/hg008/HG008-{T,N-P}.jan2024.bam (download.sh hg008); $RESULTS/colo829_s50/align/{tumor,normal}.raw.hp.bam
#          (run_pair.sh colo829_s50)
# Output:  $RESULTS/reads/<set>/<chrom>.fq.gz
# Usage:   bash prepare/subsample.sh [SET...]      (no argument: every set)
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
source $HERE/config.sh

HG008_CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"
COLO829_CHROMS="$HG008_CHROMS chrY"
S50=$RESULTS/colo829_s50/align
declare -A SRC=([hg008_n18]=$INPUTS/hg008/HG008-N-P.jan2024.bam [hg008_n8]=$INPUTS/hg008/HG008-N-P.jan2024.bam
  [hg008_t40]=$INPUTS/hg008/HG008-T.jan2024.bam [hg008_t10]=$INPUTS/hg008/HG008-T.jan2024.bam
  [colo829_h50_tumor]=$S50/tumor.raw.hp.bam [colo829_h50_normal]=$S50/normal.raw.hp.bam
  [colo829_h25_tumor]=$S50/tumor.raw.hp.bam [colo829_h25_normal]=$S50/normal.raw.hp.bam)
declare -A SUB=([hg008_n18]=42.5 [hg008_n8]=42.24 [hg008_t40]=42.4956 [hg008_t10]=42.1239
  [colo829_h50_tumor]=42.5 [colo829_h50_normal]=42.5 [colo829_h25_tumor]=42.25 [colo829_h25_normal]=42.25)
SETS="hg008_n18 hg008_n8 hg008_t40 hg008_t10 colo829_h50_tumor colo829_h50_normal colo829_h25_tumor colo829_h25_normal"
JOBS=${JOBS:-4}   # chromosomes at a time

# sub_chrom SOURCE SUB OUTDIR CHROM
sub_chrom() {
  local fq=$3/$4.fq.gz
  [[ -s $fq ]] && return 0
  $SAMTOOLS view -u -F 0x900 -s $2 $1 $4 | $SAMTOOLS fastq - 2>/dev/null | gzip -1 > $fq.part
  mv $fq.part $fq
}
export -f sub_chrom; export SAMTOOLS

for s in ${@:-$SETS}; do
  [[ -n ${SUB[$s]:-} ]] || { echo "unknown set $s ($SETS)" >&2; exit 1; }
  [[ -s ${SRC[$s]}.bai ]] || { echo "$s: missing ${SRC[$s]}" >&2; exit 1; }
  chroms=$HG008_CHROMS; [[ $s == colo829_* ]] && chroms=$COLO829_CHROMS
  o=$RESULTS/reads/$s
  mkdir -p $o
  printf "%s\n" $chroms | xargs -P $JOBS -I{} bash -o pipefail -c "set -eu; sub_chrom ${SRC[$s]} ${SUB[$s]} $o {}"
  for c in $chroms; do [[ -s $o/$c.fq.gz ]] || { echo "$s: $c not written" >&2; exit 1; }; done
  echo "$s: $o"
done
