#!/usr/bin/env bash
# Reads of a CASTLE pair, from the unaligned PacBio Revio runs in the SRA, in the layout run_pair.sh reads (reads:DIR).
#   1. fastq-dump of the SRA Normalized file | minimap2 -ax map-hifi -s50 on the WHOLE GRCh38-GIABv3 (decoys, chrEBV,
#      chrM, chrY included, so that EBV reads of the lymphoblastoid normal and mitochondrial reads do not land on
#      chr1-22X) | sort; the primary and unmapped records must equal the spots of the run
#   2. reads whose primary alignment is on a chromosome of CHROMS (-F 0x900: each read once), one FASTQ per chromosome
#   3. error-correction threshold of the tumor (Supplementary Section "Somatic variant preserving error correction"):
#      the smallest k with NB_cdf(k; mean C * VAF, alpha) >= phi, phi 0.05, VAF 0.20, C = tumor coverage (primary read
#      bases on CHROMS over their length), alpha = over-dispersion of the normal read depth outside tandem repeats (ML,
#      analyses/ec_model/depth_dispersion/dispersion.py, 100 000 random autosomal positions); the normal threshold is 4. The pair file
#      gives the values of the paper as TUMOR_HET_COV / NORMAL_HET_COV; a different value here is reported.
# HCC1395 has no prepare step: its pair file reads PacBio's aligned BAMs (bam:).
#
# Inputs: $INPUTS/castle/<pair>/{tumor,normal}.sra (+ .run.xml, for the spot count), download.sh castle
# Output: the reads:DIR of the pair file ($RESULTS/castle_reads/<pair>/{tumor,normal}/<chrom>.fq.gz), and in
#   $RESULTS/castle_reads/<pair>/: full/{tumor,normal}.bam, read_counts.tsv, coverage.tsv, depth_dispersion/,
#   ec_thresholds.tsv
# Usage: bash prepare/castle.sh PAIR        PAIR: hcc1937, hcc1954, h2009, h1437
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
source $HERE/config.sh
PAIR=${1:?usage: prepare/castle.sh hcc1937|hcc1954|h2009|h1437}
source $PAIRS/castle_$PAIR.sh
[[ $TUMOR == reads:* && $NORMAL == reads:* ]] || { echo "castle_$PAIR: no prepare step (reads are not reads:DIR)" >&2; exit 1; }
SRA_TOOLS=${SRA_TOOLS:-docker://ncbi/sra-tools:3.2.1}
DISPERSION=$REPO/analyses/ec_model/depth_dispersion/dispersion.py
GIABV3=$REFS/GRCh38_GIABv3.fasta.gz
TRF=$REFS/human_GRCh38_no_alt_analysis_set.trf.bed
IN=$INPUTS/castle/$PAIR
P=$RESULTS/castle_reads/$PAIR
EC_PHI=0.05
EC_VAF=0.20
mkdir -p $P/full $P/logs $P/time $P/depth_dispersion
log() { echo "[$(date -u '+%F %T')] castle_$PAIR: $*"; }
timed() { local name=$1; shift; gtime -v -o $P/time/$name.txt "$@"; }
reads_dir() { if [[ $1 == tumor ]]; then echo ${TUMOR#reads:}; else echo ${NORMAL#reads:}; fi; }

# 1. alignment of all the reads
align_full() { # sample
  local s=$1 bam=$P/full/$1.bam
  [[ -s $bam.bai ]] && return 0
  [[ -s $IN/$s.sra ]] || { echo "missing $IN/$s.sra (download.sh castle)" >&2; return 1; }
  timed align_full.$s bash -o pipefail -c "$SINGULARITY exec --cleanenv -B $IN $SRA_TOOLS fastq-dump --stdout $IN/$s.sra \
      2> $P/logs/fastq_dump.$s.log \
    | $MINIMAP2 -ax map-hifi -s50 -t $THREADS $GIABV3 - 2> $P/logs/minimap2_full.$s.log \
    | $SAMTOOLS sort -@ $IO_THREADS -m 4G -T $P/full/$s.sort -o $bam.part -"
  mv $bam.part $bam
  $SAMTOOLS index -@ $IO_THREADS $bam
}
for s in tumor normal; do align_full $s; done
if [[ ! -s $P/read_counts.tsv ]]; then
  { echo -e "sample\tspots\tprimary_or_unmapped\tunmapped\tprimary_on_chroms"
    for s in tumor normal; do
      spots=NA
      [[ -s $IN/$s.run.xml ]] && spots=$(grep -o 'total_spots="[0-9]*"' $IN/$s.run.xml | head -1 | tr -dc 0-9)
      echo -e "$s\t$spots\t$($SAMTOOLS view -@ $IO_THREADS -c -F 0x900 $P/full/$s.bam)\t$($SAMTOOLS view -@ $IO_THREADS -c -f 0x4 $P/full/$s.bam)\t$($SAMTOOLS view -@ $IO_THREADS -c -F 0x904 $P/full/$s.bam $CHROMS)"
    done; } > $P/read_counts.tsv.part
  awk -F'\t' 'NR > 1 && $2 != "NA" && $2 != $3 {bad = 1} END {exit bad}' $P/read_counts.tsv.part \
    || { cat $P/read_counts.tsv.part; echo "alignment records differ from the spots of the run" >&2; exit 1; }
  mv $P/read_counts.tsv.part $P/read_counts.tsv
fi

# 2. reads with primary alignment on CHROMS, one FASTQ per chromosome
for s in tumor normal; do
  d=$(reads_dir $s); mkdir -p $d
  for c in $CHROMS; do
    fq=$d/$c.fq.gz
    [[ -s $fq ]] && continue
    timed extract.$s.$c bash -o pipefail -c "$SAMTOOLS view -u -F 0x900 $P/full/$s.bam $c | $SAMTOOLS fastq - 2>/dev/null | gzip -1 > $fq.part"
    mv $fq.part $fq
  done
done

# 3. coverage, alpha of the normal, thresholds
coverage() { # bam: primary read bases on CHROMS over their length
  local len bases
  len=$(awk -v c=" $CHROMS " 'index(c, " " $1 " ") {s += $2} END {print s}' $GIABV3.fai)
  bases=$($SAMTOOLS view -@ $IO_THREADS -F 0x904 $1 $CHROMS | awk -F'\t' '{s += length($10)} END {printf "%.0f", s}')
  awk -v b=$bases -v l=$len 'BEGIN {printf "%.2f", b / l}'
}
if [[ ! -s $P/ec_thresholds.tsv ]]; then
  [[ -s $DISPERSION ]] || { echo "missing $DISPERSION" >&2; exit 1; }
  D=$P/depth_dispersion
  [[ -s $P/coverage.tsv ]] || { echo -e "tumor\t$(coverage $P/full/tumor.bam)\nnormal\t$(coverage $P/full/normal.bam)" > $P/coverage.tsv.part \
                                && mv $P/coverage.tsv.part $P/coverage.tsv; }
  # the positions of every dataset: fixed seed (dispersion.py default) on the whole reference
  [[ -s $D/positions.tsv.gz ]] || $PYTHON $DISPERSION positions --ref $GIABV3 --exclude $REFS/grch38_centromers.bed \
    --n 100000 --out $D/positions.tsv.gz
  [[ -s $D/normal.depth.tsv.gz ]] || timed depth.normal $PYTHON $DISPERSION depth --bam $P/full/normal.bam \
    --positions $D/positions.tsv.gz --threads $THREADS --out $D/normal.depth.tsv.gz
  $PYTHON $DISPERSION fit --depth $D/normal.depth.tsv.gz --trf $TRF --sample $PAIR.normal --boot 200 --out $D/summary.tsv
  alpha=$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $2 == "outside_trf" {print $h["alpha_ml"]}' $D/summary.tsv)
  ct=$(awk '$1 == "tumor" {print $2}' $P/coverage.tsv)
  t=$($PYTHON -I -c "
from scipy.stats import nbinom
C, a, vaf, phi = $ct, $alpha, $EC_VAF, $EC_PHI
mu = C * vaf; r = 1 / a; p = r / (r + mu)
print(next(k for k in range(200) if nbinom.cdf(k, r, p) >= phi))")
  { echo -e "sample\thet_cov\tsource"
    echo -e "tumor\t$t\tNB model: phi $EC_PHI, VAF $EC_VAF, alpha $alpha (normal, outside TRF, ML), C $ct"
    echo -e "normal\t4\tfixed"; } > $P/ec_thresholds.tsv.part
  mv $P/ec_thresholds.tsv.part $P/ec_thresholds.tsv
fi
t=$(awk -F'\t' '$1 == "tumor" {print $2}' $P/ec_thresholds.tsv)
[[ $t == "$TUMOR_HET_COV" ]] || log "WARNING: tumor threshold $t here, $TUMOR_HET_COV in pairs/castle_$PAIR.sh (the paper's value)"
log "reads ready in $(reads_dir tumor) and $(reads_dir normal); tumor threshold $t"
