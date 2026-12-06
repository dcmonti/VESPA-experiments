#!/usr/bin/env bash
# Error correction on simulated tumor/normal pairs (Supplementary Table "Error correction on simulated tumor/normal
# pairs" and Figure "Variant-by-variant test of the error-correction model"). Full chain; each step skips what
# already exists. Settings in config.sh; outputs in $D = $RESULTS/sim_ec (SIM_DIR for another folder, e.g. a test).
#   01_region.sh     reference region, hap1 and hap2 of the HG008-N verkko 2.2 assembly
#   02_somatic.py    somatic variants, tumor haplotypes hap1_T1 / hap1_T2, truth
#   03_simulate.sh   HiFi reads of each sample (PBSIM3 + ccs)
#   04_normal.sh     normal: EC, alignment, index
#   05_cell.sh       one cell = tumor sample x EC setting: EC, alignment, search, calls, provenance dump
#   06-08            evaluation of the cell (stages, per-read attribution, residual error)
#   09_variant_x.py  variant-by-variant test of the model
# Inputs: $REFS/GRCh38_GIABv3.fasta.gz, $INPUTS/hg008/verkko2.2/HG008N_verkko-assembly_20250218.haplotype{1,2}.fasta.gz;
#   the conda environment simhifi (envs/simhifi.yml).
# Output: $D/table/{small,bp,calls,noise,attr,attr_background,err}.tsv (one row per cell), variant_x_{summary,by_x}.tsv.
# Usage: THREADS=16 PAR=3 bash run_all.sh      (xargs runs every sample and cell, then stops with an error if any failed)
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"; source ./config.sh; mkdir -p $D/logs; L=$D/logs
[[ -x $SIMENV/bin/pbsim && -x $SIMENV/bin/ccs ]] || { echo "missing pbsim/ccs in $SIMENV: mamba env create -p $ENVS/simhifi -f envs/simhifi.yml" >&2; exit 1; }
for f in $GRCH38 $VERKKO_DIR/HG008N_verkko-assembly_20250218.haplotype{1,2}.fasta.gz; do
  [[ -s $f ]] || { echo "missing $f (download.sh)" >&2; exit 1; }
done
log "start: $D, region $REGION, depths $DEPTHS, purities $PURITIES, EC $EC_SETS, $PAR in parallel, $THREADS threads"
bash 01_region.sh > $L/01_region.log 2>&1
[[ -s $D/truth/truth_sv.vcf ]] || $PYTHON 02_somatic.py $D $CTG $SEED $N_SNV $N_IND $N_HP $N_DEL $N_INS $N_INV $N_DUP > $L/02_somatic.log 2>&1
samples | xargs -P $PAR -I{} bash -c "bash 03_simulate.sh {} > $L/03_simulate.{}.log 2>&1 || { echo 'simulation {} FAILED' >&2; exit 1; }"
bash 04_normal.sh > $L/04_normal.log 2>&1
# raw tumor reads aligned once per sample: reference for the alternative reads before EC
samples | grep -v normal | xargs -P $PAR -I{} bash -c "source ./config.sh; source ./lib_sfs.sh; mkdir -p \$D/raw; [[ -s \$D/raw/{}.bam.bai ]] || align_tag \$D/reads/{}.fq.gz \$D/raw/{}.bam > $L/raw_align.{}.log 2>&1"
for s in $(samples | grep -v normal); do for e in $EC_SETS; do echo "$s $e"; done; done \
  | xargs -P $PAR -L1 bash -c "bash 05_cell.sh \$0 \$1 > $L/05_cell.\$0.\$1.log 2>&1 && $PYTHON 06_eval.py $D \$0 \$1 '$WEIGHTS' > $L/06_eval.\$0.\$1.log 2>&1 && $PYTHON 07_attrib.py $D \$0 \$1 > $L/07_attrib.\$0.\$1.log 2>&1 && $PYTHON 08_err.py $D \$0 \$1 $THREADS > $L/08_err.\$0.\$1.log 2>&1 || { echo \"cell \$0 \$1 FAILED\" >&2; exit 1; }"
mkdir -p $D/table
for t in small bp calls noise attr attr_background err; do
  f=$(ls $D/cells/*/*/eval/$t.tsv | head -1); head -1 $f > $D/table/$t.tsv
  for g in $D/cells/*/*/eval/$t.tsv; do tail -n +2 $g; done >> $D/table/$t.tsv
done
$PYTHON 09_variant_x.py $D $THREADS > $L/09_variant_x.log 2>&1
log "done: $D/table/ (small, bp, calls, noise, attr, attr_background, err, variant_x_summary, variant_x_by_x)"
