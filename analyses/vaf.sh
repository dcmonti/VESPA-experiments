#!/usr/bin/env bash
# Variant allele frequency (VAF) of the ground-truth events and of the false positives, measured with svviz2 2.0a3 on
# the uncorrected reads of the tumor sample (Supplementary Section "Evaluation", paragraph "Variant allele frequency";
# Figure 3b; Figure "purity" c; Supplementary VAF heatmaps of HG008 and COLO829).
#
# Samples (pairs of run_pair.sh, tumor alignment align/tumor.raw.hp.bam, reference ref/ref.fa):
#   hg008         truth events of the clonal and subclonal benchmark; FP of every caller at s = 3, 5, 8, 10
#   colo829_s50   truth events (reads aligned with -s50); FP of every caller at s = 3, 5, 8, 10
#   hg008_rho50, hg008_rho25, hg008_rho12   the mixtures at reduced purity: the HG008 truth events, measured on the
#                 reads of each mixture; FP of every caller at s = 3
# Each svviz2 variant (one truth event, a BND pair, or one distinct FP call) runs as its own svviz2 process, with local
# realignment only and no rendering, PAR at once, TIMEOUT seconds each; a variant whose log ends with "exit <code>" is
# not run again (exit 124: timeout, the FP stays unmeasured).
#   truth_groups.py  truth events -> svviz2 VCFs (normalisation in its header)
#   fp_groups.py     FP of the evaluation of the pair -> svviz2 VCFs
#   tables.py        VAF per event and per FP, classes, the tables of the figures (list in its header)
#
# Needs: run_pair.sh on the five pairs (evaluation included). Output: $RESULTS/vaf/<sample>/{groups,reports,logs},
# $RESULTS/vaf/*.tsv.
# Usage: bash analyses/vaf.sh [SAMPLE...]      (default: all five; the tables use whatever samples are done)
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config.sh"
HERE=$REPO/analyses/vaf
O=$RESULTS/vaf
PAR=${PAR:-12}                  # svviz2 processes at once (max RSS of one process: about 12 GB)
TIMEOUT=${TIMEOUT:-3600}        # seconds per variant
CALLERS="VESPA SEVERUS SAVANA NANOMONSV SNIFFLES2"
SAMPLES=${*:-"hg008 colo829_s50 hg008_rho50 hg008_rho25 hg008_rho12"}
log() { echo "[$(date -u '+%F %T')] vaf: $*"; }

# svviz2 on every group of one sample
svviz2_sample() { # sample
  local s=$1 W=$O/$1 P=$RESULTS/$1
  mkdir -p $W/reports $W/logs $W/tmp
  one() { # group vcf
    local g=$1 vcf=$2 rc=0
    grep -qE "exit [0-9]+$" $W/logs/$g.log 2>/dev/null && return 0
    mkdir -p $W/tmp/$g; cd $W/tmp/$g
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PATH=$(dirname $SVVIZ2):$PATH \
      timeout $TIMEOUT $SVVIZ2 --ref $P/ref/ref.fa --variants $vcf --outdir $W/reports --only-realign-locally \
      --no-render --no-dotplots "$P/align/tumor.raw.hp.bam,sequencer=pacbio" > $W/logs/$g.log 2>&1 || rc=$?
    printf "\nexit %d\n" $rc >> $W/logs/$g.log   # newline: a killed svviz2 leaves a progress bar without one
    cd $W; rm -rf $W/tmp/$g
  }
  export -f one; export W P SVVIZ2 TIMEOUT
  for f in $W/groups/*.vcf; do echo "$(basename $f .vcf) $f"; done | xargs -P $PAR -L 1 bash -c 'one "$@"' _
  log "$s: $(ls $W/groups | wc -l) variants, $(ls $W/reports | grep -c 'report.tsv$') reports," \
      "$(grep -lE 'exit 124$' $W/logs/*.log 2>/dev/null | wc -l) timeouts"
}

for s in $SAMPLES; do
  P=$RESULTS/$s W=$O/$s
  case $s in
    hg008*)   runs="3 5 8 10"; [[ $s == hg008 ]] || runs=3
              sup=$RESULTS/hg008/eval/clonal_and_subclonal/out/HG008_support.tsv
              need=$P/eval/clonal_and_subclonal/summary.tsv ;;
    colo829*) runs="3 5 8 10"; need=$P/eval/all/summary.tsv ;;
    *) echo "unknown sample $s" >&2; exit 1 ;;
  esac
  for f in $need $P/align/tumor.raw.hp.bam.bai $P/ref/ref.fa.fai; do
    [[ -s $f ]] || { echo "missing $f: bash run_pair.sh $s" >&2; exit 1; }
  done
  mkdir -p $W/groups
  if [[ ! -e $W/truth.done ]]; then
    if [[ $s == hg008* ]]; then
      [[ -s $sup ]] || { echo "missing $sup: bash run_pair.sh hg008" >&2; exit 1; }
      truth=$(source $PAIRS/hg008.sh; echo $TRUTH)   # V0.5, all records
      $PYTHON $HERE/truth_groups.py hg008 $truth $sup $W/groups
    else
      $PYTHON $HERE/truth_groups.py colo829 $P/eval/all/gt.vcf $W/groups
    fi
    touch $W/truth.done
  fi
  [[ -s $W/fp_map.tsv ]] || $PYTHON $HERE/fp_groups.py $P $W $P/ref/ref.fa "$CALLERS" "$runs" | tee $W/fp_groups.log
  log "== $s"
  svviz2_sample $s
done
$PYTHON $HERE/tables.py $O | tee $O/tables.log
log "done"
