#!/usr/bin/env bash
# CASTLE pairs: default call set of every caller against its leave-one-out consensus truth (Supplementary Section
# "CASTLE cell-line pairs", Table "Default run of each caller ... against its leave-one-out truth").
#
# Per pair (after `bash run_pair.sh castle_<pair>`):
#   votes   12 call sets, PASS records on the chromosomes of the pair, each through the evaluation preprocessing of
#           pipeline/evaluate.sh (ev_prep: prep_vcf.py, then the GIAB HG008 step: SVs of at least 50 bp, inversions as
#           breakend pairs): the default runs of the five callers on the HiFi reads (HIFI-*), and the call sets released
#           with CASTLE on the Oxford Nanopore reads (Severus, SAVANA, nanomonsv, Sniffles2) and on the Illumina reads
#           (Manta, SvABA, GRIPSS)
#   truth   for caller X, loo-X = Minda ensemble of the 11 votes other than HIFI-X, an SV supported by at least two
#           technologies and at least four call sets, tolerance 500 bp, minimum length 50 bp
#   scope   SVs in the regions where the normal has lost heterozygosity are removed from the truth and from the calls,
#           except inter-chromosomal breakends (apply_scope.py): CASTLE_SCOPE=loh, regions from the phased small variants
#           of the normal (loh_scope.py); CASTLE_SCOPE=seqc2 (HCC1395), the regions removed from the SEQC2 truth set:
#           chr6p (up to the end of the centromere), chr16q (from the start of the centromere) and chrX
#   score   HIFI-X, in scope, against loo-X: Minda truthset, tolerance 500 bp, minimum length 50 bp
# Then table.py over the pairs evaluated: per pair and caller, the mean and the pooled rows.
#
# Inputs: $RESULTS/castle_<pair>/ (calls/<caller>/default, haplotag/normal.phased.vcf.gz, ref/ref.fa.fai), the CASTLE
#   call sets in $INPUTS/castle/calls/<CASTLE_SAMPLE>/ (download.sh castle)
# Output: $RESULTS/castle_eval/<pair>/{scope.bed,votes/,cons/loo-<X>/,score/<X>/,summary.tsv},
#   $RESULTS/castle_eval/table.tsv and table.wide.tsv
# Usage: bash analyses/castle/eval.sh [PAIR...]      (default: hcc1395 hcc1937 hcc1954 h2009 h1437)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source $HERE/../../config.sh
source $PIPELINE/steps.sh       # CALL_VCF, log
source $PIPELINE/evaluate.sh    # ev_prep, ev_minda
PAIRS_EVAL=${*:-hcc1395 hcc1937 hcc1954 h2009 h1437}
EVAL=none                       # ev_prep: GIAB step decomposeINV_and_filterlt50bp.py (EVAL is not colo829)
K=4
HIFI="VESPA SEVERUS SAVANA NANOMONSV SNIFFLES"
declare -A CALLER=([VESPA]=vespa [SEVERUS]=severus [SAVANA]=savana [NANOMONSV]=nanomonsv [SNIFFLES]=sniffles2)
# CASTLE call sets (Zenodo 14541057, variant_calls_and_benchmarks/<sample>/<sample>/), one file per pattern
declare -A CF=(
  [ONT-SEVERUS]=severus_ont_vaf.vcf
  [ONT-SAVANA]='savana_*.haplotagged.classified.somatic_ONT_vaf.vcf'
  [ONT-NANOMONSV]=tumor.nanomonsv.result_ONT_vaf.vcf
  [ONT-SNIFFLES]=sniffles2_ONT_vaf.vcf
  [ILL-MANTA]=manta_somaticSV_vaf.vcf
  [ILL-SVABA]=svaba_merged.vcf
  [ILL-GRIPSS]='*.gripss.filtered_vaf.vcf'
)
ONT="ONT-SEVERUS ONT-SAVANA ONT-NANOMONSV ONT-SNIFFLES"
ILL="ILL-MANTA ILL-SVABA ILL-GRIPSS"

nrec() { grep -vc '^#' "$1" || true; }
pass_in() { zcat -f "$1" | awk -F'\t' '!/^#/ && ($7 == "PASS" || $7 == ".")' | wc -l; }

# ensemble NAME DIR GROUP...: Minda ensemble of the votes, >= 2 groups (technologies) and >= K call sets
ensemble() {
  local name=$1 d=$2/$1 tsv=$2/$1.tsv i=0 slices=() g n m; shift 2
  [[ -s $d/ensemble.vcf ]] && return 0
  rm -rf $d; mkdir -p $d; : > $tsv
  for g in "$@"; do
    m=0; for n in $g; do echo -e "$E/votes/$n.vcf\t$n" >> $tsv; m=$((m + 1)); done
    slices+=("caller_names[$i:$((i + m))]"); i=$((i + m))
  done
  local cond="[[[$(IFS=,; echo "${slices[*]}")], '>=', 2], '&', [caller_names, '>=', $K]]"
  $MINDA_PYTHON $MINDA ensemble --tsv $tsv --out_dir $d --conditions "$cond" --tolerance 500 --min_size 50 \
    --sample_name $CASTLE_SAMPLE > $d/minda.log 2>&1
  mv $d/${CASTLE_SAMPLE}_minda_ensemble.vcf $d/ensemble.vcf
}

eval_pair() { # pair
  local p=$1 x n f pids=() j
  local PAIR=castle_$p
  source $PAIRS/castle_$p.sh
  local OUT=$RESULTS/castle_$p E=$RESULTS/castle_eval/$p CASTLE_DIR=$INPUTS/castle/calls/$CASTLE_SAMPLE
  local fai=$RESULTS/castle_$p/ref/ref.fa.fai
  [[ -s $E/summary.tsv ]] && return 0
  [[ -s $fai ]] || die "run run_pair.sh castle_$p first"
  mkdir -p $E/votes $E/score
  awk -v OFS='\t' '{print $1, 0, $2}' $fai > $E/chromosomes.bed

  # scope
  if [[ $CASTLE_SCOPE == seqc2 ]]; then
    awk -v OFS='\t' '$1 == "chr6" {print $1, 0, 59829934} $1 == "chr16" {print $1, 36311159, $2} $1 == "chrX" {print $1, 0, $2}' \
      $fai > $E/scope.bed
  else
    $PYTHON -I $HERE/loh_scope.py $OUT/haplotag/normal.phased.vcf.gz $fai $REFS/grch38_centromers.bed \
      --windows $E/loh_windows.tsv > $E/scope.bed.part
    mv $E/scope.bed.part $E/scope.bed
  fi
  scope() { $PYTHON -I $HERE/apply_scope.py $E/scope.bed "$1" "$2" 2>> $E/scope.log; }

  # votes
  local -A SRC=()
  for x in $HIFI; do
    n=${CALLER[$x]}; SRC[HIFI-$x]=$OUT/calls/$n/default/${CALL_VCF[$n]}
  done
  for n in $ONT $ILL; do
    f=$(find $CASTLE_DIR -maxdepth 1 -type f -name "${CF[$n]}")
    [[ $(grep -c . <<< "$f") == 1 ]] || die "CASTLE call set ${CF[$n]}: expected one file in $CASTLE_DIR"
    SRC[$n]=$f
  done
  echo -e "vote\tsource\tpass_in\tkept" > $E/votes.tsv
  for n in "${!SRC[@]}"; do
    [[ -s ${SRC[$n]} ]] || die "missing ${SRC[$n]}"
    ev_prep $n ${SRC[$n]} $E/votes $E/chromosomes.bed
    echo -e "$n\t${SRC[$n]}\t$(pass_in ${SRC[$n]})\t$(nrec $E/votes/$n.vcf)" >> $E/votes.tsv
  done
  awk -F'\t' 'NR > 1 && $4 < 0.5 * $3 {print "vote " $1 " keeps " $4 " of " $3 " PASS records"; bad = 1} END {exit bad}' \
    $E/votes.tsv || die "a vote lost more than half of its records, see $E/votes.tsv"

  # leave-one-out truths, in scope
  local hifi_but
  for x in $HIFI; do
    hifi_but=$(for n in $HIFI; do [[ $n == $x ]] || printf "HIFI-%s " $n; done)
    ensemble loo-$x $E/cons "$hifi_but" "$ONT" "$ILL" & pids+=($!)
  done
  for j in "${pids[@]}"; do wait $j || die "Minda ensemble failed, see $E/cons/*/minda.log"; done
  pids=()
  for x in $HIFI; do scope $E/cons/loo-$x/ensemble.vcf $E/cons/loo-$x/scoped.vcf; done

  # scoring of the default runs, in scope
  for x in $HIFI; do
    mkdir -p $E/score/$x
    scope $E/votes/HIFI-$x.vcf $E/score/$x/$x.vcf
    echo -e "$E/score/$x/$x.vcf\t${x}_default" > $E/score/$x/callers.tsv
    [[ -s $E/score/$x/out/results/overall.tsv ]] || ev_minda $E/score/$x/out 1 --base $E/cons/loo-$x/scoped.vcf \
      --tsv $E/score/$x/callers.tsv --tolerance 500 --min_size 50 --sample_name $CASTLE_SAMPLE > $E/score/$x/minda.log 2>&1 &
    pids+=($!)
  done
  for j in "${pids[@]}"; do wait $j || die "Minda truthset failed, see $E/score/*/minda.log"; done
  { echo -e "pair\tcaller\tTP\tFP\tFN\ttruth"
    for x in $HIFI; do
      awk -F'\t' -v p=$p -v x=$x -v t=$(nrec $E/cons/loo-$x/scoped.vcf) 'NR > 1 && $1 != "base" {print p "\t" x "\t" $2 "\t" $4 "\t" $3 "\t" t}' \
        $E/score/$x/out/results/overall.tsv
    done; } > $E/summary.tsv.part
  mv $E/summary.tsv.part $E/summary.tsv
  log "CASTLE evaluation done"
}

for p in $PAIRS_EVAL; do ( eval_pair $p ); done
$PYTHON -I $HERE/table.py $RESULTS/castle_eval/table $(for p in $PAIRS_EVAL; do echo $RESULTS/castle_eval/$p/summary.tsv; done)
column -t $RESULTS/castle_eval/table.wide.tsv 2>/dev/null || cat $RESULTS/castle_eval/table.wide.tsv
