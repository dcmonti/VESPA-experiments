# Evaluation of the call sets of one pair, sourced by run_pair.sh (step_evaluate) and by the analyses.
#   caller VCF -> PASS records (prep_vcf.py --pass-only) -> GIAB preprocessing (decomposeINV_and_filterlt50bp.py: SVs of
#   at least 50 bp, inversions as breakend pairs; on COLO829 the size filter only, giab_filter_only.py, since its truth
#   writes each inversion as one junction) -> Minda truthset (tolerance 500, min size 50) and truvari 5.4 (event counts:
#   truvari_events.py).
# HG008 (EVAL=hg008): the benchmark regions go to the tools (Minda --bed, truvari --includebed), clonal and
#   clonal_and_subclonal; a call matching a truth event outside the regions is neither TP nor FP (rule_b.py for Minda, a
#   second truvari run of the FP against the excluded truth records).
# COLO829 (EVAL=colo829): the whole of chr1-22, X, Y; calls on other contigs removed; no regions.
# Output: $OUT/eval/<regions>/{vcf/,out/ (Minda),truvari/,summary.tsv,best.tsv}; <regions> = clonal,
#   clonal_and_subclonal (HG008) or all (COLO829). summary.tsv: method, callset, TP, FP, FN, precision, recall, F1;
#   best.tsv: per method and caller, the run with the highest F1 over the grid, and the default run.

# eval_callsets: NAME PATH of every call set of the pair (CALLER_run), then the published ones that are on disk.
eval_callsets() {
  local c r vcf
  for c in $CALLERS; do
    for r in $(if [[ $c == vespa ]]; then echo $VESPA_RUNS; else echo $CALLER_RUNS; fi); do
      vcf=$OUT/calls/$c/$(run_name $r)/${CALL_VCF[$c]}
      [[ -s $vcf ]] && echo "${c^^}_$(run_name $r) $vcf"
    done
  done
  local name path
  while read -r name path; do
    [[ -z $name ]] && continue
    if [[ -s $path ]]; then echo "$name $path"; else echo "$PAIR: published call set $name not found ($path), skipped" >&2; fi
  done <<< "${PUBLISHED:-}"
}

ev_prep() { # name vcf outdir [chromosome bed]
  local name=$1 vcf=$2 o=$3 chr=${4:-} n=$3/$1.norm.vcf
  [[ -s $o/$name.vcf ]] && return 0
  $PYTHON $PIPELINE/prep_vcf.py <(zcat -f $vcf) $n --pass-only ${chr:+--bed $chr} 2> $o/$name.prep.log
  local giab=$PIPELINE/decomposeINV_and_filterlt50bp.py
  [[ $EVAL == colo829 ]] && giab=$PIPELINE/giab_filter_only.py
  $PYTHON $giab -i $n -o $o/$name.giab.vcf > $o/$name.giab.log 2>&1
  $BCFTOOLS sort -o $o/$name.vcf $o/$name.giab.vcf 2>/dev/null
  rm $n $o/$name.giab.vcf
}

ev_truvari() { # truth calls outdir [bed]
  local truth=$1 calls=$2 o=$3 bed=${4:-}
  rm -rf $o $o.tmp; mkdir -p $o.tmp
  # truvari merges the two headers: the truth header first gets the INFO definitions of the calls
  { $BCFTOOLS view -h $truth | grep -v '^#CHROM'; $BCFTOOLS view -h $calls | grep '^##INFO'; $BCFTOOLS view -h $truth | grep '^#CHROM'; } > $o.tmp/header
  $BCFTOOLS view $truth | $BGZIP -c > $o.tmp/truth0.vcf.gz
  $BCFTOOLS reheader -h $o.tmp/header -o $o.tmp/truth.vcf.gz $o.tmp/truth0.vcf.gz
  $BCFTOOLS view $calls | $BGZIP -c > $o.tmp/calls.vcf.gz
  $TABIX -p vcf $o.tmp/truth.vcf.gz; $TABIX -p vcf $o.tmp/calls.vcf.gz
  $TRUVARI bench -b $o.tmp/truth.vcf.gz -c $o.tmp/calls.vcf.gz -f $REF -o $o ${bed:+--includebed $bed} \
    --sizemin 50 --sizefilt 50 --sizemax -1 --pctseq 0 --typeignore > $o.log 2>&1
  rm -rf $o.tmp
}
ev_ids() { for f in "$@"; do $BCFTOOLS query -f '%ID\n' $f; done | sort -u; }

ev_truvari_regions() { # dir bed truth name   (excluded-truth rule)
  local d=$1 bed=$2 truth=$3 name=$4 t=$1/truvari/$4
  ev_truvari $truth $d/vcf/$name.vcf $t $bed
  ev_ids $t/tp-base.vcf.gz $t/fn.vcf.gz > $t.region_ids
  $BCFTOOLS view -i "ID=@$t.region_ids" $truth > $t.region_truth.vcf
  $BCFTOOLS view -e "ID=@$t.region_ids" $truth > $t.excluded_truth.vcf
  if [[ $(grep -vc '^#' $t.excluded_truth.vcf) -gt 0 && $($BCFTOOLS view -H $t/fp.vcf.gz | wc -l) -gt 0 ]]; then
    $BCFTOOLS view $t/fp.vcf.gz > $t.fp_in.vcf
    ev_truvari $t.excluded_truth.vcf $t.fp_in.vcf $t.excl
    ev_ids $t.excl/tp-comp.vcf.gz > $t.drop_ids
    if [[ -s $t.drop_ids ]]; then
      mv $t/fp.vcf.gz $t/fp.orig.vcf.gz; rm -f $t/fp.vcf.gz.tbi
      $BCFTOOLS view -e "ID=@$t.drop_ids" $t/fp.orig.vcf.gz -Oz -o $t/fp.vcf.gz
    fi
  fi
  read -r _ tp fp fn < <($PYTHON $PIPELINE/truvari_events.py $t.region_truth.vcf $t)
  echo -e "$name\t$tp\t$fp\t$fn" > $t.counts
}
ev_truvari_whole() { # dir truth name
  local d=$1 truth=$2 name=$3 t=$1/truvari/$3
  ev_truvari $truth $d/vcf/$name.vcf $t
  read -r _ tp fp fn < <($PYTHON $PIPELINE/truvari_events.py $truth $t)
  echo -e "$name\t$tp\t$fp\t$fn" > $t.counts
}

ev_minda() { $PYTHON $PIPELINE/minda_split.py $MINDA_PYTHON $MINDA "$@"; }

ev_summary() { # dir minda-results-file
  { echo -e "method\tcallset\tTP\tFP\tFN\tprecision\trecall\tF1"
    awk -F'\t' 'NR > 1 && $1 != "base" {print "minda\t" $1 "\t" $2 "\t" $4 "\t" $3}' $2
    cat $1/truvari/*.counts | awk -F'\t' '{print "truvari\t" $1 "\t" $2 "\t" $3 "\t" $4}'
  } | awk -F'\t' -v OFS='\t' 'NR == 1 {print; next}
        { p = $3 + $4 ? $3 / ($3 + $4) : 0; r = $3 + $5 ? $3 / ($3 + $5) : 0
          printf "%s\t%s\t%d\t%d\t%d\t%.4f\t%.4f\t%.4f\n", $1, $2, $3, $4, $5, p, r, p + r ? 2 * p * r / (p + r) : 0 }' \
    > $1/summary.tsv
  # best: per method and caller, highest F1 over the grid (the default run excluded, reported on its own row)
  { head -1 $1/summary.tsv | awk -v OFS='\t' '{print $0, "run"}'
    awk -F'\t' -v OFS='\t' 'NR > 1 { n = split($2, a, "_"); caller = a[1]; run = a[n]; key = $1 "\t" caller }
      NR > 1 && run == "default" { print $0, "default"; next }
      NR > 1 && run ~ /^t[0-9]+$/ && (!(key in f) || $8 > f[key]) { f[key] = $8; best[key] = $0 }
      END { for (k in best) print best[k], "best" }' $1/summary.tsv | sort -k1,1 -k2,2
  } > $1/best.tsv
}

step_evaluate() {
  local list=$OUT/eval/callsets.tsv
  mkdir -p $OUT/eval/vcf
  eval_callsets | tr ' ' '\t' > $list
  local name vcf chr=""
  if [[ $EVAL == colo829 ]]; then
    chr=$OUT/eval/chromosomes.bed; awk -v OFS='\t' '{print $1, 0, $2}' $REF.fai > $chr
  fi
  while IFS=$'\t' read -r name vcf; do ev_prep $name $vcf $OUT/eval/vcf $chr; done < $list
  local callers=$OUT/eval/callers.tsv
  cut -f1 $list | awk -v d=$OUT/eval/vcf '{print d "/" $1 ".vcf\t" $1}' > $callers
  export -f ev_truvari ev_ids ev_truvari_regions ev_truvari_whole; export REF
  if [[ $EVAL == hg008 ]]; then
    # truth: every V0.5 record of at least 50 bp; the regions select from it
    local truth=$OUT/eval/truth_all.vcf
    [[ -s $truth ]] || $PYTHON $PIPELINE/prep_vcf.py $TRUTH $truth --min-len 50
    [[ -s $OUT/eval/out_alltruth/results/overall.tsv ]] || ev_minda $OUT/eval/out_alltruth $PARALLEL --base $truth \
      --tsv $callers --tolerance 500 --min_size 50 --sample_name HG008 > $OUT/eval/minda_alltruth.log 2>&1
    local reg bed d
    for reg in $REGIONS; do
      bed=$(dirname $TRUTH)/GRCh38_HG008-T-V0.5_somatic-stvar-$reg.draftbenchmark.bed d=$OUT/eval/$reg
      [[ -s $d/summary.tsv ]] && continue
      rm -rf $d; mkdir -p $d/truvari; ln -s ../vcf $d/vcf; ln -s ../out_alltruth $d/out_alltruth; cp $callers $d/callers.tsv
      ev_minda $d/out $PARALLEL --base $truth --tsv $d/callers.tsv --bed $bed --tolerance 500 --min_size 50 \
        --sample_name HG008 > $d/minda.log 2>&1
      $PYTHON $PIPELINE/rule_b.py $d
      cut -f2 $d/callers.tsv | xargs -P $PARALLEL -I{} bash -c "set -euo pipefail; ev_truvari_regions $d $bed $truth {}"
      ev_summary $d $d/out/results/overall_rule.tsv
      log "evaluation $reg done"
    done
  elif [[ $EVAL == colo829 ]]; then
    local d=$OUT/eval/all
    [[ -s $d/summary.tsv ]] && return 0
    rm -rf $d; mkdir -p $d/truvari; ln -s ../vcf $d/vcf; cp $callers $d/callers.tsv
    $PYTHON $PIPELINE/prep_vcf.py $TRUTH $d/gt.vcf --bed $chr --min-len 50
    ev_minda $d/out $PARALLEL --base $d/gt.vcf --tsv $d/callers.tsv --tolerance 500 --min_size 50 \
      --sample_name COLO829 > $d/minda.log 2>&1
    cut -f2 $d/callers.tsv | xargs -P $PARALLEL -I{} bash -c "set -euo pipefail; ev_truvari_whole $d $d/gt.vcf {}"
    ev_summary $d $d/out/results/overall.tsv
    log "evaluation done"
  fi
}
