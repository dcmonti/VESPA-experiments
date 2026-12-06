#!/usr/bin/env bash
# The whole chain on one tumor/normal pair: reads -> error correction -> alignment -> haplotagging -> VESPA index and
# SFS -> calls of every caller over the grid -> evaluation. The pair is described by pairs/<PAIR>.sh (see
# pairs/README.md for its fields). Every step skips what it finds, so the same command resumes after a failure.
#
# Each side (TUMOR, NORMAL) comes from bam:PATH (reads extracted from an aligned BAM), reads:DIR (FASTQ per chromosome,
# written by a prepare/ script), pair:X (the corrected reads, alignments, and on the normal side the phasing and the
# VESPA index of pair X, not recomputed; a tumor from X with a normal from elsewhere is tagged again against this
# pair's phasing) or realign:X (the reads of X aligned again with $MM2_OPTS, tags of X).
#
# Output: $RESULTS/<PAIR>/ (ref, ec, align, haplotag, index, search, calls/<caller>/<run>, eval/<regions>/summary.tsv
# and best.tsv), GNU time reports in time/, logs in logs/.
#
# Usage: bash run_pair.sh PAIR [STEP]      STEP: all (default), calls (stop after the calls), eval (evaluation only)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source $HERE/config.sh
PAIR=${1:?usage: run_pair.sh PAIR [all|calls|eval]}; STOP=${2:-all}
[[ -s $PAIRS/$PAIR.sh ]] || { echo "no pair file $PAIRS/$PAIR.sh" >&2; exit 1; }
# defaults of the pair fields
MM2_OPTS=""; PHASED_VCF=""; PUBLISHED=""; EVAL=none; REGIONS=""
CALLERS="vespa severus savana nanomonsv sniffles2"
CALL_THREADS=16
source $PAIRS/$PAIR.sh
source $PIPELINE/steps.sh
source $PIPELINE/evaluate.sh
OUT=$RESULTS/$PAIR
mkdir -p $OUT/time $OUT/logs
log "start ($STOP)"

step_reference

# link SAMPLE's files from pair X: corrected reads and both tagged alignments, with the read list. On the normal side,
# also the unitigs, the phasing and the index.
link_side() { # sample other_dir
  local s=$1 x=$2 f
  mkdir -p $OUT/ec $OUT/align $OUT/haplotag $OUT/index
  for f in ec/$s.ec.fa.gz align/$s.raw.hp.bam align/$s.raw.hp.bam.bai align/$s.ec.hp.bam align/$s.ec.hp.bam.bai \
           haplotag/$s.haplotags.tsv; do
    [[ -e $x/$f ]] || die "missing $x/$f: run that pair first"
    ln -sfn $x/$f $OUT/$f
  done
  if [[ $s == normal ]]; then
    for f in ec/normal.r_utg.fa.gz haplotag/normal.phased.vcf.gz haplotag/normal.phased.vcf.gz.tbi index/full.fmd index/full.fmd.hpc; do
      ln -sfn $x/$f $OUT/$f
    done
  fi
}

# realign_side SAMPLE X: the reads of pair X taken back from its alignments (primary and unmapped records, so both
# alignments hold the same reads), aligned again with $MM2_OPTS and tagged with the read list of X (same reads, same
# phasing: no new haplotagging).
realign_side() { # sample other_dir
  local s=$1 x=$2 r fmt
  mkdir -p $OUT/align $OUT/haplotag $OUT/reads
  cp $x/haplotag/$s.haplotags.tsv $OUT/haplotag/$s.haplotags.tsv
  for r in raw ec; do
    [[ -s $OUT/align/$s.$r.hp.bam.bai ]] && continue
    fmt=fastq; [[ $r == ec ]] && fmt=fasta
    if [[ ! -s $OUT/reads/$s.$r.gz ]]; then
      $SAMTOOLS $fmt -F 0x900 $x/align/$s.$r.hp.bam 2>/dev/null | gzip -1 > $OUT/reads/$s.$r.gz.part
      mv $OUT/reads/$s.$r.gz.part $OUT/reads/$s.$r.gz
    fi
    step_align $s $r $OUT/reads/$s.$r.gz
  done
  step_haplotag $s
}

# tumor_tagged_here: the tumor of another pair has already been tagged against this pair's phasing (resume)
tumor_tagged_here() { [[ -s $OUT/align/tumor.ec.hp.bam.bai && ! -L $OUT/align/tumor.ec.hp.bam ]]; }

[[ $STOP == eval ]] || {
  # normal side
  case $(source_kind $NORMAL) in
    pair) link_side normal $(other $NORMAL) ;;
    realign)
      x=$(other $NORMAL)
      for f in haplotag/normal.phased.vcf.gz haplotag/normal.phased.vcf.gz.tbi index/full.fmd index/full.fmd.hpc; do
        mkdir -p $(dirname $OUT/$f); ln -sfn $x/$f $OUT/$f
      done
      realign_side normal $x ;;
    *)
      step_reads normal $NORMAL
      step_ec normal $NORMAL_HET_COV
      step_align normal raw $(for c in $CHROMS; do echo $OUT/reads/normal.$c.fq.gz; done)
      step_align normal ec $OUT/ec/normal.ec.fa.gz
      step_phase
      step_haplotag normal
      step_index ;;
  esac
  PHASED=$OUT/haplotag/normal.phased.vcf.gz; INDEX=$OUT/index/full.fmd
  # tumor side
  case $(source_kind $TUMOR) in
    pair)
      if [[ $(source_kind $NORMAL) == pair && $(source_arg $NORMAL) == $(source_arg $TUMOR) ]]; then
        link_side tumor $(other $TUMOR)
        mkdir -p $OUT/search; ln -sfn $(other $TUMOR)/search/tumor.dedup.cap500.sfs $OUT/search/tumor.dedup.cap500.sfs
      elif ! tumor_tagged_here; then
        # tumor of another pair, phasing of this one: a new read list, tags written into this pair's directory
        link_side tumor $(other $TUMOR)
        rm -f $OUT/haplotag/tumor.haplotags.tsv
        for r in raw ec; do
          mv $OUT/align/tumor.$r.hp.bam $OUT/align/tumor.$r.bam; mv $OUT/align/tumor.$r.hp.bam.bai $OUT/align/tumor.$r.bam.bai
        done
        step_haplotag tumor
      fi ;;
    realign)
      x=$(other $TUMOR); mkdir -p $OUT/search
      ln -sfn $x/search/tumor.dedup.cap500.sfs $OUT/search/tumor.dedup.cap500.sfs   # the SFS do not depend on the alignment
      realign_side tumor $x ;;
    *)
      step_reads tumor $TUMOR
      step_ec tumor $TUMOR_HET_COV
      step_align tumor raw $(for c in $CHROMS; do echo $OUT/reads/tumor.$c.fq.gz; done)
      step_align tumor ec $OUT/ec/tumor.ec.fa.gz
      step_haplotag tumor ;;
  esac
  rm -rf $OUT/reads
  step_sfs
  step_calls
  log "calls done"
}
[[ $STOP == calls ]] && exit 0
PHASED=$OUT/haplotag/normal.phased.vcf.gz
[[ $EVAL == none ]] || step_evaluate
log "done"
