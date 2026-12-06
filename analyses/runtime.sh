#!/usr/bin/env bash
# Running time and memory of the pipeline of each caller (Supplementary Table "Running time and memory", tab:time),
# HG008 and COLO829 (reads aligned with -s50).
#
# Every step up to the calls is timed by run_pair.sh itself (GNU time -v, $RESULTS/<pair>/time/<step>.txt): reads
# corrected one chromosome at a time (tumor --ec-only, normal --write-ec), alignments, DeepVariant, whatshap phase and
# haplotag, transfer of the HP/PS tags, VESPA index and specific strings, with $THREADS threads. The calls of
# run_pair.sh run in parallel and over the whole grid; here the default run of each caller is timed again, one caller
# at a time, with 32 threads, on the inputs of the pair (output in $RESULTS/runtime/<pair>/calls, reports in
# $RESULTS/runtime/<pair>/time). COLO829: the -s50 pair (colo829_s50) reuses the corrected reads, phasing, haplotags,
# index and specific strings of colo829_s200, so those steps are taken from colo829_s200 and the alignments, tag
# transfers and calls from colo829_s50.
# For times that can be compared, the pairs (run_pair.sh) and this script must run alone on the machine.
#
# Needs: run_pair.sh hg008, colo829_s200 and colo829_s50 (calls at least).
# Output: $RESULTS/runtime/time_summary.tsv (dataset, caller, step, wall_h, cpu_h, peak_gb; one row per step and a
#   total per caller) and $RESULTS/runtime/time_table.tex (the rows of tab:time).
# Usage: bash analyses/runtime.sh
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/config.sh"
[[ -x $GNU_TIME ]] || { echo "runtime.sh needs GNU time ($GNU_TIME; set GNU_TIME in config.sh)" >&2; exit 1; }
CALL_THREADS=${CALL_THREADS:-32}   # the paper timed every call at 32 threads
CALLERS="vespa severus savana nanomonsv sniffles2"
source $PIPELINE/steps.sh
D=$RESULTS/runtime

for PAIR in hg008 colo829_s50; do
  P=$RESULTS/$PAIR OUT=$D/$PAIR
  REF=$P/ref/ref.fa SFS=$P/search/tumor.dedup.cap500.sfs PHASED=$P/haplotag/normal.phased.vcf.gz
  for f in $REF.fai $SFS $PHASED.tbi $P/align/{tumor,normal}.{raw,ec}.hp.bam.bai; do
    [[ -s $f ]] || die "missing $f: bash run_pair.sh $PAIR calls"
  done
  mkdir -p $OUT/align $OUT/time $OUT/calls
  for f in $P/align/{tumor,normal}.{raw,ec}.hp.bam{,.bai}; do ln -sfn $(readlink -f $f) $OUT/align/$(basename $f); done
  for c in $CALLERS; do
    log "timing $c default"
    call_$c default
  done
done

$PYTHON $REPO/analyses/runtime/summary.py $D
log "done: $D/time_summary.tsv, $D/time_table.tex"
