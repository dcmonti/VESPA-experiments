#!/usr/bin/env bash
# VESPA-only experiments on HG008 (and COLO829 -s50): the germline cascade, the breakpoint stages, the lost breakpoints,
# the germline filters one by one, homopolymer compression and the SFS length limit, and the germline set at a reduced
# normal. They run on the outputs of run_pair.sh for the pairs hg008 and colo829_s50 (and hg008_n18, hg008_n8 for the
# reduced normal) and do not change them.
#
# Every call is the VESPA default run (at least 3 supporting tumor reads; PASS records with tumor VAF < 0.05 flagged
# LOWVAF) with the flags of the pipeline (call_vespa in pipeline/steps.sh); "without the normal" = the same call without
# --normal-contigs-bam. Index and search options are those of step_index / step_sfs (HPC runs capped at 2, duplicates and
# SFS longer than 500 bp removed), except where a subcommand changes exactly one of them.
# Scoring: the paper's evaluation flow (step_evaluate of pipeline/evaluate.sh: GIAB preprocessing, Minda tolerance 500
# and min size 50, truvari; HG008 regions given to the tools with the excluded-truth rule, COLO829 genome-wide on
# chr1-22XY). That flow keeps PASS records only, so the records of each row are selected first: a row on every record
# ("no filters", "same allele", the cumulative filter rows) gets FILTER=PASS on all of them; a PASS row keeps PASS; a
# "+ LOWPOWER" row keeps PASS and LOWPOWER.
#
# Subcommands (each skips what exists; later ones need the earlier ones as listed):
#   cascade       Supplementary Table tab:res-cascade. Tumor SFS against four index contents: the reference alone
#                 (index built here), reference + contigs (the pair's base index), the full germline set (the pair's
#                 SFS), reference + HG008-N v6.3 (index built here). SFS placed on the genome through the tumor EC
#                 alignments; calls without the normal (with --call-provenance) on every index; calls with the normal
#                 on the reference alone, contigs and v6.3 (the full germline set's is the pair's default call). The
#                 calls on the reference-only SFS (over 200 M SFS) are the memory peak of the repository, run under an
#                 address-space cap of REF_CAP_GB (default 300). Breakpoint tables (bp_point_table_prov.py, 50 bp),
#                 Minda rows, table.tsv.                                   -> $O/cascade
#   bp            Figure fig:res-bp: per-breakpoint stages of each index (bp_points.py) and the figure by class and
#                 calling path (fig_bp_paths.py). Needs cascade.        -> $O/bp
#   lost          Supplementary Table tab:fr-lost: breakpoints that no SFS of the full germline set covers, read
#                 carriers (lost_points.py), allele lengths per read in tandem repeats and at the lost deletions,
#                 raw and EC, tumor and normal (tr_alleles.py), SFS of the reads with the somatic allele
#                 (tr_sfs_somatic.py). Needs bp.                         -> $O/bp
#   filters       Supplementary Table tab:fr-germline: no filters (call without the normal), same allele (call with the
#                 normal, every record), then the records flagged GERMLINE, POLYNORMAL, REPEATDEPTH, LOWPOWER, LOWVAF
#                 removed one at a time, in the order the gates are applied (the last row = the PASS records). HG008
#                 and COLO829 -s50.                                      -> $O/filters/{hg008,colo829_s50}
#   hpclen        Supplementary Table tab:fr-hpc-len: HPC x 500 bp limit. HPC + limit = the pair's default call; HPC
#                 without limit = tumor search against the pair's full index with --max-length 0; no HPC = base index,
#                 normal search, normal reads added, full index and tumor search all with --no-hpc, the tumor search
#                 with and without the cap. PASS records; table.tsv (SFS, clusters, candidate SVs, FILTER counts, TP/FP/FN/F1; times are
#                 not tabulated).                                        -> $O/hpclen
#   germline_set  Supplementary Table tab:lowcov-germline-set: for the normal at 35x (hg008), 18x (hg008_n18) and 8x
#                 (hg008_n8): unitigs (count, N50), their QV (meryl k = 21) and coverage of HG008-N v6.3 (minimap2
#                 asm5), tumor SFS against reference + contigs (the pair's base index) and against the full germline
#                 set (the pair's SFS), placed in the regions, as a percentage of the reference-only SFS. Needs
#                 cascade (reference-only and 35x placements).          -> $O/germline_set
#   index         Supplementary Table tab:lowcov-index: VESPA s = 8 at 35x (hg008), 18x (hg008_n18) and 8x (hg008_n8),
#                 with the normal, with the tumor SFS against three index contents: the reference alone (the cascade's
#                 SFS, the same at every coverage; call under REF_CAP_GB), reference + contigs of that normal (35x: the
#                 cascade's SFS; 18x, 8x: those of germline_set) and the full germline set (the pair's calls/vespa/t08).
#                 Each call on the tumor and normal alignments of its pair. PASS records; table.tsv (TP/FP/FN,
#                 precision, recall, F1). Needs cascade and germline_set.  -> $O/index
#   all           every subcommand above, in that order.
#
# Pairs read (run_pair.sh first): hg008 (all), colo829_s50 (filters), hg008_n18 and hg008_n8 (germline_set, index:
# the tumor of hg008 with the normal subsampled to 18x and 8x; their ec/normal.r_utg.fa.gz, index/base.fmd,
# search/tumor.dedup.cap500.sfs, logs/vespa_search_tumor.log, align/{tumor,normal}.ec.hp.bam and calls/vespa/t08 are used).
# Inputs: $INPUTS/hg008/HG008N_v6.3/HG008N_v6.3.fasta.gz and HG008N_v6.3.gaps.bed; meryl ($MERYL, default
# $ENVS/meryl/bin/meryl) for germline_set.
# Output: $RESULTS/vespa_variants/<subcommand>/ ($O).
# Env: REF_CAP_GB (300), address-space cap in GB of the calls on the reference-only SFS.
# Usage: bash analyses/vespa_variants.sh cascade|bp|lost|filters|hpclen|germline_set|index|all ...
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source $HERE/../config.sh
source $PIPELINE/steps.sh
source $PIPELINE/evaluate.sh
PAIR=vespa_variants
O=$RESULTS/vespa_variants
H=$RESULTS/hg008                     # HG008, the pair every HG008 experiment starts from
C50=$RESULTS/colo829_s50             # COLO829, reads aligned with -s50
CALL_THREADS=${CALL_THREADS:-16}
REF_CAP_GB=${REF_CAP_GB:-300}       # address-space cap of the calls on the reference-only SFS
PROJ_THREADS=${PROJ_THREADS:-4}      # placement workers for an SFS file over 1 GB (each worker holds every SFS)
MERYL=${MERYL:-$ENVS/meryl/bin/meryl}
V63=$INPUTS/hg008/HG008N_v6.3/HG008N_v6.3.fasta.gz
V63_GAPS=$INPUTS/hg008/HG008N_v6.3/HG008N_v6.3.gaps.bed
TRF=$REFS/human_GRCh38_no_alt_analysis_set.trf.bed
EXCL=$REFS/grch38_centromers.bed
# HG008 fields: TRUTH (V0.5 ALL), REF_FASTA (whole GRCh38-GIABv3)
eval "$(MM2_OPTS=; PHASED_VCF=; PUBLISHED=; source $PAIRS/hg008.sh; declare -p TRUTH REF_FASTA)"
HTRUTH=$TRUTH
HREF=$H/ref/ref.fa

# ---- helpers -------------------------------------------------------------------------------------------------------
# a .hpc sidecar of an index can be empty: it only has to exist
need() { local f; for f in "$@"; do if [[ $f == *.hpc ]]; then [[ -e $f ]]; else [[ -s $f ]]; fi || die "missing $f"; done; }

# vcall OUTDIR SFS NORMAL(1|0) PROVENANCE(1|0) [PAIR_DIR [RUN [CAP_GB]]]: the VESPA call of the pipeline on SFS, with
# or without the normal, optionally with the provenance dump (no effect on the calls); RUN = default (the default) or a
# threshold s (--min-cluster-weight, as call_vespa); CAP_GB = address-space cap of the call (0 = none, the default)
vcall() {
  local o=$1 sfs=$2 nb=$3 prov=$4 p=${5:-$H} run=${6:-default} cap=${7:-0} x=()
  [[ -s $o/calls.vcf ]] && return 0
  need $sfs $p/align/tumor.ec.hp.bam
  rm -rf $o; mkdir -p $o
  [[ $nb == 1 ]] && x+=(--normal-contigs-bam $p/align/normal.ec.hp.bam)
  [[ $prov == 1 ]] && x+=(--clip-clusters $o/calls.clipped_clusters --call-provenance $o/provenance.tsv)
  [[ $run == default ]] || x+=(--min-cluster-weight $run)
  log "call $o"
  ( [[ $cap == 0 ]] || ulimit -v $(( cap * 1024 * 1024 ))
    exec $VESPA call --reference $p/ref/ref.fa --bam $p/align/tumor.ec.hp.bam --sfs $sfs "${x[@]}" --bed-exclusion $EXCL \
      --min-sv-length 50 --min-mapq 60 --threads $CALL_THREADS > $o/calls.unsorted.vcf 2> $o/call.log ) \
    || die "call $o failed (see $o/call.log)"
  $BCFTOOLS sort $o/calls.unsorted.vcf -o $o/calls.vcf.part 2>/dev/null
  mv $o/calls.vcf.part $o/calls.vcf; rm $o/calls.unsorted.vcf
}

# vindex FMD HPC(1|0) INDEX_ARGS...: VESPA index as step_index (FMD format, 4G blocks), with or without HPC
vindex() {
  local fmd=$1 hpc=$2 h=(); [[ $hpc == 0 ]] && h=(--no-hpc); shift 2
  [[ -s $fmd && ( $hpc == 0 || -e $fmd.hpc ) ]] && return 0
  mkdir -p $(dirname $fmd)
  log "index $fmd"
  $VESPA index -d -m 4G -t $THREADS -p 0 "${h[@]}" "$@" -o $fmd.part > $fmd.log 2>&1
  check_vespa $fmd.log
  [[ -e $fmd.part.hpc ]] && mv $fmd.part.hpc $fmd.hpc
  mv $fmd.part $fmd
}

# vsearch INDEX HPC(1|0) READS OUT.sfs MAXLEN: VESPA search as step_sfs, SFS longer than MAXLEN dropped (0 = no cap);
# log OUT.sfs.log (its "SFS: ..." line gives the SFS written)
vsearch() {
  local h=(); [[ $2 == 0 ]] && h=(--no-hpc)
  [[ -s $4 ]] && return 0
  mkdir -p $(dirname $4)
  log "search $3 against $1"
  $VESPA search --index $1 --fastx $3 --bsize 10000 --threads $THREADS "${h[@]}" --max-length $5 > $4.part 2> $4.log
  check_vespa $4.log
  mv $4.part $4
}

# search_capped INDEX HPC READS OUTPREFIX: OUTPREFIX.dedup.cap500.sfs
search_capped() { vsearch $1 $2 $3 $4.dedup.cap500.sfs 500; }

# sfs_written LOG: the SFS written by a vespa search
sfs_written() { sed -n 's/.*SFS: [0-9]* computed.* \([0-9]*\) written.*/\1/p' $1; }

# place SFS DIR: the SFS projected on the genome through the HG008 tumor EC alignments (supplementary alignments
# included); where an SFS has an exact placement, its other (clipped-tail) placements are dropped -> DIR/sfs_clean.bed.gz
place() {
  local sfs=$1 d=$2 nt=$THREADS
  [[ -s $d/sfs_clean.bed.gz ]] && return 0
  need $sfs; mkdir -p $d
  [[ $(stat -L -c %s $sfs) -gt 1000000000 ]] && nt=$PROJ_THREADS
  log "place $sfs"
  $PYTHON $PIPELINE/sfs_to_genome.py $sfs $H/align/tumor.ec.hp.bam $d/sfs_supp.bed.gz $nt 2> $d/sfs_to_genome.log
  zcat $d/sfs_supp.bed.gz | sort -k4,4 -k5,5n -k6,6n -S8G -T $d | awk -F'\t' '
    function flush() { if (n == 0) return; for (i = 1; i <= n; i++) if (!hasexact || ex[i] == 1) print buf[i] }
    { key = $4 "\t" $5 "\t" $6
      if (key != prev) { flush(); n = 0; hasexact = 0; prev = key }
      n++; buf[n] = $0; ex[n] = $7; if ($7 == 1) hasexact = 1 }
    END { flush() }' | sort -k1,1 -k2,2n -S8G -T $d | gzip > $d/sfs_clean.bed.gz.part
  mv $d/sfs_clean.bed.gz.part $d/sfs_clean.bed.gz
  rm -f $d/sfs_supp.bed.gz
}

# bptable DIR PROVENANCE|- LABEL: DIR/bp_point_prov_tol50.tsv from DIR/sfs_clean.bed.gz (- = placed SFS only)
bptable() {
  local d=$1 prov=$2 t=$1/bp_point_prov_tol50.tsv
  [[ -s $t ]] && return 0
  [[ $prov == - ]] && { prov=$d/empty_provenance.tsv; : > $prov; }
  GT=$HTRUTH FAI=$HREF.fai TOL=50 $PYTHON $HERE/bp_point_table_prov.py $d $prov $3 > $t.part
  mv $t.part $t
}

# select_records VCF MODE(all|pass|passlp): the records a row keeps, as PASS records for the evaluation flow
select_records() {
  awk -F'\t' -v OFS='\t' -v m=$2 '/^#/ {print; next}
    m == "all" {$7 = "PASS"; print; next}
    m == "pass" && ($7 == "PASS" || $7 == ".") {print; next}
    m == "passlp" && ($7 == "PASS" || $7 == "." || $7 == "LOWPOWER") {$7 = "PASS"; print}' $1
}

# score DIR PAIR ROWS: ROWS lines "NAME VCF MODE"; records selected, then the evaluation of the pipeline with the
# truth, regions and reference of PAIR -> DIR/eval/<regions>/summary.tsv
score() {
  local d=$1 pair=$2 rows=$3
  ( MM2_OPTS=; PHASED_VCF=; PUBLISHED=; EVAL=none; REGIONS=
    source $PAIRS/$pair.sh
    OUT=$d; REF=$RESULTS/$pair/ref/ref.fa
    mkdir -p $d/selected
    while read -r n v m; do
      [[ -s $d/selected/$n.vcf ]] || { need $v; select_records $v $m > $d/selected/$n.vcf; }
      echo "$n $d/selected/$n.vcf"
    done < $rows > $d/selected.list
    eval_callsets() { cat $d/selected.list; }
    step_evaluate )
}

# ---- cascade -------------------------------------------------------------------------------------------------------
cascade() {
  local D=$O/cascade T=$H/ec/tumor.ec.fa.gz
  need $T $H/index/base.fmd $H/index/base.fmd.hpc $H/search/tumor.dedup.cap500.sfs $H/calls/vespa/default/calls.vcf $V63
  # tumor SFS against each index content (the full germline set: the pair's own)
  vindex $D/index/ref.fmd 1 $REF_FASTA
  search_capped $D/index/ref.fmd 1 $T $D/search/tumor.ref
  search_capped $H/index/base.fmd 1 $T $D/search/tumor.ref_utg
  vindex $D/index/ref_v63.fmd 1 $REF_FASTA $V63
  search_capped $D/index/ref_v63.fmd 1 $T $D/search/tumor.ref_v63
  declare -A SFS=([ref]=$D/search/tumor.ref.dedup.cap500.sfs [utg]=$D/search/tumor.ref_utg.dedup.cap500.sfs
                  [full]=$H/search/tumor.dedup.cap500.sfs [v63]=$D/search/tumor.ref_v63.dedup.cap500.sfs)
  # calls: without the normal (provenance) and with it; the full germline set with the normal = the pair's default call
  local ix
  vcall $D/ref/nofilters ${SFS[ref]} 0 1 $H default $REF_CAP_GB
  vcall $D/ref/normal ${SFS[ref]} 1 0 $H default $REF_CAP_GB
  for ix in utg full v63; do vcall $D/$ix/nofilters ${SFS[$ix]} 0 1; done
  for ix in utg v63; do vcall $D/$ix/normal ${SFS[$ix]} 1 0; done
  # stages
  for ix in ref utg full v63; do
    place ${SFS[$ix]} $D/$ix
    bptable $D/$ix $D/$ix/nofilters/provenance.tsv $ix
  done
  # calls, Minda
  cat > $D/rows.tsv <<EOF
R1_ref_nofilters $D/ref/nofilters/calls.vcf all
R1b_ref_incall $D/ref/normal/calls.vcf all
R1b_ref_pass $D/ref/normal/calls.vcf pass
R3_full_nofilters $D/full/nofilters/calls.vcf all
R4_full_incall $H/calls/vespa/default/calls.vcf all
R5_full_pass $H/calls/vespa/default/calls.vcf pass
R2_refutg_nofilters $D/utg/nofilters/calls.vcf all
R2b_refutg_incall $D/utg/normal/calls.vcf all
R2b_refutg_pass $D/utg/normal/calls.vcf pass
R2w_refv63_nofilters $D/v63/nofilters/calls.vcf all
R2wb_refv63_incall $D/v63/normal/calls.vcf all
R2wb_refv63_pass $D/v63/normal/calls.vcf pass
EOF
  score $D hg008 $D/rows.tsv
  [[ -s $D/v63_lengths.tsv ]] || zcat $V63 | awk '/^>/ {if (n) print n "\t" l; n = substr($1, 2); l = 0; next}
    {l += length($0)} END {print n "\t" l}' > $D/v63_lengths.tsv
  $PYTHON $HERE/cascade_table.py $D $H/ec/normal.r_utg.fa.gz $H/ec/normal.ec.fa.gz $H/logs/extract_missing_reads.log \
    $D/v63_lengths.tsv > $D/table.tsv
  column -t -s $'\t' $D/table.tsv 2>/dev/null || cat $D/table.tsv
}

# ---- bp ------------------------------------------------------------------------------------------------------------
bp() {
  local D=$O/cascade B=$O/bp
  mkdir -p $B
  if [[ ! -s $B/bp_points.tsv ]]; then
    $PYTHON $HERE/bp_points.py --out $B --truth $HTRUTH --trf $TRF --index ref=$D/ref/sfs_clean.bed.gz \
      --index utg=$D/utg/sfs_clean.bed.gz:$D/utg/nofilters/provenance.tsv \
      --index full=$D/full/sfs_clean.bed.gz:$D/full/nofilters/provenance.tsv \
      --index v63=$D/v63/sfs_clean.bed.gz:$D/v63/nofilters/provenance.tsv 2> $B/bp_points.log
  fi
  $PYTHON $HERE/fig_bp_paths.py $B
}

# ---- lost ----------------------------------------------------------------------------------------------------------
lost() {
  local B=$O/bp
  need $B/bp_points.tsv
  [[ -s $B/lost_points.tsv ]] || $PYTHON $HERE/lost_points.py $B $H/align/tumor.ec.hp.bam $H/align/normal.ec.hp.bam
  [[ -s $B/tr_alleles_summary.tsv ]] || $PYTHON $HERE/tr_alleles.py $B $HTRUTH $TRF $H/align
  [[ -s $B/tr_sfs_somatic.tsv ]] || $PYTHON $HERE/tr_sfs_somatic.py $B $O/cascade/full/sfs_clean.bed.gz \
    $O/cascade/v63/sfs_clean.bed.gz
  column -t -s $'\t' $B/lost_points.tsv 2>/dev/null || cat $B/lost_points.tsv
}

# ---- filters -------------------------------------------------------------------------------------------------------
# filter_rows NOFILTERS_VCF WITHNORMAL_VCF DIR: one VCF per cumulative row in DIR/rows, list DIR/rows.tsv
filter_rows() {
  local none=$1 full=$2 d=$3 drop="" bad n f
  bad=$(awk -F'\t' '!/^#/ && $7 !~ /^(PASS|GERMLINE|POLYNORMAL|REPEATDEPTH|LOWPOWER|LOWVAF)$/ {print $7}' $full | sort -u | tr '\n' ' ')
  [[ -z $bad ]] || die "unexpected FILTER values in $full: $bad"
  mkdir -p $d/rows
  cp $none $d/rows/F0_none.vcf; cp $full $d/rows/F1_sameallele.vcf
  local names=(F2_germline F3_polynormal F4_repeatdepth F5_lowpower F6_lowvaf) i=0
  for f in GERMLINE POLYNORMAL REPEATDEPTH LOWPOWER LOWVAF; do
    drop="$drop $f"
    awk -F'\t' -v drop="$drop" 'BEGIN {n = split(drop, x, " "); for (i = 1; i <= n; i++) d[x[i]] = 1}
      /^#/ || !($7 in d)' $full > $d/rows/${names[$i]}.vcf
    i=$((i + 1))
  done
  for n in F0_none F1_sameallele "${names[@]}"; do echo "$n $d/rows/$n.vcf all"; done > $d/rows.tsv
  # the last row must be the PASS records
  cmp -s <(grep -v '^#' $d/rows/F6_lowvaf.vcf) <(awk -F'\t' '!/^#/ && $7 == "PASS"' $full) \
    || die "F6_lowvaf differs from the PASS records of $full"
}

filters() {
  local D=$O/filters
  need $H/calls/vespa/default/calls.vcf $C50/calls/vespa/default/calls.vcf
  # HG008: the call without the normal is the cascade's (made here if missing)
  vcall $O/cascade/full/nofilters $H/search/tumor.dedup.cap500.sfs 0 1
  filter_rows $O/cascade/full/nofilters/calls.vcf $H/calls/vespa/default/calls.vcf $D/hg008
  score $D/hg008 hg008 $D/hg008/rows.tsv
  # COLO829 -s50
  vcall $D/colo829_s50/nofilters $C50/search/tumor.dedup.cap500.sfs 0 0 $C50
  filter_rows $D/colo829_s50/nofilters/calls.vcf $C50/calls/vespa/default/calls.vcf $D/colo829_s50
  score $D/colo829_s50 colo829_s50 $D/colo829_s50/rows.tsv
  local f; for f in $D/*/eval/*/summary.tsv; do echo "== $f"; grep '^minda' $f | cut -f2-5,8; done
}

# ---- hpclen --------------------------------------------------------------------------------------------------------
hpclen() {
  local D=$O/hpclen N=$O/hpclen/nohpc
  need $H/index/full.fmd $H/index/full.fmd.hpc $H/ec/normal.ec.fa.gz $H/ec/normal.r_utg.fa.gz $H/ec/tumor.ec.fa.gz
  # HPC, no limit: tumor search against the pair's full index without the cap
  vsearch $H/index/full.fmd 1 $H/ec/tumor.ec.fa.gz $D/hpc_nocap/tumor.dedup.nocap.sfs 0
  vcall $D/hpc_nocap/calls $D/hpc_nocap/tumor.dedup.nocap.sfs 1 0
  # no HPC: every index and search step of step_index / step_sfs with --no-hpc
  vindex $N/index/base.fmd 0 $REF_FASTA $H/ec/normal.r_utg.fa.gz
  vsearch $N/index/base.fmd 0 $H/ec/normal.ec.fa.gz $N/search/normal.sfs 0
  if [[ ! -s $N/search/normal.missing.fa.gz ]]; then
    $PYTHON $PIPELINE/extract_missing_reads.py $N/search/normal.sfs $H/ec/normal.ec.fa.gz $N/search/normal.missing.part.fa.gz \
      2> $N/extract_missing_reads.log
    mv $N/search/normal.missing.part.fa.gz $N/search/normal.missing.fa.gz
  fi
  vindex $N/index/full.fmd 0 -i $N/index/base.fmd $N/search/normal.missing.fa.gz
  vsearch $N/index/full.fmd 0 $H/ec/tumor.ec.fa.gz $N/search/tumor.dedup.cap500.sfs 500
  vsearch $N/index/full.fmd 0 $H/ec/tumor.ec.fa.gz $N/search/tumor.dedup.nocap.sfs 0
  vcall $D/nohpc_cap500/calls $N/search/tumor.dedup.cap500.sfs 1 0
  vcall $D/nohpc_nocap/calls $N/search/tumor.dedup.nocap.sfs 1 0
  # arm | calls dir | SFS log | normal-reads log
  local arms="hpc_cap500 $H/calls/vespa/default $H/logs/vespa_search_tumor.log $H/logs/extract_missing_reads.log
hpc_nocap $D/hpc_nocap/calls $D/hpc_nocap/tumor.dedup.nocap.sfs.log $H/logs/extract_missing_reads.log
nohpc_cap500 $D/nohpc_cap500/calls $N/search/tumor.dedup.cap500.sfs.log $N/extract_missing_reads.log
nohpc_nocap $D/nohpc_nocap/calls $N/search/tumor.dedup.nocap.sfs.log $N/extract_missing_reads.log"
  awk '{print $1, $2 "/calls.vcf", "pass"}' <<< "$arms" > $D/rows.tsv
  score $D hg008 $D/rows.tsv
  # table: SFS (search log), clusters total / passing the weight gate, candidate SVs and those removed by the normal
  # (first CALLER_STATS lines of call.log), normal reads added, records per FILTER, Minda TP/FP/FN/F1
  kv() { tr ' ' '\n' | awk -F= -v k="$1" '$1 == k {print $2}'; }
  { echo -e "arm\tSFS\tnormal_reads_added\tclusters\tclusters_passed_weight\tcandidate_svs\tremoved_by_normal\tGERMLINE\tPOLYNORMAL\tREPEATDEPTH\tLOWPOWER\tLOWVAF\tPASS\tclonal_TP\tclonal_FP\tclonal_FN\tclonal_F1\tcs_TP\tcs_FP\tcs_FN\tcs_F1"
    local arm cd sl ml cl sc row reg
    while read -r arm cd sl ml; do
      cl=$(grep -h 'CALLER_STATS\] clusters:' $cd/call.log | head -1 | sed 's/.*clusters: //')
      sc=$(grep -h 'CALLER_STATS\] subclusters:' $cd/call.log | head -1 | sed 's/.*| //')
      row="$arm\t$(sfs_written $sl)\t$(awk -F': ' '/^reads extracted/ {print $2}' $ml)"
      row="$row\t$(echo $cl | kv total)\t$(echo $cl | kv passed_weight)\t$(echo $sc | kv candidate_svs)\t$(echo $sc | kv filtered_germline)"
      row="$row\t$(awk -F'\t' '!/^#/ {n[$7]++} END {printf "%d\t%d\t%d\t%d\t%d\t%d", n["GERMLINE"], n["POLYNORMAL"], n["REPEATDEPTH"], n["LOWPOWER"], n["LOWVAF"], n["PASS"]}' $cd/calls.vcf)"
      for reg in clonal clonal_and_subclonal; do
        row="$row\t$(awk -F'\t' -v n=$arm '$1 == "minda" && $2 == n {printf "%d\t%d\t%d\t%.4f", $3, $4, $5, $8}' $D/eval/$reg/summary.tsv)"
      done
      echo -e "$row"
    done <<< "$arms"
  } > $D/table.tsv
  column -t -s $'\t' $D/table.tsv 2>/dev/null || cat $D/table.tsv
}

# ---- germline_set --------------------------------------------------------------------------------------------------
# unitig_metrics LABEL UNITIGS: QV (k-mers of the unitigs absent from HG008-N v6.3, merqury formula) and coverage of
# v6.3 by the primary alignments of the unitigs (minimap2 asm5, whole assembly in one index part)
unitig_metrics() {
  local d=$O/germline_set/qc/$1 utg=$2 r=$O/germline_set/qc/ref
  [[ -s $d/metrics.tsv ]] && return 0
  mkdir -p $d $r
  [[ -s $r/v63.asm5.mmi ]] || { $MINIMAP2 -x asm5 -I 16g -t $THREADS -d $r/v63.asm5.mmi.part $V63 2> $r/minimap2_index.log
                                mv $r/v63.asm5.mmi.part $r/v63.asm5.mmi; }
  [[ -e $r/v63.k21.meryl.done ]] || { rm -rf $r/v63.k21.meryl
    $MERYL count k=21 threads=$THREADS memory=64 $V63 output $r/v63.k21.meryl > $r/meryl_count.log 2>&1
    touch $r/v63.k21.meryl.done; }
  if [[ ! -s $d/utg_vs_v63.paf.gz ]]; then
    $MINIMAP2 -c --eqx --secondary=no -t $THREADS $r/v63.asm5.mmi $utg 2> $d/minimap2.log | gzip > $d/utg_vs_v63.paf.gz.part
    mv $d/utg_vs_v63.paf.gz.part $d/utg_vs_v63.paf.gz
  fi
  if [[ ! -s $d/kmer.tsv ]]; then
    rm -rf $d/utg.meryl $d/utg_only.meryl
    $MERYL count k=21 threads=$THREADS memory=64 $utg output $d/utg.meryl > $d/meryl_count.log 2>&1
    $MERYL difference threads=$THREADS memory=64 $d/utg.meryl $r/v63.k21.meryl output $d/utg_only.meryl > $d/meryl_difference.log 2>&1
    # "present" = k-mers counted with their multiplicity
    present() { $MERYL statistics $1 2> /dev/null | awk 'NR <= 12 && $1 == "present" {print $2}'; }
    printf "k\ttotal\tmissing_total\n21\t%s\t%s\n" $(present $d/utg.meryl) $(present $d/utg_only.meryl) > $d/kmer.tsv.part
    mv $d/kmer.tsv.part $d/kmer.tsv
    rm -rf $d/utg.meryl $d/utg_only.meryl
  fi
  $PYTHON $HERE/unitig_qc.py $1 $utg $O/cascade/v63_lengths.tsv $V63_GAPS $d > /dev/null
}

germline_set() {
  local D=$O/germline_set specs=() lab p x
  need $O/cascade/ref/bp_point_prov_tol50.tsv $O/cascade/v63_lengths.tsv $V63_GAPS
  for x in 35:hg008 18:hg008_n18 8:hg008_n8; do
    lab=${x%%:*}x; p=$RESULTS/${x#*:}
    need $p/ec/normal.r_utg.fa.gz $p/search/tumor.dedup.cap500.sfs $p/logs/vespa_search_tumor.log
    unitig_metrics $lab $p/ec/normal.r_utg.fa.gz
    if [[ $lab == 35x ]]; then
      # the full normal: the cascade's placements
      specs+=("$lab:$p/ec/normal.r_utg.fa.gz:$D/qc/$lab:$p/logs/vespa_search_tumor.log:$O/cascade/utg/bp_point_prov_tol50.tsv:$O/cascade/full/bp_point_prov_tol50.tsv")
      continue
    fi
    need $p/index/base.fmd $p/index/base.fmd.hpc
    search_capped $p/index/base.fmd 1 $H/ec/tumor.ec.fa.gz $D/$lab/search/tumor.ref_utg
    place $D/$lab/search/tumor.ref_utg.dedup.cap500.sfs $D/$lab/utg; bptable $D/$lab/utg - ${lab}_utg
    place $p/search/tumor.dedup.cap500.sfs $D/$lab/full; bptable $D/$lab/full - ${lab}_full
    specs+=("$lab:$p/ec/normal.r_utg.fa.gz:$D/qc/$lab:$p/logs/vespa_search_tumor.log:$D/$lab/utg/bp_point_prov_tol50.tsv:$D/$lab/full/bp_point_prov_tol50.tsv")
  done
  $PYTHON $HERE/germline_set_table.py $O/cascade/ref/bp_point_prov_tol50.tsv "${specs[@]}" > $D/table.tsv
  column -t -s $'\t' $D/table.tsv 2>/dev/null || cat $D/table.tsv
}

# ---- index ---------------------------------------------------------------------------------------------------------
index() {
  local D=$O/index x c p ix
  need $O/cascade/search/tumor.ref.dedup.cap500.sfs $O/cascade/search/tumor.ref_utg.dedup.cap500.sfs
  mkdir -p $D; : > $D/rows.tsv
  for x in 35x:hg008 18x:hg008_n18 8x:hg008_n8; do
    c=${x%%:*}; p=$RESULTS/${x#*:}
    need $p/calls/vespa/t08/calls.vcf
    declare -A SFS=([ref]=$O/cascade/search/tumor.ref.dedup.cap500.sfs
                    [refutg]=$O/germline_set/$c/search/tumor.ref_utg.dedup.cap500.sfs)
    [[ $c == 35x ]] && SFS[refutg]=$O/cascade/search/tumor.ref_utg.dedup.cap500.sfs
    vcall $D/$c/ref ${SFS[ref]} 1 0 $p 8 $REF_CAP_GB
    vcall $D/$c/refutg ${SFS[refutg]} 1 0 $p 8
    for ix in ref refutg; do echo "n${c}_${ix} $D/$c/$ix/calls.vcf pass"; done >> $D/rows.tsv
    echo "n${c}_draft $p/calls/vespa/t08/calls.vcf pass" >> $D/rows.tsv
  done
  score $D hg008 $D/rows.tsv
  { echo -e "normal\tindex\tTP\tFP\tFN\tprecision\trecall\tF1"
    awk -F'\t' -v OFS='\t' '$1 == "minda" {split($2, a, "_"); sub(/^n/, "", a[1])
      printf "%s\t%s\t%d\t%d\t%d\t%.3f\t%.3f\t%.3f\n", a[1], a[2], $3, $4, $5, $6, $7, $8}' \
      $D/eval/clonal_and_subclonal/summary.tsv; } > $D/table.tsv
  column -t -s $'\t' $D/table.tsv 2>/dev/null || cat $D/table.tsv
}

[[ $# -gt 0 ]] || die "usage: vespa_variants.sh cascade|bp|lost|filters|hpclen|germline_set|index|all ..."
for cmd in "$@"; do
  case $cmd in
    all) for c in cascade bp lost filters hpclen germline_set index; do log "$c"; $c; done ;;
    cascade|bp|lost|filters|hpclen|germline_set|index) log "$cmd"; $cmd ;;
    *) die "unknown subcommand $cmd" ;;
  esac
done
log "done"
