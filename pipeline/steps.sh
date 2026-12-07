# The steps of one tumor/normal pair, sourced by run_pair.sh after config.sh and the pair file.
# Every step writes under $OUT = $RESULTS/<pair>, skips what it finds already written, and times each command with
# GNU time ($OUT/time/<step>.txt). Files are written as *.part and renamed when complete.

log() { echo "[$(date -u '+%F %T')] $PAIR: $*"; }
die() { echo "[$(date -u '+%F %T')] $PAIR: $*" >&2; exit 1; }
# GNU time reports are needed only by analyses/runtime.sh: without GNU time the command runs untimed
timed() {
  local name=$1; shift
  if [[ -x ${GNU_TIME:=/usr/bin/time} ]]; then $GNU_TIME -v -o $OUT/time/$name.txt "$@"; else "$@"; fi
}

# source_kind SPEC / source_arg SPEC: "bam:/path" -> bam, /path
source_kind() { echo "${1%%:*}"; }
source_arg()  { echo "${1#*:}"; }
other() { echo "$RESULTS/$(source_arg $1)"; }   # output directory of the pair a source refers to

# ---- 1. reference --------------------------------------------------------------------------------------------------
# The chromosomes the pair is called on, in the order of $CHROMS; the index uses the whole reference ($REF_FASTA).
step_reference() {
  REF=$OUT/ref/ref.fa
  [[ -s $REF.fai ]] && return 0
  mkdir -p $OUT/ref
  $SAMTOOLS faidx $REF_FASTA $CHROMS > $REF.part && mv $REF.part $REF
  $SAMTOOLS faidx $REF
}

# ---- 2. reads: one FASTQ per chromosome ------------------------------------------------------------------------------
# bam:PATH    reads whose primary alignment is on a chromosome of $CHROMS (-F 0x900: each read once)
# reads:DIR   FASTQ already split by chromosome, DIR/<chrom>.fq.gz (written by a prepare/ script)
step_reads() { # sample spec
  local s=$1 spec=$2 kind; kind=$(source_kind $spec)
  [[ $kind == bam || $kind == reads ]] || return 0
  [[ -s $OUT/align/$s.raw.bam.bai || -s $OUT/align/$s.raw.hp.bam.bai ]] && return 0
  mkdir -p $OUT/reads
  for c in $CHROMS; do
    local fq=$OUT/reads/$s.$c.fq.gz
    [[ -s $fq ]] && continue
    if [[ $kind == bam ]]; then
      timed extract.$s.$c bash -o pipefail -c "$SAMTOOLS view -u -F 0x900 $(source_arg $spec) $c | $SAMTOOLS fastq - 2>/dev/null | gzip -1 > $fq.part"
      mv $fq.part $fq
    else
      ln -sf $(source_arg $spec)/$c.fq.gz $fq
    fi
  done
}

# ---- 3. error correction, one chromosome at a time ------------------------------------------------------------------
# Tumor: --ec-only (only the corrected reads). Normal: full run, whose unitigs (r_utg) enter the index, each name
# prefixed with its chromosome because hifiasm gives the same names in every run.
step_ec() { # sample het_cov
  local s=$1 het=$2 ec=$OUT/ec/$1.ec.fa.gz
  [[ -s $ec ]] && return 0
  mkdir -p $OUT/ec $OUT/logs
  for c in $CHROMS; do
    local part=$OUT/ec/$s.$c.ec.fa.gz work=$OUT/ec/$s.$c.work mode=--ec-only
    [[ -s $part ]] && continue
    [[ $s == normal ]] && mode=--write-ec
    rm -rf $work; mkdir -p $work
    timed hifiasm.$s.$c $HIFIASM -t $THREADS $mode --het-cov $het -o $work/ec $OUT/reads/$s.$c.fq.gz \
      > $OUT/logs/hifiasm.$s.$c.log 2>&1
    [[ $s == normal ]] && awk -v p=${c}_ '/^S/ {print ">" p $2; print $3}' $work/ec.bp.r_utg.gfa | gzip -1 > $OUT/ec/normal.$c.r_utg.fa.gz
    gzip -1 -c $work/ec.ec.fa > $part.part && mv $part.part $part
    rm -rf $work
  done
  # concatenated gzip files are a valid gzip file
  [[ $s == normal ]] && cat $(for c in $CHROMS; do echo $OUT/ec/normal.$c.r_utg.fa.gz; done) > $OUT/ec/normal.r_utg.fa.gz
  cat $(for c in $CHROMS; do echo $OUT/ec/$s.$c.ec.fa.gz; done) > $ec.part && mv $ec.part $ec
  rm -f $OUT/ec/$s.chr*.ec.fa.gz $OUT/ec/normal.chr*.r_utg.fa.gz
}

# ---- 4. alignment of the raw and the corrected reads ----------------------------------------------------------------
step_align() { # sample reads(raw|ec) input_files...
  local s=$1 r=$2; shift 2
  local bam=$OUT/align/$s.$r.bam
  [[ -s $bam.bai || -s $OUT/align/$s.$r.hp.bam.bai ]] && return 0
  mkdir -p $OUT/align $OUT/logs
  timed align.$s.$r bash -o pipefail -c "zcat $* | $MINIMAP2 -ax map-hifi $MM2_OPTS -t $THREADS $REF - 2> $OUT/logs/minimap2.$s.$r.log \
    | $SAMTOOLS sort -@ $IO_THREADS -m 4G -T $OUT/align/$s.$r.sort -o $bam.part -"
  mv $bam.part $bam
  $SAMTOOLS index -@ $IO_THREADS $bam
}

# ---- 5. haplotagging -------------------------------------------------------------------------------------------------
# Small variants of the normal (DeepVariant, PACBIO model) phased with whatshap on the raw normal alignment, unless the
# pair gives a phased VCF. Every read is assigned a haplotype on the raw alignments (whatshap haplotag, supplementary
# alignments with their read); HP and PS are written by read name into the raw and the corrected alignments.
step_phase() {
  PHASED=$OUT/haplotag/normal.phased.vcf.gz
  [[ -s $PHASED.tbi ]] && return 0
  mkdir -p $OUT/haplotag $OUT/logs
  if [[ -n ${PHASED_VCF:-} ]]; then
    ln -sf $PHASED_VCF $PHASED; ln -sf $PHASED_VCF.tbi $PHASED.tbi; return 0
  fi
  local dv=$OUT/haplotag/normal.dv.vcf.gz raw=$OUT/align/normal.raw.bam
  [[ -s $raw ]] || raw=$OUT/align/normal.raw.hp.bam
  if [[ ! -s $dv.tbi ]]; then
    mkdir -p $OUT/haplotag/tmp
    timed deepvariant $SINGULARITY exec --cleanenv -B $OUT -B $(dirname $(readlink -f $raw)) --env TMPDIR=$OUT/haplotag/tmp $DEEPVARIANT \
      run_deepvariant --model_type=PACBIO --ref=$REF --reads=$raw --output_vcf=$dv --num_shards=$THREADS \
        --intermediate_results_dir=$OUT/haplotag/dv_intermediate > $OUT/logs/deepvariant.log 2>&1
    rm -rf $OUT/haplotag/tmp $OUT/haplotag/dv_intermediate
  fi
  timed whatshap_phase $WHATSHAP phase --reference $REF --ignore-read-groups -o $PHASED.part.vcf.gz $dv $raw \
    > $OUT/logs/whatshap_phase.log 2>&1
  mv $PHASED.part.vcf.gz $PHASED
  $TABIX -f -p vcf $PHASED
}

step_haplotag() { # sample
  local s=$1 list=$OUT/haplotag/$1.haplotags.tsv raw=$OUT/align/$1.raw.bam
  [[ -s $OUT/align/$s.raw.hp.bam.bai && -s $OUT/align/$s.ec.hp.bam.bai ]] && return 0
  [[ -s $raw ]] || raw=$OUT/align/$s.raw.hp.bam
  if [[ ! -s $list ]]; then
    timed whatshap_haplotag.$s $WHATSHAP haplotag --reference $REF --ignore-read-groups --tag-supplementary \
      --output /dev/null --output-haplotag-list $list.part $PHASED $raw > $OUT/logs/whatshap_haplotag.$s.log 2>&1
    mv $list.part $list
  fi
  for r in raw ec; do
    local in=$OUT/align/$s.$r.bam hp=$OUT/align/$s.$r.hp.bam
    [[ -s $hp.bai ]] && continue
    timed tag.$s.$r $PYTHON $PIPELINE/tag_bam_from_list.py $in $list $hp.part --threads $IO_THREADS --with-ps 2> $OUT/logs/tag.$s.$r.log
    mv $hp.part $hp
    $SAMTOOLS index -@ $IO_THREADS $hp
    rm -f $in $in.bai
  done
}

# ---- 6. VESPA index and SFS ------------------------------------------------------------------------------------------
# Base index: the whole reference + the normal unitigs. The normal reads that still produce SFS against it carry
# germline sequence the unitigs miss, and are added (full index). The tumor SFS against the full index are deduplicated
# and those longer than 500 bp dropped. Index and search compress homopolymers, runs capped at 2.
HPC="--hpc --hpc-cap 2"
check_vespa() { grep -qa "All done!" $1 || die "vespa failed, see $1"; }

step_index() {
  INDEX=$OUT/index/full.fmd
  [[ -e $INDEX.hpc ]] && return 0   # the .hpc sidecar can be empty; it is moved in last
  mkdir -p $OUT/index $OUT/search $OUT/logs
  local base=$OUT/index/base.fmd nsfs=$OUT/search/normal.sfs miss=$OUT/search/normal.missing.fa.gz
  if [[ ! -e $base.hpc ]]; then
    timed vespa_index_base $VESPA index -d -m 4G -t $THREADS -p 0 $HPC $REF_FASTA $OUT/ec/normal.r_utg.fa.gz -o $base.part \
      > $OUT/logs/vespa_index_base.log 2>&1
    check_vespa $OUT/logs/vespa_index_base.log
    mv $base.part $base; mv $base.part.hpc $base.hpc
  fi
  if [[ ! -s $nsfs ]]; then
    timed vespa_search_normal $VESPA search --index $base --fastx $OUT/ec/normal.ec.fa.gz --bsize 10000 --threads $THREADS $HPC \
      > $nsfs.part 2> $OUT/logs/vespa_search_normal.log
    check_vespa $OUT/logs/vespa_search_normal.log
    mv $nsfs.part $nsfs
  fi
  [[ -s $miss ]] || { timed extract_missing_reads $PYTHON $PIPELINE/extract_missing_reads.py $nsfs $OUT/ec/normal.ec.fa.gz $miss.part.gz \
                        2> $OUT/logs/extract_missing_reads.log && mv $miss.part.gz $miss; }
  timed vespa_index_full $VESPA index -d -m 4G -t $THREADS -p 0 $HPC -i $base $miss -o $INDEX.part > $OUT/logs/vespa_index_full.log 2>&1
  check_vespa $OUT/logs/vespa_index_full.log
  mv $INDEX.part $INDEX; mv $INDEX.part.hpc $INDEX.hpc
}

step_sfs() {
  SFS=$OUT/search/tumor.dedup.cap500.sfs
  [[ -s $SFS ]] && return 0
  mkdir -p $OUT/search
  local raw=$OUT/search/tumor.sfs
  if [[ ! -s $raw ]]; then
    timed vespa_search_tumor $VESPA search --index $INDEX --fastx $OUT/ec/tumor.ec.fa.gz --bsize 10000 --threads $THREADS $HPC \
      > $raw.part 2> $OUT/logs/vespa_search_tumor.log
    check_vespa $OUT/logs/vespa_search_tumor.log
    mv $raw.part $raw
  fi
  timed dedup_sfs $PYTHON $PIPELINE/dedup_sfs.py $raw $SFS.part --max-length 500 2> $OUT/logs/dedup_sfs.log
  mv $SFS.part $SFS
}

# ---- 7. calls --------------------------------------------------------------------------------------------------------
# A run is "default" or a threshold s on the minimum number of supporting tumor reads: VESPA --min-cluster-weight,
# Severus --min-support, SAVANA --min_support, nanomonsv --min_tumor_variant_read_num, Sniffles2 --minsupport.
# Severus, SAVANA, nanomonsv and Sniffles2: the commands of the GIAB HG008 Minda ensemble, with the PacBio HiFi presets
# of SAVANA (--pb) and nanomonsv (--qv25); they read the raw alignments, VESPA the corrected ones and the SFS.
# Each caller runs with its own environment first on PATH (the helper programs it calls by name).
# Output: $OUT/calls/<caller>/<run>/<VCF>, the VCF named in CALL_VCF.
declare -A CALL_VCF=([vespa]=calls.vcf [severus]=somatic_SVs/severus_somatic.vcf
  [savana]=tumor.raw.hp.classified.somatic.vcf [nanomonsv]=tumor.nanomonsv.result.vcf [sniffles2]=merge_somatic_only.vcf)
run_name() { [[ $1 == default ]] && echo default || printf "t%02d" $1; }

call_vespa() { # run
  local run=$(run_name $1) o=$OUT/calls/vespa/$(run_name $1) sup=()
  [[ -s $o/calls.vcf ]] && return 0
  [[ $1 == default ]] || sup=(--min-cluster-weight $1)
  rm -rf $o; mkdir -p $o
  timed vespa.$run $VESPA call --reference $REF --bam $OUT/align/tumor.ec.hp.bam --sfs $SFS \
    --normal-contigs-bam $OUT/align/normal.ec.hp.bam --bed-exclusion $REFS/grch38_centromers.bed "${sup[@]}" \
    --min-sv-length 50 --min-mapq 60 --threads $CALL_THREADS > $o/calls.unsorted.vcf 2> $o/call.log
  $BCFTOOLS sort $o/calls.unsorted.vcf -o $o/calls.vcf 2>/dev/null
  rm $o/calls.unsorted.vcf
}

call_severus() { # run
  local run=$(run_name $1) o=$OUT/calls/severus/$(run_name $1) x=()
  [[ -s $o/${CALL_VCF[severus]} ]] && return 0
  [[ $1 == default ]] || x=(--min-support $1)
  rm -rf $o; mkdir -p $o
  PATH=$(dirname $SEVERUS):$PATH timed severus.$run $SEVERUS --target-bam $OUT/align/tumor.raw.hp.bam --control-bam $OUT/align/normal.raw.hp.bam \
    --vntr-bed $REFS/human_GRCh38_no_alt_analysis_set.trf.bed --out-dir $o -t $CALL_THREADS --phasing-vcf $PHASED \
    --max-genomic-len 2000000 --TIN-ratio 0 "${x[@]}" > $o/severus.log 2>&1
}

call_savana() { # run
  local run=$(run_name $1) o=$OUT/calls/savana/$(run_name $1) x=()
  [[ -s $o/${CALL_VCF[savana]} ]] && return 0
  [[ $1 == default ]] || x=(--min_support $1)
  rm -rf $o; mkdir -p $o
  PATH=$(dirname $SAVANA):$PATH timed savana.$run $SAVANA --tumour $OUT/align/tumor.raw.hp.bam --normal $OUT/align/normal.raw.hp.bam --ref $REF \
    --length 50 --pb --threads $CALL_THREADS --outdir $o "${x[@]}" > $o/savana.log 2>&1
}

call_nanomonsv() { # run
  local run=$(run_name $1) p=$OUT/calls/nanomonsv/parse o=$OUT/calls/nanomonsv/$(run_name $1) x=()
  [[ -s $o/${CALL_VCF[nanomonsv]} ]] && return 0
  mkdir -p $p
  # parse once per sample, shared by every run (a lock, since the runs go in parallel)
  ( flock 9
    for s in tumor normal; do
      [[ -s $p/$s.bp_info.sorted.bed.gz ]] || PATH=$(dirname $NANOMONSV):$PATH timed nanomonsv_parse.$s $NANOMONSV parse $OUT/align/$s.raw.hp.bam $p/$s > $p/parse_$s.log 2>&1
    done ) 9> $p.lock
  [[ $1 == default ]] || x=(--min_tumor_variant_read_num $1)
  rm -rf $o; mkdir -p $o
  ln -s $p/tumor.* $p/normal.* $o/     # get writes next to the tumor prefix: one set of links per run
  PATH=$(dirname $NANOMONSV):$PATH timed nanomonsv_get.$run $NANOMONSV get $o/tumor $OUT/align/tumor.raw.hp.bam $REF --control_prefix $o/normal \
    --control_bam $OUT/align/normal.raw.hp.bam --single_bnd --min_indel_size 50 --qv25 --processes $CALL_THREADS "${x[@]}" \
    > $o/get.log 2>&1
  find $o -maxdepth 1 -type l -delete
}

call_sniffles2() { # run
  local run=$(run_name $1) s=$OUT/calls/sniffles2 o=$OUT/calls/sniffles2/$(run_name $1) x=()
  local vntr=$REFS/human_GRCh38_no_alt_analysis_set.trf.bed
  [[ -s $o/${CALL_VCF[sniffles2]} ]] && return 0
  mkdir -p $s
  ( flock 9
    [[ -s $s/normal.snf ]] || PATH=$(dirname $SNIFFLES):$PATH timed sniffles.normal $SNIFFLES --input $OUT/align/normal.raw.hp.bam --snf $s/normal.snf \
      --tandem-repeats $vntr --reference $REF --threads $CALL_THREADS --minsvlen 50 > $s/normal.log 2>&1 ) 9> $s.lock
  [[ $1 == default ]] || x=(--minsupport $1)
  rm -rf $o; mkdir -p $o
  PATH=$(dirname $SNIFFLES):$PATH timed sniffles.tumor.$run $SNIFFLES --input $OUT/align/tumor.raw.hp.bam --snf $o/tumor.snf --tandem-repeats $vntr \
    --reference $REF --threads $CALL_THREADS --minsvlen 50 "${x[@]}" > $o/tumor.log 2>&1
  # normal first, tumor second: SUPP_VEC '01' = called in the tumor and not in the normal
  PATH=$(dirname $SNIFFLES):$PATH timed sniffles_combine.$run $SNIFFLES --input $s/normal.snf $o/tumor.snf --vcf $o/merge_normal_tumor.vcf \
    --threads $CALL_THREADS > $o/combine.log 2>&1
  $BCFTOOLS view -i "SUPP_VEC = '01'" $o/merge_normal_tumor.vcf > $o/merge_somatic_only.vcf
}

# step_calls: every caller of $CALLERS over its runs; the callers in parallel, the runs of one caller in sequence.
step_calls() {
  mkdir -p $OUT/calls $OUT/logs
  local pids=() c runs
  for c in $CALLERS; do
    if [[ $c == vespa ]]; then runs=$VESPA_RUNS; else runs=$CALLER_RUNS; fi
    ( for r in $runs; do call_$c $r || { echo "$c $r failed" >&2; exit 1; }; done ) > $OUT/logs/calls.$c.log 2>&1 &
    pids+=($!)
  done
  local failed=0 p
  for p in "${pids[@]}"; do wait $p || failed=1; done
  [[ $failed == 0 ]] || die "a caller failed, see $OUT/logs/calls.*.log"
}
