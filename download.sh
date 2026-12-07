#!/usr/bin/env bash
# Tools and inputs of the experiments, downloaded to the paths config.sh gives, each checked against its md5.
#   tools    VESPA and hifiasm releases (static binaries), Minda at the commit of the paper
#   refs     GRCh38-GIABv3, tandem repeats of Severus, centromeres and telomeres
#   hg008    HG008 PacBio Revio reads (NIST alignments), V0.5 somatic SV benchmark, GIAB Minda-ensemble HiFi call sets,
#            HG008-N assemblies (verkko 2.2, curated v6.3)
#   hg008_nd HG008-N-D reads (BCM), for the purity mixtures
#   colo829  COLO829 PacBio Revio reads, truth set of Valle-Inclan et al. 2022, call sets of Qin et al.
#   castle   the five CASTLE cell-line pairs (HCC1395 BAMs, SRA files of the others) and the CASTLE call sets
#   hg002    HG002 GIAB v5.0q truth, for the LOWPOWER detection rate
# Usage: bash download.sh [tools] [refs] [hg008] [colo829] ...    (no argument: all)
#        CHECK=1 bash download.sh ...                             (only check that every URL answers)
set -euo pipefail
HERE=$(dirname "$(readlink -f "$0")")
source $HERE/config.sh
log() { echo "[$(date -u '+%F %T')] $*"; }

GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
HG008_FTP=$GIAB/data_somatic/HG008/Liss_lab
PACBIO=https://downloads.pacbcloud.com/public/revio/2023Q2/COLO829
ZENODO=https://zenodo.org/records
CHECK=${CHECK:-0}

# get URL DEST: curl, or wget where curl is missing
get() { if command -v curl > /dev/null; then curl -fL --retry 5 -C - -o "$2" "$1"; else wget -nv -c -t 5 -O "$2" "$1"; fi; }
# fetch URL DEST [MD5]: download unless DEST exists, then check the md5 when one is given (once: DEST.md5ok marks it).
fetch() {
  local url=$1 dst=$2 md5=${3:-}
  if [[ $CHECK == 1 ]]; then
    if command -v curl > /dev/null; then echo -e "$(curl -sIL -o /dev/null -w '%{http_code}' "$url")\t$url"
    else wget -q --spider "$url" && echo -e "ok\t$url" || echo -e "FAIL\t$url"; fi
    return 0
  fi
  mkdir -p "$(dirname $dst)"
  if [[ ! -s $dst ]]; then
    log "download $url"
    get "$url" $dst.part
    mv $dst.part $dst
  fi
  [[ -z $md5 || -e $dst.md5ok ]] && return 0
  echo "$md5  $dst" | md5sum -c --quiet - || { echo "md5 mismatch: $dst" >&2; exit 1; }
  touch $dst.md5ok
}

tools() {
  fetch https://github.com/dcmonti/VESPA/releases/download/v1.0.2/vespa_linux_x86-64 $VESPA 18dc073dafd68d5038b518dd082fddb8
  fetch https://github.com/ldenti/hifiasm/releases/download/v1.0.2-somatic/hifiasm_linux_x86-64 $HIFIASM ecd2d231d036de46e2f26d657d64d1a3
  [[ $CHECK == 1 ]] || chmod +x $VESPA $HIFIASM
  local m=$(dirname $MINDA)
  if [[ $CHECK == 0 && ! -s $MINDA ]]; then
    rm -rf $m   # a clone interrupted before
    git clone https://github.com/KolmogorovLab/minda $m && git -C $m checkout 6e13ee5
  fi
}

refs() {
  local f=GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz
  fetch $GIAB/release/references/GRCh38/$f     $REFS/GRCh38_GIABv3.fasta.gz 939ce19062d1462c09b88c55faca4d76
  fetch $GIAB/release/references/GRCh38/$f.fai $REFS/GRCh38_GIABv3.fasta.gz.fai
  fetch $GIAB/release/references/GRCh38/$f.gzi $REFS/GRCh38_GIABv3.fasta.gz.gzi
  # Severus 1.7, vntrs/: the file used by Minda and given to Severus and Sniffles2
  fetch https://raw.githubusercontent.com/KolmogorovLab/Severus/1.7/vntrs/human_GRCh38_no_alt_analysis_set.trf.bed \
        $REFS/human_GRCh38_no_alt_analysis_set.trf.bed 86d75a85add01f940c4d5abc4bd596b9
  # no public source: distributed with this repository
  [[ $CHECK == 1 || -s $REFS/grch38_centromers.bed ]] || cp $HERE/data/grch38_centromers.bed $REFS/
}

hg008() {
  local d=$INPUTS/hg008 r=$HG008_FTP/PacBio_Revio_20240125
  fetch $r/HG008-T_PacBio-HiFi-Revio_20240125_116x_GRCh38-GIABv3.bam       $d/HG008-T.jan2024.bam   60fe2f126ecfc1e1085343d744e57ad0
  fetch $r/HG008-T_PacBio-HiFi-Revio_20240125_116x_GRCh38-GIABv3.bam.bai   $d/HG008-T.jan2024.bam.bai
  fetch $r/HG008-N-P_PacBio-HiFi-Revio_20240125_35x_GRCh38-GIABv3.bam      $d/HG008-N-P.jan2024.bam 83b03d37f23db9405246aedfedc1c0da
  fetch $r/HG008-N-P_PacBio-HiFi-Revio_20240125_35x_GRCh38-GIABv3.bam.bai  $d/HG008-N-P.jan2024.bam.bai
  # V0.5 somatic SV draft benchmark; the VCF is used uncompressed
  local v=$HG008_FTP/analysis/NIST_HG008-T_somatic-stvar-CNV_DraftBenchmark_V0.5-20260318 g=$d/truth
  local vcf=GRCh38_HG008-T-V0.5_somatic-stvar_ALL.draftbenchmark.vcf
  fetch $v/$vcf.gz $g/$vcf.gz
  if [[ $CHECK == 0 ]]; then
    [[ -s $g/$vcf ]] || zcat $g/$vcf.gz > $g/$vcf
    echo "778225b2dff9a74797c6632d03113544  $g/$vcf" | md5sum -c --quiet -
  fi
  for reg in clonal clonal_and_subclonal; do
    fetch $v/GRCh38_HG008-T-V0.5_somatic-stvar-$reg.draftbenchmark.bed $g/GRCh38_HG008-T-V0.5_somatic-stvar-$reg.draftbenchmark.bed
  done
  fetch $v/README.md $g/README.md
  # GIAB HG008 Minda ensemble: the HiFi call sets of Severus, SAVANA, nanomonsv and Sniffles2 (published call sets)
  local e=$HG008_FTP/analysis/NIH-NCI_minda-ensemble_20240710/vcf
  fetch $e/severus_hifi_vaf.vcf   $d/published/severus_hifi_vaf.vcf   b502b16b54be5597ef6889bfa43f7e68
  fetch $e/savana_hifi_vaf.vcf    $d/published/savana_hifi_vaf.vcf    829dca3167f3927905f2e9c56419d680
  fetch $e/nanomonsv_hifi_vaf.vcf $d/published/nanomonsv_hifi_vaf.vcf f6ae8d16ab288b496105f80480a75abe
  fetch $e/sniffles_hifi_vaf.vcf  $d/published/sniffles_hifi_vaf.vcf  e7faac1a4586e4b7e5c92a3125382392
  # HG008-N curated assembly v6.3 (NIST), for the reference-only and contig rows of analyses/vespa_variants.sh
  local a=https://nist-giab.s3.us-east-1.amazonaws.com/giab_tumor-normal/analysis/HG008/NIST_asm_dev/HG008N_v6.3
  fetch $a/HG008N_v6.3.fasta.gz $d/HG008N_v6.3/HG008N_v6.3.fasta.gz   # S3 publishes a multipart ETag only
  fetch $a/HG008N_v6.3.gaps.bed $d/HG008N_v6.3/HG008N_v6.3.gaps.bed
  # HG008-N verkko 2.2 haplotypes, the germline genome of the simulated tumor/normal pairs (analyses/ec_model/sim_ec)
  local k=$HG008_FTP/analysis/Verkko_assemblies_05162024/HG008_N_asm_hifiherrohic_verkko2.2_20250218/HG008N_verkko-assembly_20250218
  fetch $k.haplotype1.fasta.gz $d/verkko2.2/HG008N_verkko-assembly_20250218.haplotype1.fasta.gz 446b7d66fb7042c44e21d095c69fd8be
  fetch $k.haplotype2.fasta.gz $d/verkko2.2/HG008N_verkko-assembly_20250218.haplotype2.fasta.gz cf8524a5836168f0758cb8155889d034
}

# HG008-N-D: second normal of the same patient (BCM Revio), the dilutant of the purity mixtures (prepare/purity.sh)
hg008_nd() {
  local r=$HG008_FTP/BCM_Revio_20240313/HG008-N-D_PacBio-HiFi-Revio_20240313_68x_GRCh38-GIABv3.bam
  fetch $r     $INPUTS/hg008/HG008-N-D.bcm2024.bam     75a3eaef2c5dd9f40aa8bb3c4bfa845d
  fetch $r.bai $INPUTS/hg008/HG008-N-D.bcm2024.bam.bai 9602b4d0cdb898b7da2bc8c837cb0a78
}

colo829() {
  local d=$INPUTS/colo829
  fetch $PACBIO/COLO829/analysis/COLO829.GRCh38.bam           $d/COLO829.GRCh38.bam    ccbcffc443f6417d4aabe6c5eb944211
  fetch $PACBIO/COLO829/analysis/COLO829.GRCh38.bam.bai       $d/COLO829.GRCh38.bam.bai
  fetch $PACBIO/COLO829-BL/analysis/COLO829-BL.GRCh38.bam     $d/COLO829-BL.GRCh38.bam c7c234144688b45d781940e13069d817
  fetch $PACBIO/COLO829-BL/analysis/COLO829-BL.GRCh38.bam.bai $d/COLO829-BL.GRCh38.bam.bai
  # truth set of Valle-Inclan et al. 2022 on GRCh38; breakend pairs collapsed into symbolic records
  fetch $ZENODO/7515830/files/truthset_somaticSVs_COLO829_hg38lifted.vcf $d/truth/truthset_COLO829_hg38lifted.vcf 504e4ca4bd285706c261f93be1f33a95
  [[ $CHECK == 1 || -s $d/truth/truthset_COLO829_hg38lifted.symbolic.vcf ]] || \
    $PYTHON $PIPELINE/bnd_pairs_to_symbolic.py $d/truth/truthset_COLO829_hg38lifted.vcf -o $d/truth/truthset_COLO829_hg38lifted.symbolic.vcf
  # Qin et al. call sets of the same reads (minimap2 -s50): v0.2 raw callers and minisv, v4 SAVANA filtered by minisv
  local q=$d/published/qinli_v02 tar=$d/published/qinli_v02/COLO829_hifi1.tar.gz f md5
  fetch $ZENODO/17317401/files/COLO829_hifi1.tar.gz $tar 157240ad215b30b98e844424c11477d5
  if [[ $CHECK == 0 ]]; then
    while read -r f md5; do
      [[ -s $q/$f ]] || tar -xzf $tar -C $q --strip-components=1 COLO829_hifi1/$f
      echo "$md5  $q/$f" | md5sum -c --quiet - || { echo "md5 mismatch: $q/$f" >&2; exit 1; }
    done <<'QINLI'
severus/severus_somatic.vcf 186167c2ae1b3230af0e9299cc4adda1
savana/grch38_T_tag.classified.somatic.vcf 66743a626817549d40b51dfa083d1072
nanomonsv/grch38_tnpair.vcf 80e7498606b5c12a54c936b86d0875ee
sniffles2/grch38_snf_somatic.vcf ecee437d522d945889dca2632ca4d13d
minisv/msv_ltgs_COLO829_hifi1_somatic_generation5_filterasm.vcf f37e6d23e6022d624eccc9e33cc976b2
QINLI
    # minisv writes its own breakpoint format: converted to VCF
    [[ -s $q/minisv/minisv_generation5_filterasm.converted.vcf ]] || $PYTHON $PIPELINE/msv2vcf.py \
      $q/minisv/msv_ltgs_COLO829_hifi1_somatic_generation5_filterasm.vcf $q/minisv/minisv_generation5_filterasm.converted.vcf
  fi
  fetch $ZENODO/21852833/files/ensembl__COLO829_hifi1__savana_l+s_3_filtered.vcf \
        $d/published/qinli_v4/ensembl__COLO829_hifi1__savana_l+s_3_filtered.vcf b41c49dd80f54008d9a95eeb842b7a86
  # the Keskus et al. 2025 Severus 1.2 calls come from the CASTLE archive (target castle)
}

# CASTLE (Keskus et al. 2025): HCC1395 PacBio Revio BAMs; the SRA files of the other four pairs (prepare/castle.sh
# extracts and aligns them); the CASTLE call sets of every pair (ONT and Illumina votes of the consensus truth)
castle() {
  local p=https://downloads.pacbcloud.com/public/revio/2023Q2/HCC1395 d=$INPUTS/castle
  fetch $p/HCC1395/analysis/HCC1395.GRCh38.bam           $INPUTS/hcc1395/HCC1395.GRCh38.bam   # no md5 on record for the two BAMs
  fetch $p/HCC1395/analysis/HCC1395.GRCh38.bam.bai       $INPUTS/hcc1395/HCC1395.GRCh38.bam.bai       b74372ef6a6897c374f9ff091dac9657
  fetch $p/HCC1395-BL/analysis/HCC1395-BL.GRCh38.bam     $INPUTS/hcc1395/HCC1395-BL.GRCh38.bam
  fetch $p/HCC1395-BL/analysis/HCC1395-BL.GRCh38.bam.bai $INPUTS/hcc1395/HCC1395-BL.GRCh38.bam.bai    4625a9a3ca62ec40095d755b7f4ca364
  local pair sample srr md5
  while read -r pair sample srr md5; do
    fetch https://sra-pub-run-odp.s3.amazonaws.com/sra/$srr/$srr $d/$pair/$sample.sra $md5
    fetch "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc=$srr" $d/$pair/$sample.run.xml
  done <<'SRA'
hcc1937 tumor SRR28305185 c6b16ed3ce2a7b668e7e6cc8b4f312fe
hcc1937 normal SRR28305182 a73f3b771a4b5c4430373ea100a07f15
hcc1954 tumor SRR28305163 0529915cf68cd478edfd5c30d3d83625
hcc1954 normal SRR28305160 f7e99739a809d1d6b850418ecb8697bb
h2009 tumor SRR28305172 b1c189d77602db2ef9b90bf61b0f8556
h2009 normal SRR28305169 2c96abf73048a865ca364f1e0be6ffc6
h1437 tumor SRR28305179 de9cfeee9b3cfb809e2756c43dcded56
h1437 normal SRR28305175 272348a2cd324f2ea495299f212d1997
SRA
  local tar=$d/variant_calls_and_benchmarks.tar.gz
  fetch https://zenodo.org/api/records/14541057/files/variant_calls_and_benchmarks.tar.gz/content $tar 348e7bbca2606015f19976fbf69eaf32
  if [[ $CHECK == 0 ]]; then
    local S
    for S in HCC1395 HCC1937 HCC1954 H2009 H1437; do
      [[ -d $d/calls/$S ]] && continue
      mkdir -p $d/calls/$S
      tar -xzf $tar -C $d/calls/$S --strip-components=3 --wildcards "variant_calls_and_benchmarks/$S/$S/*.vcf"
    done
    # COLO829, Keskus et al. 2025 Severus 1.2 calls: the VAF >= 0.1 subset is the published call set scored in the paper
    local k=$INPUTS/colo829/published/keskus2025
    if [[ ! -s $k/severus_pb.vaf010.vcf.gz ]]; then
      mkdir -p $k
      tar -xzf $tar -C $k --strip-components=3 variant_calls_and_benchmarks/COLO829/original_vcfs/severus_pb.vcf.gz
      $BCFTOOLS view -i 'INFO/VAF >= 0.1' $k/severus_pb.vcf.gz -Oz -o $k/severus_pb.vaf010.vcf.gz
    fi
  fi
}

# HG002: GIAB v5.0q truth (dipcall of the Q100 assembly, SV and small-variant benchmark regions), for the per-read
# detection rate q of LOWPOWER (analyses/ec_model/hg002_q); its reads are streamed from PacBio by that script
hg002() {
  local v=$GIAB/release/AshkenazimTrio/HG002_NA24385_son/v5.0q d=$INPUTS/hg002/truth
  fetch $v/dipcall_output/GRCh38_HG2-T2TQ100-V1.1_dipcall-z2k.dip.vcf.gz     $d/GRCh38_HG2-T2TQ100-V1.1_dipcall-z2k.dip.vcf.gz     9a2ddc7af03fa89c6a356fd67fa31fef
  fetch $v/dipcall_output/GRCh38_HG2-T2TQ100-V1.1_dipcall-z2k.dip.vcf.gz.tbi $d/GRCh38_HG2-T2TQ100-V1.1_dipcall-z2k.dip.vcf.gz.tbi 5b40e6001eaab43e9065c520961f5b38
  fetch $v/HG002_GRCh38_v5.0q_stvar.benchmark.bed $d/HG002_GRCh38_v5.0q_stvar.benchmark.bed 55fc11c80ff376c0a8da99d0c69004f3
  fetch $v/HG002_GRCh38_v5.0q_smvar.benchmark.bed $d/HG002_GRCh38_v5.0q_smvar.benchmark.bed 3366858af85875cbb3c579412ffa4c56
}

for target in ${@:-tools refs hg008 hg008_nd colo829 castle hg002}; do
  log "inputs: $target"; $target
done
log "inputs: done"
