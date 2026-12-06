# HG008: pancreatic ductal adenocarcinoma cell line (HG008-T) and pancreatic tissue of the same patient (HG008-N-P),
# PacBio Revio, NIST alignments to GRCh38-GIABv3 (download.sh hg008). Figure 3, Supplementary HG008 tables.
TUMOR=bam:$INPUTS/hg008/HG008-T.jan2024.bam
NORMAL=bam:$INPUTS/hg008/HG008-N-P.jan2024.bam
REF_FASTA=$REFS/GRCh38_GIABv3.fasta.gz
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"
TUMOR_HET_COV=6
NORMAL_HET_COV=4
VESPA_RUNS="default 3 4 5 8 10 15 20 25"
CALLER_RUNS="default 3 5 8 10 15 20 25"
EVAL=hg008
TRUTH=$INPUTS/hg008/truth/GRCh38_HG008-T-V0.5_somatic-stvar_ALL.draftbenchmark.vcf
REGIONS="clonal clonal_and_subclonal"
# GIAB Minda-ensemble HiFi call sets (download.sh hg008)
PUBLISHED="PUBLISHED-SEVERUS $INPUTS/hg008/published/severus_hifi_vaf.vcf
PUBLISHED-SAVANA $INPUTS/hg008/published/savana_hifi_vaf.vcf
PUBLISHED-NANOMONSV $INPUTS/hg008/published/nanomonsv_hifi_vaf.vcf
PUBLISHED-SNIFFLES $INPUTS/hg008/published/sniffles_hifi_vaf.vcf"
