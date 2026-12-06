# COLO829: metastatic melanoma cell line (COLO829) and lymphoblastoid cell line of the same donor (COLO829-BL), PacBio
# Revio 2023Q2, PacBio alignments to GRCh38 (download.sh colo829). Reads aligned with the minimap2 default (-s200).
# Figure 3c (events no caller finds on this alignment), Supplementary COLO829 tables.
TUMOR=bam:$INPUTS/colo829/COLO829.GRCh38.bam
NORMAL=bam:$INPUTS/colo829/COLO829-BL.GRCh38.bam
REF_FASTA=$REFS/GRCh38_GIABv3.fasta.gz
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY"
TUMOR_HET_COV=6
NORMAL_HET_COV=6
VESPA_RUNS="default 3 4 5 8 10 15 20 25"
CALLER_RUNS="default 3 5 8 10 15 20 25"
EVAL=colo829
TRUTH=$INPUTS/colo829/truth/truthset_COLO829_hg38lifted.symbolic.vcf
# published call sets (README: where to get them); KESKUS-SEVERUS: Severus 1.2 calls with INFO/VAF >= 0.1
PUBLISHED="QINLI-SEVERUS $INPUTS/colo829/published/qinli_v02/severus/severus_somatic.vcf
QINLI-SAVANA $INPUTS/colo829/published/qinli_v02/savana/grch38_T_tag.classified.somatic.vcf
QINLI-NANOMONSV $INPUTS/colo829/published/qinli_v02/nanomonsv/grch38_tnpair.vcf
QINLI-SNIFFLES $INPUTS/colo829/published/qinli_v02/sniffles2/grch38_snf_somatic.vcf
QINLI-MINISV $INPUTS/colo829/published/qinli_v02/minisv/minisv_generation5_filterasm.converted.vcf
QLMSV-SAVANA $INPUTS/colo829/published/qinli_v4/ensembl__COLO829_hifi1__savana_l+s_3_filtered.vcf
KESKUS-SEVERUS $INPUTS/colo829/published/keskus2025/severus_pb.vaf010.vcf.gz"
