# CASTLE HCC1395: breast cancer cell line HCC1395 and B-lymphoblastoid line HCC1395BL of the same donor (female),
# PacBio Revio 2023Q2, PacBio's alignments to GRCh38_no_alt (pbmm2), reads with primary alignment on chr1-22X aligned
# again with minimap2 -s50 (download.sh castle). Supplementary Section "CASTLE cell-line pairs";
# evaluated by analyses/castle/eval.sh.
TUMOR=bam:$INPUTS/hcc1395/HCC1395.GRCh38.bam
NORMAL=bam:$INPUTS/hcc1395/HCC1395-BL.GRCh38.bam
REF_FASTA=$REFS/GRCh38_GIABv3.fasta.gz
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"
MM2_OPTS=-s50
# tumor: NB model (phi 0.05, VAF 20 %, alpha of the normal, tumor coverage 59x); normal: 4
TUMOR_HET_COV=6
NORMAL_HET_COV=4
VESPA_RUNS=default
CALLER_RUNS=default
EVAL=none
# analyses/castle/eval.sh: sample name in the CASTLE release; scope = the regions removed from the SEQC2 truth set
CASTLE_SAMPLE=HCC1395
CASTLE_SCOPE=seqc2
