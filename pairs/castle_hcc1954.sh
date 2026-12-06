# CASTLE HCC1954: breast cancer cell line HCC1954 and B-lymphoblastoid line HCC1954BL of the same donor
# (female), PacBio Revio runs of the CASTLE panel in the SRA (tumor SRR28305163, normal SRR28305160).
# Reads selected by prepare/castle.sh hcc1954: alignment with minimap2 -s50 on the whole GRCh38-GIABv3, reads with
# primary alignment on chr1-22X. Supplementary Section "CASTLE cell-line pairs"; evaluated by analyses/castle/eval.sh.
TUMOR=reads:$RESULTS/castle_reads/hcc1954/tumor
NORMAL=reads:$RESULTS/castle_reads/hcc1954/normal
REF_FASTA=$REFS/GRCh38_GIABv3.fasta.gz
CHROMS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX"
MM2_OPTS=-s50
# tumor: NB model (phi 0.05, VAF 20 %, alpha of the normal outside tandem repeats, tumor coverage), recomputed by
# prepare/castle.sh into $RESULTS/castle_reads/hcc1954/ec_thresholds.tsv; normal: 4
TUMOR_HET_COV=7
NORMAL_HET_COV=4
VESPA_RUNS=default
CALLER_RUNS=default
EVAL=none
# prepare/castle.sh: SRA runs
TUMOR_SRR=SRR28305163
NORMAL_SRR=SRR28305160
# analyses/castle/eval.sh: sample name in the CASTLE release; scope = normal-LOH regions from the phased normal
CASTLE_SAMPLE=HCC1954
CASTLE_SCOPE=loh
