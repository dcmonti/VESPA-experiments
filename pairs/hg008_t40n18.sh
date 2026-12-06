# HG008 with tumor and normal reduced together: tumor 39.6x (the tumor reads of hg008_rho50 without the second normal,
# prepare/subsample.sh hg008_t40), corrected with --het-cov 3; normal of pair hg008_n18 (17.8x: corrected reads,
# phasing, VESPA index), the tumor haplotagged against its phasing. Supplementary Figure lowcov (HG008, middle row).
source $PAIRS/hg008.sh
TUMOR=reads:$RESULTS/reads/hg008_t40
NORMAL=pair:hg008_n18
TUMOR_HET_COV=3
VESPA_RUNS="default 3 4 5 6 8 10 15"
CALLER_RUNS="default 3 4 5 6 8 10 15"
PUBLISHED=""
