# HG008 with tumor and normal reduced together: tumor 9.9x (the tumor reads of hg008_rho12 without the second normal,
# prepare/subsample.sh hg008_t10), corrected with --het-cov 2; normal of pair hg008_n8 (8.5x: corrected reads,
# phasing, VESPA index), the tumor haplotagged against its phasing. At this depth the grid stops at s = 8.
# Supplementary Figure lowcov (HG008, bottom row).
source $PAIRS/hg008.sh
TUMOR=reads:$RESULTS/reads/hg008_t10
NORMAL=pair:hg008_n8
TUMOR_HET_COV=2
VESPA_RUNS="default 3 4 5 6 8"
CALLER_RUNS="default 3 4 5 6 8"
PUBLISHED=""
