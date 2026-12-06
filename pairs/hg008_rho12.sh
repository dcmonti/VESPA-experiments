# HG008 at tumor read fraction rho = 0.125: the tumor reads mixed with those of a second normal of the same patient
# (HG008-N-D) at a total depth of 79x (prepare/purity.sh rho12); matched normal = the HG008 normal of pair hg008
# (corrected reads, phasing, VESPA index), the mixture haplotagged against its phasing. The mixture is corrected as
# the tumor with --het-cov 2 (6 at rho = 1, scaled with rho, never below 2). Figure 4, Supplementary Tables purity-grid.
source $PAIRS/hg008.sh
TUMOR=reads:$RESULTS/reads/hg008_rho12
NORMAL=pair:hg008
TUMOR_HET_COV=2
VESPA_RUNS="default 3 4 5 6 8 10 15"
CALLER_RUNS="default 3 4 5 6 8 10 15"
PUBLISHED=""
