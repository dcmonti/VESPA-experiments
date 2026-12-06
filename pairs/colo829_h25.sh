# COLO829 with tumor and normal reduced together to 0.25 of their reads (prepare/subsample.sh colo829_h25_tumor and
# colo829_h25_normal, taken from the -s50 alignments of pair colo829_s50). Everything is redone on the reduced reads,
# aligned with -s50: error correction (--het-cov 2 for both samples, max(2, round(6 x 0.25))), phasing, VESPA index, SFS,
# calls. At this depth the grid stops at s = 10. Supplementary Figure lowcov (COLO829).
source $PAIRS/colo829_s200.sh
TUMOR=reads:$RESULTS/reads/colo829_h25_tumor
NORMAL=reads:$RESULTS/reads/colo829_h25_normal
MM2_OPTS=-s50
TUMOR_HET_COV=2
NORMAL_HET_COV=2
VESPA_RUNS="default 3 4 5 6 8 10"
CALLER_RUNS="default 3 4 5 6 8 10"
PUBLISHED=""
