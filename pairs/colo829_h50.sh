# COLO829 with tumor and normal reduced together to 0.5 of their reads (prepare/subsample.sh colo829_h50_tumor and
# colo829_h50_normal, taken from the -s50 alignments of pair colo829_s50). Everything is redone on the reduced reads,
# aligned with -s50: error correction (--het-cov 3 for both samples, max(2, round(6 x 0.5))), phasing, VESPA index, SFS,
# calls. Supplementary Figure lowcov (COLO829).
source $PAIRS/colo829_s200.sh
TUMOR=reads:$RESULTS/reads/colo829_h50_tumor
NORMAL=reads:$RESULTS/reads/colo829_h50_normal
MM2_OPTS=-s50
TUMOR_HET_COV=3
NORMAL_HET_COV=3
VESPA_RUNS="default 3 4 5 6 8 10 15"
CALLER_RUNS="default 3 4 5 6 8 10 15"
PUBLISHED=""
