# HG008 with the normal reduced to 17.8x (half of the HG008-N-P reads, prepare/subsample.sh hg008_n18), tumor of pair
# hg008 (79.8x, its corrected reads and alignments). Everything on the normal side is redone on the reduced normal:
# error correction (--het-cov 2), alignment, phasing, VESPA index; the tumor is haplotagged again against the new
# phasing and its SFS are computed against the new index. Figure 6, Supplementary Tables lowcov-grid, lowcov-germline-set,
# lowcov-lowpower.
source $PAIRS/hg008.sh
TUMOR=pair:hg008
NORMAL=reads:$RESULTS/reads/hg008_n18
NORMAL_HET_COV=2
VESPA_RUNS="default 3 5 8 10 15 20 25"
CALLER_RUNS="default 3 5 8 10 15 20 25"
PUBLISHED=""
