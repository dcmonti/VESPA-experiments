# COLO829, the reads of colo829_s200 aligned again with minimap2 -s50, which keeps supplementary alignments down to
# about 50 bp; tags, phasing, index and SFS of colo829_s200. Figure 3, Supplementary COLO829 tables.
source $PAIRS/colo829_s200.sh
TUMOR=realign:colo829_s200
NORMAL=realign:colo829_s200
MM2_OPTS=-s50
