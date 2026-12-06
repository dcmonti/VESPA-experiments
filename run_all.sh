#!/usr/bin/env bash
# Every experiment of the paper, in dependency order. Each command skips what it finds on disk, so the script resumes
# after a failure; a single block can be run on its own by copying its lines.
#
# Usage: bash run_all.sh [BLOCK...]      BLOCK: download hg008 purity lowcov colo829 castle analyses runtime (no argument: all)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
cd $HERE

download() { bash download.sh; }

# HG008: the main pair (Figures 2-3, Supplementary Tables of the caller comparison)
hg008() { bash run_pair.sh hg008; }

# HG008 purity: tumor reads diluted with HG008-N-D, normal of pair hg008 (Figure 4)
purity() {
  bash prepare/purity.sh
  for p in hg008_rho50 hg008_rho25 hg008_rho12; do bash run_pair.sh $p; done
}

# HG008 low coverage: reduced normal (tumor of pair hg008), then reduced tumor and normal (Figure 6)
lowcov() {
  bash prepare/subsample.sh hg008_n18 hg008_n8 hg008_t40 hg008_t10
  bash run_pair.sh hg008_n18
  bash run_pair.sh hg008_n8
  bash run_pair.sh hg008_t40n18
  bash run_pair.sh hg008_t10n8
}

# COLO829: default alignment, -s50 alignment (the paper's), then both samples reduced
colo829() {
  bash run_pair.sh colo829_s200
  bash run_pair.sh colo829_s50
  bash prepare/subsample.sh colo829_h50_tumor colo829_h50_normal colo829_h25_tumor colo829_h25_normal
  bash run_pair.sh colo829_h50
  bash run_pair.sh colo829_h25
}

# CASTLE: five cell-line pairs, scored against the leave-one-out consensus (Table castle)
castle() {
  for p in hcc1937 hcc1954 h2009 h1437; do bash prepare/castle.sh $p; done
  for p in hcc1395 hcc1937 hcc1954 h2009 h1437; do bash run_pair.sh castle_$p; done
  bash analyses/castle/eval.sh
}

# VESPA-only experiments and the measurements on the call sets (need the blocks above)
analyses() {
  bash analyses/vespa_variants.sh all
  bash analyses/vaf.sh
  bash analyses/ec_model/depth_dispersion/run.sh
  bash analyses/ec_model/sim_ec/run_all.sh
  bash analyses/ec_model/hg002_q/run_autosomes.sh
}

# running times: the default call of every caller timed again, one at a time; run it with nothing else on the machine
runtime() { bash analyses/runtime.sh; }

for block in ${@:-download hg008 purity lowcov colo829 castle analyses runtime}; do
  echo "== $block"; $block
done
