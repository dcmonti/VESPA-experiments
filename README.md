# VESPA experiments

Scripts that produce the call sets and the evaluations of the VESPA paper.
VESPA is at https://github.com/dcmonti/VESPA; every experiment uses the release v1.0.2 and hifiasm v1.0.2-somatic
(https://github.com/ldenti/hifiasm), both as the static binaries of their GitHub releases.

## Requirements

- Linux x86-64; bash, coreutils (`md5sum`, `timeout`), GNU `tar`, `flock` (util-linux), `git`, `wget` or `curl`.
- GNU `time` (`/usr/bin/time`), needed only by `analyses/runtime.sh`.
- About 300 GB of memory for the VESPA calls on the SFS computed against GRCh38 alone (`analyses/vespa_variants.sh
  cascade index`, run under an address-space cap, `REF_CAP_GB`); about 80 GB for everything else (peak: the VESPA index
  of GRCh38).
- conda or mamba: one environment per file in `envs/` (`mamba env create -p $ENVS/<name> -f envs/<name>.yml`); the
  pairs need `sv_somatic`, `savana138`, `nanomonsv090`, `sniffles281`, `minda`; the analyses also `svviz2`, `simhifi`, `meryl`, `wakhan050` (CASTLE).
- Singularity (or Apptainer), for DeepVariant 1.9.0 (phasing of the normal) and the SRA toolkit (CASTLE reads).

## Setup

1. `config.sh` is the only file to edit: `DATA` (inputs), `RESULTS` (outputs), `ENVS` (conda environments),
   `THREADS`. Every one of them can also be set in the environment.
2. `bash download.sh` downloads the tools and every input, published call sets included, and checks their md5
   (`bash download.sh tools refs hg008` for a subset).

## Running

`bash run_all.sh` runs everything in dependency order; `bash run_all.sh hg008 colo829` runs some of its blocks.
One tumor/normal pair: `bash run_pair.sh <pair>` (`pairs/<pair>.sh`, fields in `pairs/README.md`).
Every step skips what it finds on disk, so the same command resumes after a failure.

## Layout

- `run_pair.sh` + `pipeline/`: the chain on one pair: reads, error correction (hifiasm), alignment (minimap2),
  phasing and haplotagging of the normal, VESPA index and SFS, calls of VESPA, Severus, SAVANA, nanomonsv and
  Sniffles2 over the grid of thresholds, evaluation (Minda and truvari; best F1 of each caller over its grid).
- `pairs/`: one file per tumor/normal pair.
- `prepare/`: inputs that are not a download: purity mixtures (`purity.sh`), reduced coverage (`subsample.sh`), CASTLE
  reads from SRA (`castle.sh`).
- `analyses/`: experiments on the outputs of the pairs (below).
- `download.sh`, `config.sh`, `envs/`, `data/` (the centromere and telomere BED, which has no public source).

## Experiments

| paper | pairs / script | output |
|---|---|---|
| HG008, comparison of the callers | `hg008` | `$RESULTS/hg008/eval/{clonal,clonal_and_subclonal}/` |
| COLO829, comparison of the callers, minimap2 default and `-s50` | `colo829_s200`, `colo829_s50` | `$RESULTS/colo829_s*/eval/all/` |
| tumor purity | `prepare/purity.sh`; `hg008_rho50`, `hg008_rho25`, `hg008_rho12` | `$RESULTS/hg008_rho*/eval/` |
| reduced normal coverage | `prepare/subsample.sh`; `hg008_n18`, `hg008_n8` | `$RESULTS/hg008_n*/eval/` |
| reduced tumor and normal coverage | `hg008_t40n18`, `hg008_t10n8`, `colo829_h50`, `colo829_h25` | `$RESULTS/<pair>/eval/` |
| CASTLE cell lines, leave-one-out consensus | `prepare/castle.sh`; `castle_*`; `analyses/castle/eval.sh` | `$RESULTS/castle_eval/` |
| germline cascade, breakpoint stages, lost breakpoints | `analyses/vespa_variants.sh cascade bp lost` | `$RESULTS/vespa_variants/` |
| effect of each germline filter | `analyses/vespa_variants.sh filters` | `$RESULTS/vespa_variants/filters/` |
| homopolymer compression and SFS length limit | `analyses/vespa_variants.sh hpclen` | `$RESULTS/vespa_variants/hpclen/` |
| germline set and content of the index at reduced normal coverage | `analyses/vespa_variants.sh germline_set index` | `$RESULTS/vespa_variants/` |
| VAF of truth events and false positives (low-VAF panels, VAF classes) | `analyses/vaf.sh` | `$RESULTS/vaf/` |
| running times | `analyses/runtime.sh` (alone on the machine) | `$RESULTS/runtime/` |
| error correction on simulated tumor/normal pairs | `analyses/ec_model/sim_ec/run_all.sh` | `$RESULTS/sim_ec/` |
| over-dispersion of the read depth of the normal | `analyses/ec_model/depth_dispersion/run.sh` | `$RESULTS/depth_dispersion/` |
| HG002, per-read detection rate q of LOWPOWER | `analyses/ec_model/hg002_q/run_autosomes.sh` | `$RESULTS/hg002_q/` |

Tables are written as TSV; the header of each script states its inputs, steps and outputs.

## License

MIT, see [LICENSE](LICENSE).
