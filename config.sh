# Paths and tools of every experiment: the only file to edit.
# Every script sources it; all variables are exported, so the Python scripts read them too.
set -a

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PIPELINE=$REPO/pipeline       # the steps shared by every tumor/normal pair
PAIRS=$REPO/pairs             # one file per tumor/normal pair

# Inputs (download.sh writes them here) and results (one directory per pair and per analysis).
DATA=${DATA:-}                # EDIT: root folder of the inputs (or export DATA before running)
[[ -n $DATA ]] || { echo "config.sh: set DATA (root folder of the inputs)" >&2; exit 1; }
REFS=$DATA/refs               # GRCh38-GIABv3, centromere/telomere BED, tandem-repeat BED
INPUTS=$DATA/inputs           # reads, truth sets and published call sets of each dataset
RESULTS=${RESULTS:-$DATA/experiments}

# Our tools: static builds of the GitHub releases
VESPA=$DATA/tools/vespa/v1.0.2/vespa_linux_x86-64                      # VESPA v1.0.2, md5 74f7b1a8517ffa1fdeb758cdf95af8e5
HIFIASM=$DATA/tools/hifiasm/v1.0.2-somatic/hifiasm_linux_x86-64        # hifiasm v1.0.2-somatic, md5 ecd2d231d036de46e2f26d657d64d1a3

# Conda environments (envs/), created with `mamba env create -p $ENVS/<name> -f envs/<name>.yml`; default: the envs
# folder of the active conda installation
ENVS=${ENVS:-${CONDA_EXE:+$(dirname "$(dirname "$CONDA_EXE")")/envs}}
[[ -n $ENVS ]] || { echo "config.sh: set ENVS (folder of the conda environments of envs/)" >&2; exit 1; }
SV_BIN=$ENVS/sv_somatic/bin   # samtools 1.23.1, bcftools, tabix, bgzip, minimap2 2.30, whatshap 2.8, truvari 5.4.0,
                              # Severus 1.7, python with pysam, pyvcf3, numpy, scipy, matplotlib
PYTHON=$SV_BIN/python
SAMTOOLS=$SV_BIN/samtools
BCFTOOLS=$SV_BIN/bcftools
TABIX=$SV_BIN/tabix
BGZIP=$SV_BIN/bgzip
MINIMAP2=$SV_BIN/minimap2
WHATSHAP=$SV_BIN/whatshap
TRUVARI=$SV_BIN/truvari
SEVERUS=$SV_BIN/severus                         # 1.7
SAVANA=$ENVS/savana138/bin/savana               # 1.3.8
NANOMONSV=$ENVS/nanomonsv090/bin/nanomonsv      # 0.9.0
SNIFFLES=$ENVS/sniffles281/bin/sniffles         # 2.8.1
MINDA=$DATA/tools/minda/minda.py                # KolmogorovLab/minda, commit 6e13ee5
MINDA_PYTHON=$ENVS/minda/bin/python
SVVIZ2=$ENVS/svviz2/bin/svviz2
WAKHAN=$ENVS/wakhan050/bin/wakhan               # 0.5.0, LOH regions of the CASTLE normals (analyses/castle/eval.sh)
MERYL=$ENVS/meryl/bin/meryl                     # 1.4.1, k-mer QV of the unitigs (analyses/vespa_variants.sh)
# DeepVariant, for the phasing of the normal (not needed by a pair that gives a phased VCF)
DEEPVARIANT=docker://google/deepvariant:1.9.0
SINGULARITY=${SINGULARITY:-singularity}      # apptainer on Apptainer-only systems
# SRA toolkit, for the CASTLE reads (prepare/castle.sh)
SRA_TOOLS=docker://ncbi/sra-tools:3.2.1

# samtools, bcftools, tabix, bgzip, minimap2 (sv_somatic) and bedtools (minda) for the tools that call them by name
# (Severus, truvari, Minda through pybedtools)
PATH=$SV_BIN:$ENVS/minda/bin:$PATH
# GNU time, for the time and memory of each step (analyses/runtime.sh needs it; elsewhere the steps run untimed without it)
GNU_TIME=${GNU_TIME:-/usr/bin/time}

# Resources
THREADS=${THREADS:-48}        # threads of one step
IO_THREADS=${IO_THREADS:-$(( THREADS < 16 ? THREADS : 16 ))}   # samtools sort (4 GB each)/index/merge, haplotag transfer
PARALLEL=${PARALLEL:-8}       # call sets evaluated at a time

set +a

# gtime [-v] [-o FILE] CMD...: GNU time when installed, otherwise CMD alone
gtime() {
  if [[ -x $GNU_TIME ]]; then "$GNU_TIME" "$@"; return; fi
  while [[ ${1:-} == -* ]]; do [[ $1 == -o ]] && shift; shift; done
  "$@"
}
