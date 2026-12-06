# Tumor/normal pairs

One file per pair, sourced by `run_pair.sh` after `config.sh`. Fields:

| field | meaning |
|---|---|
| `TUMOR`, `NORMAL` | where the reads come from: `bam:PATH` (reads extracted from an aligned BAM, primary alignment on a chromosome of `CHROMS`), `reads:DIR` (FASTQ per chromosome, `DIR/<chrom>.fq.gz`, written by a `prepare/` script), `pair:X` (the side of pair X, not recomputed), `realign:X` (the reads of X aligned again with `MM2_OPTS`) |
| `REF_FASTA` | whole reference (bgzipped, indexed): the VESPA index holds all of it |
| `CHROMS` | chromosomes the reads are corrected, aligned and called on |
| `MM2_OPTS` | extra minimap2 options (`-s50`), empty by default |
| `TUMOR_HET_COV`, `NORMAL_HET_COV` | hifiasm `--het-cov` of each sample (Supplementary Section "Somatic variant preserving error correction") |
| `PHASED_VCF` | phased small variants of the normal; empty (default) = DeepVariant + whatshap phase on the normal |
| `CALLERS` | default `vespa severus savana nanomonsv sniffles2` |
| `CALL_THREADS` | threads of each call; default 16 (the callers of one run go in parallel) |
| `VESPA_RUNS`, `CALLER_RUNS` | `default` and the thresholds s of the grid |
| `EVAL` | `hg008` (V0.5 truth, benchmark regions), `colo829` (whole genome) or `none` (evaluated elsewhere, e.g. CASTLE) |
| `TRUTH`, `REGIONS` | truth VCF; HG008 region sets (`clonal clonal_and_subclonal`) |
| `PUBLISHED` | published call sets scored with the others, one `NAME PATH` per line, skipped when not on disk |
| `TUMOR_SRR`, `NORMAL_SRR` | CASTLE pairs: SRA runs of the two samples, for reference (`download.sh castle` fetches them as `$INPUTS/castle/<pair>/{tumor,normal}.sra`) |
| `CASTLE_SAMPLE`, `CASTLE_SCOPE` | CASTLE pairs: sample name in the CASTLE release, and the regions scored (`loh`: outside the LOH regions of the normal; `seqc2`: those of the SEQC2 truth set, HCC1395) (`analyses/castle/eval.sh`) |

`reads:DIR` inputs are written by `prepare/`: `$RESULTS/reads/<set>/` (`purity.sh`, `subsample.sh`),
`$RESULTS/castle_reads/<pair>/{tumor,normal}/` (`castle.sh`).
