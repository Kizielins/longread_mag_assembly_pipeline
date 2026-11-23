# Pipeline

This strain-focused pipeline assembles MAGs from long-read ONT metagenomic data.

Two coupled outputs from one assembly: **Track A** is the species-level MAG catalog (assembly through binning/refinement/QC/taxonomy); **Track B** is strain resolution ([Strainy](https://github.com/katerinakazantseva/strainy), opt-in via `run_strain_phasing`, works with whichever assembler Track A uses).

Pipeline accepts Dorado's fastq output (`samtools fastq` first if you only have BAM), make sure `medaka_model` matches the Dorado basecalling model you used.

## Pipeline architecture

The pipeline itself is a [Snakemake](https://snakemake.readthedocs.io/) workflow, run with `snakemake` directly:

```
workflow/
├── Snakefile           entry point: includes the rule files below, defines the final target
├── rules/
│   ├── common.smk       shared helpers (dynamic bin-list lookup, config parsing)
│   ├── basecalling.smk  optional Dorado basecalling (pod5_dir rows) -> demux -> per-barcode fastq
│   ├── qc.smk            NanoPlot + Chopper (length/quality filter) + hostile (host-read removal)
│   ├── assembly.smk      metaFlye | nanoMDBG | myloasm - picked via the `assemblers` config list
│   ├── strainphasing.smk Track B: Strainy strain phasing on the raw assembly graph - switch on via `run_strain_phasing`
│   ├── polishing.smk     single whole-assembly medaka polish
│   ├── binning.smk       read mapping -> coverage (jgi_summarize_bam_contig_depths), metabat2 + SemiBin2
│   │                     (+ optional COMEBin)
│   ├── refinement.smk    DAS_Tool
│   ├── binqc.smk         CheckM2 -> GUNC chimera filter (two-stage) + barrnap/tRNAscan-SE (MIMAG HQ)
│   └── taxonomy.smk      GTDB-Tk + final genome-summary table
└── scripts/              quality filtering, summary-table build
config/config.yaml        all pipeline parameters
```

## Installation instructions

```
mamba env create -f environment.yml            ## main env (flye, metabat2, medaka, DAS_Tool, SemiBin2, ...)
mamba env create -f environment.checkm2.yml    ## CheckM2, isolated due to a conflicting python pin
conda activate pipeline
```

## Database download

`download_databases.sh` fetches everything the pipeline needs in one pass: the
CheckM2 database, the GUNC database, the [GTDB-Tk](https://gtdb.ecogenomic.org/downloads)
reference package (pinned to **release226 / R226** for reproducibility), and
hostile's human host-reference index. Total size is 150+ GB, so make sure you
have the disk space before running it.

```
conda activate pipeline
bash download_databases.sh /path/to/checkm2/db /path/to/gunc/db /path/to/gtdbtk/db
```
Each path argument is optional (defaults live under `~/databases/`). The pipeline
reads all three paths straight from `config/config.yaml` (`checkm2_db`, `gunc_db`,
`gtdbtk_data_path`). Their defaults already match this script's own default locations, so a default-location download just
works; if you passed a custom path above, override the matching config key too
(directly in `config/config.yaml`, or `--config checkm2_db=... gunc_db=... gtdbtk_data_path=...`).

## Configuration

The `config/config.yaml` parameters are the pipeline's full set of run options (see the comments in
that file for exact defaults and units). Grouped by stage:

| Stage | Key options |
|---|---|
| Input/output | `samples_sheet`, `outdir`, `threads` |
| Basecalling (optional) | `dorado_bin`, `dorado_model`, `dorado_modified_bases`, `dorado_include_fail`, `dorado_barcode_kit`, `dorado_device` |
| QC | `skip_host_removal`, `host_index`, `chopper_min_quality`, `chopper_min_length` |
| Assembly | `assemblers` (`metaflye`\|`nanomdbg`\|`myloasm`, can be a list), `flye_*`, `myloasm_*` |
| Polishing | `medaka_model`, `skip_medaka` |
| Binning | `semibin_env`, `use_comebin` |
| Refinement | `dastool_score_threshold` |
| Bin QC | `checkm2_db`, `gunc_db`, `gtdbtk_data_path`, `gtdbtk_pplacer_cpus`, `min_completeness`, `max_contamination`, `mimag_min_completeness`, `mimag_max_contamination`, `mimag_min_trna` |
| Strain phasing | `run_strain_phasing` |
| Conda envs | `main_env`, `checkm2_env`, `comebin_env` |

## Basecalling (optional)

If your reads are already basecalled fastq, skip this — use a plain `fastq` row in the sample sheet
(see below). If you only have raw pod5 and want Dorado run as part of this pipeline, a `pod5_dir` row
instead runs `dorado_basecall_run` (needs a GPU and the `dorado` binary — set its path via `dorado_bin`)
through `dorado_demux` and per-barcode fastq extraction automatically.

`medaka_model` must match the Dorado basecalling model you actually used (`dorado_model`), or polishing
quality degrades silently with no error.

## Running the pipeline

```
conda activate pipeline
snakemake -s workflow/Snakefile --configfile config/config.yaml \
    --config samples_sheet=samples.tsv outdir=pipeline-out --cores 16
```

`samples.tsv` is a TSV with columns `sample`, `fastq`, `pod5_dir`, `barcode`. Each row sets **exactly
one** of `fastq` or `pod5_dir`:

```
sample	fastq	pod5_dir	barcode
sample1	reads/sample1.fastq.gz
sample2			/data/pod5_runs/run_A	barcode01
sample3			/data/pod5_runs/run_A	barcode02
```
`pod5_dir` rows must also set `barcode` (e.g. `barcode01`). Multiple samples can share the same
`pod5_dir` (they get demuxed from the same basecalling run, one `barcode` each).

To compare assemblers in one run, pass a list instead of the single-item default, e.g. `--config 'assemblers=["metaflye","nanomdbg","myloasm"]'`.

Add `--use-conda` to let Snakemake manage each rule's conda env itself (needed for CheckM2 to resolve correctly).
