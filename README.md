# Pipeline

This strain-focused pipeline assembles MAGs from long-read ONT metagenomic data.

Two coupled outputs from one assembly: **Track A** is the species-level MAG catalog (assembly through binning/refinement/QC/taxonomy); **Track B** is strain resolution ([Strainy](https://github.com/katerinakazantseva/strainy), opt-in via `run_strain_phasing`, works with whichever assembler Track A uses).

Optionally, for reads basecalled with Dorado modified-base models, Track A's bins can be refined with DNA methylation patterns ([Nanomotif](https://github.com/MicrobialDarkMatter/nanomotif) + EpiRefine, opt-in via `run_methylation`).

Pipeline accepts Dorado's fastq output (`samtools fastq` first if you only have BAM), make sure `medaka_model` matches the Dorado basecalling model you used.

## Pipeline architecture

![Pipeline overview](docs/pipeline_overview.svg)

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
│   ├── taxonomy.smk      GTDB-Tk + final genome-summary table
│   └── methylation.smk   optional: modkit -> Nanomotif -> EpiRefine bin refinement, then the same
│                         Bin QC/taxonomy on the refined bins - switch on via `run_methylation`
└── scripts/              quality filtering, summary-table build, before/after methylation comparison
config/config.yaml        all pipeline parameters
```

## Installation instructions

```
mamba env create -f environment.yml            ## main env (flye, metabat2, medaka, DAS_Tool, SemiBin2, ...)
mamba env create -f environment.checkm2.yml    ## CheckM2, isolated due to a conflicting python pin
conda activate pipeline
```

With `--use-conda`, Snakemake builds the per-rule environments itself, including
`environment.comebin.yml` (only with `use_comebin`) and `environment.methylation.yml`
(modkit, Nanomotif and EpiRefine; only with `run_methylation`).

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

| Stage                  | Key options                                                                                                                                                                        |
| ---------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Input/output           | `samples_sheet`, `outdir`, `threads`                                                                                                                                               |
| Basecalling (optional) | `dorado_bin`, `dorado_model`, `dorado_modified_bases`, `dorado_include_fail`, `dorado_barcode_kit`, `dorado_device`                                                                |
| QC                     | `skip_host_removal`, `host_index`, `chopper_min_quality`, `chopper_min_length`                                                                                                     |
| Assembly               | `assemblers` (`metaflye`\|`nanomdbg`\|`myloasm`, can be a list), `flye_*`, `myloasm_*`                                                                                             |
| Polishing              | `medaka_model`, `skip_medaka`                                                                                                                                                      |
| Binning                | `semibin_env`, `use_comebin`                                                                                                                                                       |
| Refinement             | `dastool_score_threshold`                                                                                                                                                          |
| Bin QC                 | `checkm2_db`, `gunc_db`, `gtdbtk_data_path`, `gtdbtk_pplacer_cpus`, `min_completeness`, `max_contamination`, `mimag_min_completeness`, `mimag_max_contamination`, `mimag_min_trna` |
| Strain phasing         | `run_strain_phasing`                                                                                                                                                               |
| Methylation (optional) | `run_methylation`, `methylation_threads`, `modkit_filter_threshold`, `epirefine_workers`, `final_bin_sets`                                                                         |
| Conda envs             | `main_env`, `checkm2_env`, `comebin_env`, `methylation_env`                                                                                                                        |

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
sample2		/data/pod5_runs/run_A	barcode01
sample3		/data/pod5_runs/run_A	barcode02
```

`pod5_dir` rows must also set `barcode` (e.g. `barcode01`). Multiple samples can share the same
`pod5_dir` (they get demuxed from the same basecalling run, one `barcode` each).

To compare assemblers in one run, pass a list instead of the single-item default, e.g. `--config 'assemblers=["metaflye","nanomdbg","myloasm"]'`.

Add `--use-conda` to let Snakemake manage each rule's conda env itself (needed for CheckM2 to resolve correctly).

Each stage also has its own target, so the pipeline can be run step by step:
`basecalling`, `qc`, `assembly`, `polishing`, `binning`, `refinement`, `binqc`, `taxonomy`,
`methylation` (with `run_methylation`) and `strainphasing` (with `run_strain_phasing`). Put the target
**before** `--config`, because `--config` takes every following argument as a config value:

```
snakemake -s workflow/Snakefile --configfile config/config.yaml --use-conda --cores 16 binqc \
    --config samples_sheet=samples.tsv
```

## Methylation-aware bin refinement (optional)

ONT reads carry DNA methylation calls (6mA, 5mC, 4mC) when Dorado is run with modified-base models.
Contigs of one genome share its methylation motifs, so these signals can find contigs that DAS_Tool put
in the wrong bin. This stage uses them to refine the DAS_Tool bins and runs the same quality checks on
the result, so both bin sets can be compared.

**Requirements:**

- `pod5_dir` samples basecalled with `dorado_modified_bases`, e.g.
  `"dna_r10.4.1_e8.2_400bps_sup@v5.2.0_4mC_5mC@v1,dna_r10.4.1_e8.2_400bps_sup@v5.2.0_6mA@v1"`
  (full model names; see `dorado models list`). Plain-`fastq` samples have no methylation tags and are
  skipped with a warning.
- `run_methylation: true`.

**Steps** (per sample and assembler, after DAS_Tool and Bin QC):

1. `map_reads_to_assembly` maps the post-QC reads taken from the Dorado BAM, keeping the MM/ML tags,
   so one BAM serves both binning and methylation.
2. `modkit pileup` builds per-position methylation calls. Calls below `modkit_filter_threshold`
   (default 0.7) are dropped.
3. `nanomotif motif_discovery` finds methylated motifs per DAS_Tool bin.
4. `epirefine` keeps, removes or moves contigs and adds unbinned contigs based on their methylation
   profiles.
5. The refined bins go through the same CheckM2, GUNC, quality filter and barrnap/tRNAscan-SE steps
   as the original bins, and a per-bin before/after table is written.

**Which bin set gets taxonomy and a summary:** `final_bin_sets` takes `original` (DAS_Tool bins),
`methylation` (EpiRefine bins) or both, e.g. `--config 'final_bin_sets=["original","methylation"]'`.
Each selected set gets GTDB-Tk and its own genome-summary table. Samples without methylation data
always get `original`.

```
snakemake -s workflow/Snakefile --configfile config/config.yaml --use-conda --cores 16 methylation \
    --config samples_sheet=samples.tsv run_methylation=true
```

## Output

Everything is written under `outdir`:

```
00-QC/{sample}/                     NanoPlot reports, filtered reads
01-LongAssemblies/{sample}/{assembler}/
02-Polishing/{sample}/{assembler}/  medaka-polished assembly
03-LongBins/{sample}/{assembler}/   read mapping, per-binner bins, DAS_Tool refined bins
04-BinQC/{sample}/{assembler}/      CheckM2, GUNC, rRNA/tRNA, passed_bins.list
05-GTDBTK/{sample}/{assembler}/     GTDB-Tk classification
06-StrainPhasing/                   Strainy (run_strain_phasing)
07-Methylation/                     methylation stage (run_methylation):
  {sample}/{assembler}/pileup/        modkit bedMethyl
  {sample}/{assembler}/nanomotif/     bin-motifs.tsv
  {sample}/{assembler}/epirefine/     contig decisions, new contig-to-bin table
  {sample}/{assembler}/refined-bins/  methylation-refined bin FASTAs
  {sample}/{assembler}/BinQC/         Bin QC of the refined bins
  {sample}/{assembler}/gtdbtk/        GTDB-Tk of the refined bins ("methylation" in final_bin_sets)
  {sample}/methylation_comparison.tsv before/after quality per bin
Final-bins/{sample}/{assembler}/              final MAGs (DAS_Tool set)
Final-bins-methylation/{sample}/{assembler}/  final MAGs (methylation set)
{sample}.{assembler}.pipeline.ont.genome.summary     per-MAG table (DAS_Tool set)
{sample}.{assembler}.methylation.ont.genome.summary  per-MAG table (methylation set)
```
