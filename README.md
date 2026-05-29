# tf-perturbseq

A collection of reproducible sequencing analysis pipelines (Perturb-seq, bulk ATAC/ChIP/RNA-seq, sc-multiome, TF database utilities and related tools).

## Overview

This repository contains a set of analysis pipelines and helper scripts used for transcription factor (TF) analysis and perturb-seq projects. Each pipeline is organized in its own folder and includes data, pipeline runner(s), logs, notebooks, and scripts.

## Repository layout

- `bulk-atacseq/` — bulk ATAC-seq pipeline, notebooks, and R/Python scripts
- `bulk-chipseq/` — bulk ChIP-seq pipeline and helpers
- `bulk-rnaseq/` — bulk RNA-seq pipeline and supporting scripts
- `hotspot-modules/` — hotspot modules pipeline
- `perturbseq-regression/` — perturb-seq regression analyses and pipeline
- `sc-multiome/` — single-cell multiome (ArchR) pipelines and scripts
- `tf-database/` — TF database generation utilities and schema
- `tf-gene-mapping/` — TF-to-gene mapping utilities
- `data/` or per-pipeline `data/` — example or processed datasets (kept per pipeline)

Each pipeline directory typically contains the following substructure:

- `pipeline/` — main pipeline runner (e.g. `pipeline-<name>.py`), config files, and logs
- `scripts/` — helper scripts (R and Python)
- `notebooks/` — analysis notebooks (R / Jupyter)
- `logs/` — run logs and reports

## Quick start

1. Clone the repository:

```bash
git clone https://github.com/denis-torre/tf-perturbseq.git
cd tf-perturbseq
```

2. Create an environment (recommended: conda) and install needed packages for the pipeline you intend to run. Pipelines include Python and R components; install R packages used by the R scripts/notebooks as needed.

3. Inspect a pipeline's help/usage before running. For example:

```bash
python3 bulk-atacseq/pipeline/pipeline-bulk-atacseq.py --help
```

4. Run the pipeline with appropriate input paths and parameters. Each pipeline script exposes arguments (see `--help`) and writes outputs to the pipeline `logs/` and `data/` folders.

## Conventions & notes

- R coding and pipeline conventions used in this repo: dataframes end with `_dataframe`, use `data.table::fread`/`fwrite` with `sep='\t'`, load packages with `suppressPackageStartupMessages(require(...))`, and structure pipeline steps as self-contained functions accepting `infiles` and `outfile`.
- Notebooks are provided for exploratory analysis and plotting; pipelines are intended for reproducible end-to-end processing.
- Avoid `setwd()` in scripts; use absolute or parameter-driven paths.

## Contributing

If you want to add or update a pipeline: create a feature branch, include clear instructions to reproduce runs, and add or update notebooks demonstrating expected outputs.

## Contact

Repository owner: Denis Torre

If you'd like, I can: add usage examples for a specific pipeline, generate a `requirements.txt`/`environment.yml`, or add README badges. Which would you like next?
