# tf-perturbseq

A collection of reproducible sequencing analysis pipelines (Perturb-seq, bulk ATAC/ChIP/RNA-seq, sc-multiome, TF database utilities and related tools).

## Overview

This repository contains a set of analysis pipelines and helper scripts used for transcription factor (TF) analysis and perturb-seq projects. Each pipeline is organized in its own folder and includes data, pipeline runner(s), logs, notebooks, and scripts.

## Repository layout

- `archs4-census/` — ARCHS4 reanalysis of public hPSC perturbation RNA-seq: sample curation, counts (H5 or kallisto reprocessing), DESeq2, and GSEA across the approved comparisons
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

## Contact

Repository owner: Denis Torre