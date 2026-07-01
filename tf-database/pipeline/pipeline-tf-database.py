#################################################################
#################################################################
############### TF-PerturbSeq database ################
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

#############################################
########## 1. Load libraries
#############################################
##### 1. Python modules #####
from ruffus import *
import ruffus.cmdline as cmdline
import sys
import os
import json
import glob
import shlex
import pandas as pd
import numpy as np
# from rpy2.robjects import r, pandas2ri
# pandas2ri.activate()

##### 2. LSF #####
# 2.1 Import
sys.path.append('/home/torred1/pipelines/support')
import job_scheduler as lsf

# 2.2 Default parameters
r_source = 'pipeline/scripts/tf-database.R'
py_source = 'pipeline/scripts/TfDatabase.py'
q = 'cpu'
W = '00:30'
GB = 5
n = 1
mkdir_val = True

# Set RUN_LOCAL=1 to force all jobs to run on this machine instead of LSF.
# Usage: RUN_LOCAL=1 python pipeline/pipeline-tf-database.py --jobs 4 -v 5
_LOCAL = os.environ.get('RUN_LOCAL', '0') == '1'

# 2.3 Wrappers
# CMD
def run_job(cmd_str, outfile, W=W, GB=GB, n=n, q=q, **kwargs):
	print(f'  -> {outfile}')
	if _LOCAL: kwargs['run_locally'] = True
	lsf.run_job(cmd_str, outfile, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

# R
def run_r_job(func_name, func_input, outfile, W=W, GB=GB, n=n, q=q, **kwargs):
	print(f'  R:{func_name} -> {outfile}')
	if _LOCAL: kwargs['run_locally'] = True
	lsf.run_r_job(func_name, func_input, outfile, r_source=r_source, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

# Py
def run_py_job(func_name, func_input, outfile, W=W, GB=GB, n=n, q=q, **kwargs):
	print(f'  Py:{func_name} -> {outfile}')
	if _LOCAL: kwargs['run_locally'] = True
	lsf.run_py_job(func_name, func_input, outfile, py_source=py_source, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

##### 3. Custom script imports #####
# 3.1 Python
#sys.path.append('pipeline/scripts')
#import TfDatabase as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
# Source paths (from tf-gene-mapping pipeline output)
gene_table_src        = 'data/tf-gene-mapping/s01-tss_definition.dir/07-gene_tables/ESC_DE-gene_table.tsv'
gene_tss_table_src    = 'data/tf-gene-mapping/s01-tss_definition.dir/07-gene_tables/ESC_DE-gene_tss_table.tsv'
atac_peak_table_src        = 'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv'
atac_peak_counts_src       = 'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_counts.tsv'
atac_tss_links_src         = 'data/tf-gene-mapping/s04-atac_gene_links.dir/01-atac_tss_links/ESC_DE-atac_tss_links.tsv'
dataset_table_src          = 'data/tf-gene-mapping/s03-tf_binding.dir/05-dataset_table/TF_binding-merged-dataset_table.tsv'
tf_peaks_src               = 'data/tf-gene-mapping/archive/08-merged_chip_peaks/TF_binding-merged_peaks.tsv.gz'
atac_tf_overlaps_src       = 'data/tf-gene-mapping/archive/08-merged_chip_peaks/TF_binding-merged_atac_tf_overlaps.tsv.gz'
tf_gene_binding_scores_src = 'data/tf-gene-mapping/s06-enrichment.dir/02-tf_gene_scores/TF_binding-tf_gene_binding_scores.tsv'
# mfuzz + hotspot only — GMT files are processed separately (too large to bind_rows)
enrichment_src        = sorted(
	glob.glob('data/tf-gene-mapping/s06-enrichment.dir/03-enrichment/mfuzz/*-tf_module_enrichment.tsv') +
	glob.glob('data/tf-gene-mapping/s06-enrichment.dir/03-enrichment/hotspot_perturbseq/*-tf_module_enrichment.tsv')
)
gmt_enrichment_src    = sorted(glob.glob('data/tf-gene-mapping/s06-enrichment.dir/03-enrichment/gmt/*-tf_module_enrichment.tsv'))
# Per-dataset counterpart of enrichment_src — same mfuzz + hotspot scope, GMT excluded
dataset_enrichment_src = sorted(
	glob.glob('data/tf-gene-mapping/s06-enrichment.dir/03-enrichment/mfuzz/*-tf_dataset_module_enrichment.tsv') +
	glob.glob('data/tf-gene-mapping/s06-enrichment.dir/03-enrichment/hotspot_perturbseq/*-tf_dataset_module_enrichment.tsv')
)
multiome_atac_links_src = 'data/tf-gene-mapping/s04-atac_gene_links.dir/05-multiome_atac_links/ESC_DE-multiome_atac_links.tsv'
multiome_links_src      = 'data/tf-gene-mapping/s04-atac_gene_links.dir/03-multiome_links/ESC_DE-multiome_links.tsv'
active_guide_classifications_src = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/s01-active_guides.dir/active_guide_classifications.tsv'
active_guides_src     = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/s01-active_guides.dir/DE-active_guides.csv'
es_active_guides_src  = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/s01-active_guides.dir/ES-active_guides.csv'
de_coefs_src          = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/rawdata/regression_v2/DE_coefs.hdf'
hgnc_src              = 'data/tf-database/rawdata/hgnc/hgnc_complete_set.txt'
de_adj_ps_src         = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/rawdata/regression_v2/DE_adj_ps.hdf'
hotspot_modules_src   = 'data/hotspot-modules/s03-selected_modules.dir/DE/DE-hotspot_modules.tsv'
mfuzz_k7_src          = 'data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/var0.3/ESC_DE-gene_clustering_data_var0.3_k7.tsv'
go_obo_src            = 'data/tf-database/rawdata/gene_ontology/go.obo'
gene2go_src           = 'data/tf-database/rawdata/gene_info/gene2go.gz'
gene2ensembl_src      = 'data/tf-database/rawdata/gene_info/gene2ensembl.gz'
bulk_expression_src   = 'data/bulk-rnaseq/s03-expression.dir/ESC_DE-merged_expression.tsv'
gsea_src              = sorted(glob.glob('data/perturbseq-regression/s03-gsea.dir/03-results/DE/*.tsv'))
mfuzz_gprofiler_src   = 'data/bulk-rnaseq/s05-gene_clustering.dir/4-gprofiler/var0.3/ESC_DE-gene_clustering_data_var0.3_k7_gprofiler.tsv'
hotspot_sub_gp_src    = 'data/hotspot-modules/s04-pathway_enrichment.dir/01-gprofiler/DE/DE-gprofiler_submodule.tsv'
hotspot_super_gp_src  = 'data/hotspot-modules/s04-pathway_enrichment.dir/01-gprofiler/DE/DE-gprofiler_supermodule.tsv'
ptm_links_src         = sorted(glob.glob('data/bulk-atacseq/s10-ptm_chipseq.dir/3-ptm_links/*-ptm_links.tsv.gz'))
bulk_peak_gene_corr_src = 'data/bulk-atacseq/s09-bulk_peak_gene_correlation.dir/ESC_DE-bulk_peak_gene_correlation.qs'

# External absolute paths (edit here if cluster paths change)
gtf_src           = '/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112.gtf'
generif_src       = '/data1/huangfud/torred1/genome-indices/human/hg38/generif.tsv'
hs_z_matrix_src   = 'data/hotspot-modules/rawdata/DE_active_hs_z_matrix.parquet'
# active_guides_src, de_coefs_src, de_adj_ps_src are also absolute — defined above

# Processed output (tf-database)
dataset_table_out     = 'data/tf-database/s03-tf_binding.dir/TF_binding-merged-dataset_table.tsv'
processed_gene_table  = 'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv'
module_table_out         = 'data/tf-database/s07-gene_modules.dir/ESC_DE-module_table.tsv'
gene_module_table_out    = 'data/tf-database/s07-gene_modules.dir/ESC_DE-gene_module_table.tsv'
module_descriptions_out  = 'data/tf-database/s15-module_summary.dir/ESC_DE-module_descriptions.tsv'

# All processed tables fed into the SQLite builder (order matches unpack in TfDatabase.py)
db_infiles = [
	'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv',
	'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_tss_table.tsv',
	'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_table.tsv',
	'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_counts.tsv',
	'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_tss_links.tsv',
	'data/tf-database/s02-atac_tables.dir/ESC_DE-multiome_atac_overlaps.tsv',
	'data/tf-database/s03-tf_binding.dir/TF_binding-merged-dataset_table.tsv',
	'data/tf-database/s03-tf_binding.dir/TF_binding-dataset_gene_table.tsv',
	'data/tf-database/s03-tf_binding.dir/TF_binding-merged_peaks.tsv.gz',
	'data/tf-database/s03-tf_binding.dir/TF_binding-merged_atac_tf_overlaps.tsv.gz',
	'data/tf-database/s06-tf_gene_links.dir/TF_binding-tf_gene_binding_scores.tsv',
	'data/tf-database/s08-tf_module_enrichment.dir/TF_binding-tf_module_enrichment.tsv',
	'data/tf-database/s08-tf_module_enrichment.dir/TF_binding-tf_dataset_module_enrichment.tsv',
	'data/tf-database/s08-tf_module_enrichment.dir/TF_binding-gmt_enrichment.tsv',
	'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv',
	'data/tf-database/s09-perturbseq_de.dir/DE-de_results.tsv.gz',
	'data/tf-database/s07-gene_modules.dir/ESC_DE-module_table.tsv',
	'data/tf-database/s07-gene_modules.dir/ESC_DE-gene_module_table.tsv',
	'data/tf-database/s10-gene_ontology.dir/go_term_table.tsv',
	'data/tf-database/s10-gene_ontology.dir/go_module_enrichment.tsv',
	'data/tf-database/s10-gene_ontology.dir/go_gene_table.tsv.gz',
	'data/tf-database/s11-gsea.dir/gsea_grna_table.tsv.gz',
	'data/tf-database/s11-gsea.dir/gsea_tf_table.tsv',
	'data/tf-database/s12-bulk_expression.dir/ESC_DE-bulk_expression.tsv.gz',
	'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv',
	'data/tf-database/s13-gene_publication.dir/gene_publication_count.tsv',
	'data/tf-database/s14-gene_coexpression.dir/DE-gene_coexpression.tsv.gz',
	'data/tf-database/s15-module_summary.dir/ESC_DE-module_descriptions.tsv',
	'data/tf-database/s16-ptm_chipseq.dir/ESC_DE-ptm_dataset_table.tsv',
	'data/tf-database/s16-ptm_chipseq.dir/ESC_DE-ptm_atac_links.tsv.gz',
	'data/tf-database/s17-peak_gene_correlation.dir/ESC_DE-peak_gene_correlation.tsv.gz',
]

#######################################################
#######################################################
########## S1. Gene tables
#######################################################
#######################################################

#############################################
########## 1. Gene table
#############################################

# Table: gene_table
# Fields: gene_id (PK), gene_name, gene_biotype, chr, chrom_start, chrom_end, description,
#         Other_designations, Summary, in_perturbation_library, primary_gene
# Purpose: Master gene reference. Merges the upstream ESC/DE expression gene list
#   with GTF coordinates and NCBI annotations. Flags perturbation-library membership
#   (resolving gRNA names via HGNC synonyms) and appends stub rows for perturbed
#   genes absent from the expression data. Elects one primary row per gene_name by
#   mean TPM then biotype rank.

@files([gene_table_src,
		gtf_src,
		'data/tf-database/rawdata/gene_info/gene2ensembl.gz',
		'data/tf-database/rawdata/gene_info/gene_info.gz',
		'data/tf-database/rawdata/gene_info/gene_summary.gz',
		de_coefs_src,
		hgnc_src,
		bulk_expression_src],
	   'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv')

def prepareGeneTable(infiles, outfile):

	# Run
	run_r_job('prepare_gene_table', infiles, outfile, W='00:10', GB=15, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Gene TSS table
#############################################

# Table: gene_tss_table
# Fields: tss_id (PK), gene_id (FK→gene_table), chr, tss_position, strand, promoter_source
# Purpose: Pass-through of upstream TSS definitions. One row per TSS per gene;
#   promoter_source records whether the TSS was called from CAGE, ATAC, or proActiv/Salmon.

@follows(prepareGeneTable)
@files([gene_tss_table_src, processed_gene_table],
	   'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_tss_table.tsv')

def prepareGeneTssTable(infiles, outfile):

	# Run
	run_r_job('prepare_gene_tss_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Gene synonym table
#############################################

# Table: gene_synonym
# Fields: synonym, gene_id (FK→gene_table), synonym_type (alias_symbol | prev_symbol)
# Purpose: HGNC alias and previous symbols for all genes in gene_table. Used by
#   downstream name-resolution steps to map non-canonical TF names to Ensembl IDs.

@follows(prepareGeneTable)
@files([hgnc_src,
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv'],
	   'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv')

def prepareGeneSynonymTable(infiles, outfile):

	# Run
	run_r_job('prepare_gene_synonym_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. ATAC tables
#######################################################
#######################################################

#############################################
########## 1. ATAC peak table
#############################################

# Table: atac_peak_table
# Fields: atac_peak_id (PK), chr, chrom_start, chrom_end, atac_peak_name
# Purpose: Pass-through of ATAC-seq consensus peak coordinates for ESC/DE.

@files(atac_peak_table_src,
	   'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_table.tsv')

def prepareAtacPeakTable(infile, outfile):

	# Run
	run_r_job('prepare_atac_peak_table', infile, outfile, W='00:05', GB=2, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. ATAC peak counts
#############################################

# Table: atac_peak_counts
# Fields: atac_peak_id (FK→atac_peak_table), sample_name, normalized_count, zscore
# Purpose: Pass-through of per-sample normalized ATAC accessibility and z-scores
#   for each consensus peak across ESC/DE samples.

@files(atac_peak_counts_src,
	   'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_counts.tsv')

def prepareAtacPeakCounts(infile, outfile):

	# Run
	run_r_job('prepare_atac_peak_counts', infile, outfile, W='00:15', GB=15, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Multiome-ATAC peak overlaps
#############################################

# Table: multiome_atac_overlaps
# Fields: atac_peak_id (FK→atac_peak_table), gene_id (FK→gene_table),
#         cell_type, link_type, distance_to_tss
# Purpose: Links consensus ATAC peaks to genes using the pre-filtered
#   multiome→ATAC assignments from tf-gene-mapping s04 (≥50% multiome peak
#   coverage, best hit per peak). Joins with peak-gene links to resolve gene FKs.

@follows(prepareGeneTable)
@files([multiome_atac_links_src, multiome_links_src, processed_gene_table],
	   'data/tf-database/s02-atac_tables.dir/ESC_DE-multiome_atac_overlaps.tsv')

def prepareMultiomeAtacOverlaps(infiles, outfile):

	# Run
	run_r_job('prepare_multiome_atac_overlaps', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S3. TF binding tables
#######################################################
#######################################################

#############################################
########## 1. TF dataset table
#############################################

# Table: tf_dataset_table
# Fields: dataset_id (PK), dataset, tf_gene_name, cell_type, cell_type_group, extra, source
# Purpose: Pass-through of merged TF ChIP-seq/CUT&RUN dataset metadata.
#   TF-to-gene mapping is handled exclusively by tf_dataset_gene_table.

@files([dataset_table_src], dataset_table_out)

def prepareTfDatasetTable(infiles, outfile):

	# Run
	run_r_job('prepare_tf_dataset_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. TF dataset gene table
#############################################

# Table: tf_dataset_gene_table
# Fields: dataset_id (FK→tf_dataset_table), gene_id (FK→gene_table), gene_name, match_type
# Purpose: Authoritative many-to-many TF dataset → gene mapping. A 6-step resolver
#   handles non-standard names: exact match → case-insensitive → synonym →
#   heterodimer (::) → dash range/fusion → underscore compound parts. One dataset
#   can map to multiple genes (e.g. heterodimers). Also writes a name-mapping
#   report TSV flagging non-standard names resolved or still missing.

@follows(prepareTfDatasetTable, prepareGeneSynonymTable, prepareGeneTable)
@files([dataset_table_out, processed_gene_table,
		'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv'],
	   'data/tf-database/s03-tf_binding.dir/TF_binding-dataset_gene_table.tsv')

def prepareTfDatasetGeneTable(infiles, outfile):

	# Run
	run_r_job('prepare_tf_dataset_gene_table', infiles, outfile, W='00:15', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. TF peaks
#############################################

# Table: tf_peaks
# Fields: peak_id (PK), chr, chrom_start, chrom_end, tf_peak_name, strand, source,
#         dataset_id (FK→tf_dataset_table)
# Purpose: Symlink. Merged TF ChIP-seq/CUT&RUN peak coordinates with dataset FK.

@files(tf_peaks_src,
	   'data/tf-database/s03-tf_binding.dir/TF_binding-merged_peaks.tsv.gz')

def linkTfPeaks(infile, outfile):

	# Symlink
	run_job(f'ln -sf "$(realpath {shlex.quote(infile)})" {shlex.quote(outfile)}', outfile, run_locally=True)

#############################################
########## 4. ATAC-TF overlaps
#############################################

# Table: atac_tf_overlaps
# Fields: overlap_id (PK), peak_id (FK→tf_peaks), atac_peak_id (FK→atac_peak_table),
#         overlap_bp
# Purpose: Symlink. Pairwise intersections between TF binding peaks and ATAC
#   consensus peaks, with overlap length in bp.

@files(atac_tf_overlaps_src,
	   'data/tf-database/s03-tf_binding.dir/TF_binding-merged_atac_tf_overlaps.tsv.gz')

def linkAtacTfOverlaps(infile, outfile):

	# Symlink
	run_job(f'ln -sf "$(realpath {shlex.quote(infile)})" {shlex.quote(outfile)}', outfile, run_locally=True)

#######################################################
#######################################################
########## S4. ATAC-TSS links
#######################################################
#######################################################

#############################################
########## 1. ATAC-TSS links with FKs
#############################################

# Table: atac_tss_links
# Fields: atac_peak_id (FK→atac_peak_table), tss_id (FK→gene_tss_table),
#         gene_id (FK→gene_table), distance_bp
# Purpose: Distance-based links between ATAC consensus peaks and gene TSSes.
#   Passes through the tf-gene-mapping ATAC-TSS links with integer gene_id FK
#   substituted for ENSG IDs. Central hub for ATAC-centric TF-gene linkage.

@follows(prepareGeneTssTable, prepareAtacPeakTable, prepareGeneTable)
@files([atac_tss_links_src,
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_tss_table.tsv',
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv'],
	   'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_tss_links.tsv')

def prepareAtacTssLinks(infiles, outfile):

	# Run
	run_r_job('prepare_atac_tss_links', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S6. TF-gene binding scores
#######################################################
#######################################################

#############################################
########## 1. TF-gene binding scores with FKs
#############################################

# Table: tf_gene_binding_scores
# Fields: dataset_id (FK→tf_dataset_table), gene_id (FK→gene_table),
#         binding_score_A, binding_score_B, binding_score_C, binding_score_D
# Purpose: Per-(TF-dataset, gene) binding scores pre-computed by tf-gene-mapping
#   using the ATAC-centric chain (ChIP peaks → ATAC peaks → genes via distance).
#   Four score variants (A–D) differ in distance-decay lambda and multiome multiplier.
#   Adds dataset_id and gene_id FKs; (source, tf_gene_name) joins fan out to all
#   matching datasets.

@follows(prepareTfDatasetTable, prepareGeneTable, prepareGeneSynonymTable)
@files([tf_gene_binding_scores_src,
		dataset_table_out,
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv',
		'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv'],
	   'data/tf-database/s06-tf_gene_links.dir/TF_binding-tf_gene_binding_scores.tsv')

def prepareTfGeneBindingScores(infiles, outfile):

	# Run
	run_r_job('prepare_tf_gene_binding_scores', infiles, outfile, W='00:30', GB=30, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S7. Gene module table
#######################################################
#######################################################

#############################################
########## 1. Gene module table
#############################################

# Tables: module_table + gene_module_table
# module_table fields: module_id (PK), module_name, source, size
# gene_module_table fields: gene_id (FK→gene_table, nullable), gene_name,
#   module_id (FK→module_table)
# Purpose: Gene co-expression module assignments from hotspot (super/submodule) and
#   mfuzz k7 clustering. module_table has one row per unique module; gene_module_table
#   maps each gene (with synonym/Ensembl-ID fallback) to its module(s).

@follows(prepareGeneTable, prepareGeneSynonymTable)
@files([hotspot_modules_src, mfuzz_k7_src, processed_gene_table,
		'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv'],
	   [module_table_out, gene_module_table_out])

def prepareGeneModuleTable(infiles, outfiles):

	# Run
	run_r_job('prepare_gene_module_table', infiles, outfiles[0], W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S8. TF module enrichment
#######################################################
#######################################################

#############################################
########## 1. Merged enrichment table
#############################################

# Table: tf_module_enrichment
# Fields: gene_set_collection, tf_gene_name, gene_set, module_id (FK→module_table),
#         n_overlap, n_tf_targets, n_module_genes, n_total, pval_fisher, odds_ratio,
#         chisq_stat, pval_chisq, padj_fisher
# Purpose: Enrichment of TF target gene sets in mfuzz k7 and hotspot PerturbSeq
#   co-expression modules. Stacks enrichment files and adds module_id FK. TF identity
#   is stored as tf_gene_name (enrichment is at TF level, not per dataset).

@follows(prepareGeneModuleTable)
@files(enrichment_src + [module_table_out],
	   'data/tf-database/s08-tf_module_enrichment.dir/TF_binding-tf_module_enrichment.tsv')

def prepareTfModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('prepare_tf_module_enrichment', infiles, outfile, W='00:30', GB=20, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Merged enrichment table, per-dataset
#############################################

# Table: tf_dataset_module_enrichment
# Fields: gene_set_collection, dataset, dataset_id (FK→tf_dataset_table, nullable),
#         tf_gene_name, gene_set, module_id (FK→module_table, nullable), n_overlap,
#         n_dataset_targets, n_module_genes, n_total, pval_fisher, odds_ratio,
#         chisq_stat, pval_chisq, padj_fisher
# Purpose: Same enrichment analysis as tf_module_enrichment, but computed per individual
#   ChIP-seq dataset instead of pooled across all datasets for a TF — side-by-side with
#   the pooled table, not a replacement. dataset_id resolved via (dataset, source) lookup
#   against tf_dataset_table.

@follows(prepareGeneModuleTable, prepareTfDatasetTable)
@files(dataset_enrichment_src + [dataset_table_out, module_table_out],
	   'data/tf-database/s08-tf_module_enrichment.dir/TF_binding-tf_dataset_module_enrichment.tsv')

def prepareTfDatasetModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('prepare_tf_dataset_module_enrichment', infiles, outfile, W='00:45', GB=30, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. GMT enrichment (chunked, filtered)
#############################################

# Table: gmt_enrichment
# Fields: gene_set_collection, tf_gene_name, gene_id (FK→gene_table, nullable), gene_set,
#         n_overlap, n_tf_targets, n_module_genes, n_total, pval_fisher, odds_ratio,
#         chisq_stat, pval_chisq, padj_fisher
# Purpose: Enrichment of TF target gene sets in GMT collections (MSigDB hallmarks,
#   KEGG, etc.). Files are processed one at a time and filtered to padj_fisher < 0.05.
#   gene_id FK resolved via direct gene_name match then HGNC synonym fallback.

@follows(prepareGeneTable, prepareGeneSynonymTable)
@files(gmt_enrichment_src + [
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv',
		'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv'],
	   'data/tf-database/s08-tf_module_enrichment.dir/TF_binding-gmt_enrichment.tsv')

def prepareGmtEnrichment(infiles, outfile):

	# Run — large files (up to 12GB each), processed one at a time; GB=100 needed
	run_r_job('prepare_gmt_enrichment', infiles, outfile, W='02:00', GB=100, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S9. PerturbSeq DE results
##################################################
##################################################

#############################################
########## 1. gRNA table
#############################################

# Table: grna_table
# Fields: grna_id (PK), gene_name, gene_id (FK→gene_table, nullable), active (BOOLEAN)
# Purpose: All classified gRNA IDs with their target gene name, gene FK, and DE-active flag.

@follows(prepareGeneTable)
@files([active_guide_classifications_src, active_guides_src, es_active_guides_src, processed_gene_table],
	   'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv')

def prepareGrnaTable(infiles, outfile):

	# Run
	run_r_job('prepare_grna_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. DE results
#############################################

# Table: de_results
# Fields: grna_id (FK→grna_table), gene_id (FK→gene_table), coef, padj
# Purpose: PerturbSeq differential expression results. One row per active gRNA ×
#   detected gene pair with regression coefficient and adjusted p-value. Gene names
#   from the HDF matrix are resolved to gene_id FKs; unmatched rows are dropped.

@follows(prepareGrnaTable, prepareGeneTable)
@files([de_coefs_src, de_adj_ps_src,
		'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv',
		processed_gene_table],
	   'data/tf-database/s09-perturbseq_de.dir/DE-de_results.tsv.gz')

def prepareDeResults(infiles, outfile):

	# Run
	run_r_job('prepare_de_results', infiles, outfile, W='00:30', GB=20, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S10. Gene ontology terms
##################################################
##################################################

#############################################
########## 1. GO term table
#############################################

# Table: go_term_table
# Fields: go_id (PK), go_name, namespace (biological_process | molecular_function |
#         cellular_component), definition, is_obsolete
# Purpose: GO term reference table parsed from go.obo. Covers all three GO namespaces.

@files(go_obo_src,
	   'data/tf-database/s10-gene_ontology.dir/go_term_table.tsv')

def prepareGoTermTable(infile, outfile):

	# Run
	run_r_job('prepare_go_term_table', infile, outfile, W='00:05', GB=2, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. GO module enrichment table
#############################################

# Table: go_module_enrichment
# Fields: module_id (FK→module_table), source, term_id,
#         go_id (FK→go_term_table, nullable), term_name, p_value, term_size,
#         query_size, intersection_size, term_precision, recall
# Purpose: gProfiler GO/pathway enrichment results for mfuzz k7 and hotspot
#   co-expression modules. go_id populated only for GO-source terms.
@follows(prepareGoTermTable, prepareGeneModuleTable)
@files([mfuzz_gprofiler_src, hotspot_sub_gp_src, hotspot_super_gp_src, module_table_out,
		'data/tf-database/s10-gene_ontology.dir/go_term_table.tsv'],
	   'data/tf-database/s10-gene_ontology.dir/go_module_enrichment.tsv')

def prepareGoModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('prepare_go_module_enrichment', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. GO gene table
#############################################

# Table: go_gene_table
# Fields: gene_id (FK→gene_table), go_id (FK→go_term_table), evidence, qualifier
# Purpose: Gene-to-GO-term associations from NCBI gene2go, filtered to genes and
#   GO terms present in the database (via gene2ensembl for Entrez→Ensembl mapping).
@follows(prepareGeneTable, prepareGoTermTable)
@files([gene2go_src, gene2ensembl_src, processed_gene_table,
		'data/tf-database/s10-gene_ontology.dir/go_term_table.tsv'],
	   'data/tf-database/s10-gene_ontology.dir/go_gene_table.tsv.gz')

def prepareGoGeneTable(infiles, outfile):

	# Run
	run_r_job('prepare_go_gene_table', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S11. GSEA results
##################################################
##################################################

#############################################
########## 1. GSEA gRNA-level table
#############################################

# Table: gsea_grna_table
# Fields: grna_id (FK→grna_table), gene_set_collection, gene_set, module_collection,
#         module, module_id (FK→module_table, nullable), go_id (FK→go_term_table, nullable),
#         NES, pval, padj, size
# Purpose: GSEA results per gRNA across all gene set collections. Filtered to active
#   gRNAs; module_collection/module (+ resolved module_id) annotated for co-expression
#   sets; go_id for GO sets.
@follows(prepareGrnaTable, prepareGoTermTable, prepareGoGeneTable, prepareGeneModuleTable)
@files(gsea_src + [
		'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv',
		'data/tf-database/s10-gene_ontology.dir/go_term_table.tsv',
		module_table_out],
	   'data/tf-database/s11-gsea.dir/gsea_grna_table.tsv.gz')

def prepareGseaGrnaTable(infiles, outfile):

	# Run
	run_r_job('prepare_gsea_grna_table', infiles, outfile, W='00:15', GB=20, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. GSEA TF-level table
#############################################

# Table: gsea_tf_table
# Fields: gene_name, gene_id (FK→gene_table, nullable), gene_set_collection, gene_set,
#         module_collection, module, module_id (FK→module_table, nullable),
#         go_id (FK→go_term_table, nullable), direction, n_grnas, mean_NES, min_padj
# Purpose: TF-level GSEA summary aggregated from gRNA-level results. Filtered to
#   ≥2 gRNAs per TF, padj < 0.05, |NES| > 1.5; up/down direction from sign of mean NES.
@follows(prepareGseaGrnaTable, prepareGeneTable, prepareGrnaTable)
@files(['data/tf-database/s11-gsea.dir/gsea_grna_table.tsv.gz', processed_gene_table,
		'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv'],
	   'data/tf-database/s11-gsea.dir/gsea_tf_table.tsv')

def prepareGseaTfTable(infiles, outfile):

	# Run
	run_r_job('prepare_gsea_tf_table', infiles, outfile, W='00:10', GB=10, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S12. Bulk expression
##################################################
##################################################

#############################################
########## 1. Bulk expression table
#############################################

# Table: bulk_expression
# Fields: gene_id (FK→gene_table), sample_name, counts, tpm
# Purpose: Pass-through of bulk RNA-seq expression values (raw counts + TPM)
#   for ESC/DE samples.
@follows(prepareGeneTable)
@files([bulk_expression_src, processed_gene_table],
	   'data/tf-database/s12-bulk_expression.dir/ESC_DE-bulk_expression.tsv.gz')

def prepareBulkExpression(infiles, outfile):

	# Run
	run_r_job('prepare_bulk_expression', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S13. Gene publication count
##################################################
##################################################

#############################################
########## 1. Gene publication count
#############################################

# Table: gene_publication_count
# Fields: gene_id (FK→gene_table), publication_count
# Purpose: Per-gene PubMed literature depth from GeneRIF. Symbols are resolved to
#   Ensembl IDs via direct gene_name match then HGNC synonym fallback; (gene_id, pmid)
#   pairs are deduplicated before counting to avoid inflation from synonym overlap.

@follows(prepareGeneTable, prepareGeneSynonymTable)
@files([generif_src,
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv',
		'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv'],
	   'data/tf-database/s13-gene_publication.dir/gene_publication_count.tsv')

def prepareGenePublicationCount(infiles, outfile):

	# Run
	run_r_job('prepare_gene_publication_count', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S14. Gene co-expression
##################################################
##################################################

#############################################
########## 1. Gene co-expression table
#############################################

# Table: gene_coexpression
# Fields: gene_id_1 (FK→gene_table), gene_id_2 (FK→gene_table), z_score
# Purpose: Pairwise Hotspot gene-gene co-expression z-scores for DE cells. Upper
#   triangle only (gene_id_1 < gene_id_2 by row order); z-scores are symmetric so
#   the pair (gene_id_2, gene_id_1) carries the same value. Gene symbols are resolved
#   to Ensembl IDs via direct gene_name match then HGNC synonym fallback.

@follows(prepareGeneTable, prepareGeneSynonymTable)
@files([hs_z_matrix_src,
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv',
		'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv'],
	   'data/tf-database/s14-gene_coexpression.dir/DE-gene_coexpression.tsv.gz')

def prepareGeneCoexpression(infiles, outfile):

	# Run — large dense matrix (~55M output rows); needs substantial memory
	run_r_job('prepare_gene_coexpression', infiles, outfile, W='01:00', GB=30, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
##################################################
########## S15. Module summary
##################################################
##################################################

#############################################
########## 1. Module summary table
#############################################

# Table: module_summary (not loaded into SQLite — LLM input)
# Fields: module_id, module_name, source, size, top_pub_genes, top_tfs_binding,
#   top_tfs_activating, top_tfs_repressing, enriched_terms
# Purpose: One row per module with aggregated human-readable fields to feed an LLM
#   for generating natural-language module descriptions. Top 5 genes by publication
#   count; top 5 TFs by ChIP binding OR (padj_fisher < 0.05); top 5 activating TFs
#   (GSEA direction=down, ranked by NES ascending) and repressing TFs (direction=up,
#   ranked by NES descending); non-redundant pathway terms (p < 0.05, intersection ≥ 5,
#   term_size ≤ 500; top 3 per source, capped at 15 per module).

@follows(prepareGeneModuleTable, prepareGoModuleEnrichment,
		 prepareTfModuleEnrichment, prepareGenePublicationCount,
		 prepareGeneTable, prepareGseaTfTable)
@files([
	'data/tf-database/s07-gene_modules.dir/ESC_DE-module_table.tsv',
	'data/tf-database/s07-gene_modules.dir/ESC_DE-gene_module_table.tsv',
	'data/tf-database/s10-gene_ontology.dir/go_module_enrichment.tsv',
	'data/tf-database/s08-tf_module_enrichment.dir/TF_binding-tf_module_enrichment.tsv',
	'data/tf-database/s13-gene_publication.dir/gene_publication_count.tsv',
	'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv',
	'data/tf-database/s11-gsea.dir/gsea_tf_table.tsv',
],
	   'data/tf-database/s15-module_summary.dir/ESC_DE-module_summary.tsv')

def prepareModuleSummaryTable(infiles, outfile):

	# Run
	run_py_job('prepare_module_summary', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Module descriptions (LLM)
#############################################

# Table: module_description
# Fields: module_id (PK, FK→module_table), title, standard, extended
# Purpose: LLM-generated human-readable descriptions for each module. For each row
#   of the module summary table, sends a structured prompt to claude-haiku and parses
#   the TITLE / STANDARD / EXTENDED response into three text fields.

@follows(prepareModuleSummaryTable)
@files(['data/tf-database/s15-module_summary.dir/ESC_DE-module_summary.tsv',
		'pipeline/scripts/module-summary-prompt.txt'],
	   module_descriptions_out)

def generateModuleDescriptions(infiles, outfile):

	# Run
	run_py_job('generate_module_descriptions', infiles, outfile, W='00:30', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

'''

python /home/torred1/pipelines/tf-perturbseq/tf-database/pipeline/scripts/upload_module_descriptions.py \
  --descriptions data/tf-database/s15-module_summary.dir/ESC_DE-module_descriptions.tsv \
  --db /home/torred1/pipelines/tf-perturbseq/data/tf-database/sqlite.dir/tf-perturbseq.db \
  --commit

python /home/torred1/pipelines/tf-perturbseq/tf-database/pipeline/scripts/upload_module_descriptions.py \
  --descriptions data/tf-database/s15-module_summary.dir/ESC_DE-module_descriptions.tsv \
  --db /data1/huangfud/torred1/sandbox/sandbox008-hotspot_network/pipeline/webapp/db/tf-perturbseq.db \
  --commit

'''
##################################################
##################################################
##################################################
########## S16. Histone PTM ChIP-seq tables
##################################################
##################################################

#############################################
########## 1. PTM dataset table
#############################################

# Table: ptm_dataset_table
# Fields: ptm_dataset_id (PK), dataset, source, ptm_name, cell_type, timepoint
# Purpose: Reference table for histone PTM ChIP-seq datasets. One row per
#   unique (source, dataset) combination from the bulk-atacseq PTM overlap
#   pipeline. ptm_name is parsed from the dataset string (e.g. H3K27ac);
#   cell_type is populated for huangfu data (DE); timepoint for pauklim data (0h–72h).

@files(ptm_links_src,
	   'data/tf-database/s16-ptm_chipseq.dir/ESC_DE-ptm_dataset_table.tsv')

def preparePtmDatasetTable(infiles, outfile):

	# Run
	run_r_job('prepare_ptm_dataset_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. PTM-ATAC linkage table
#############################################

# Table: ptm_atac_links
# Fields: ptm_dataset_id (FK→ptm_dataset_table), atac_peak_id (FK→atac_peak_table)
# Purpose: Many-to-many links between histone PTM ChIP-seq datasets and consensus
#   ATAC-seq peaks. Derived from the data-driven overlap threshold applied upstream
#   in bulk-atacseq s10. atac_peak_name is resolved to atac_peak_id FK.

@follows(preparePtmDatasetTable, prepareAtacPeakTable)
@files(ptm_links_src + [
		'data/tf-database/s16-ptm_chipseq.dir/ESC_DE-ptm_dataset_table.tsv',
		'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_table.tsv'],
	   'data/tf-database/s16-ptm_chipseq.dir/ESC_DE-ptm_atac_links.tsv.gz')

def preparePtmAtacLinks(infiles, outfile):

	# Run
	run_r_job('prepare_ptm_atac_links', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
##################################################
########## S17. Bulk peak-gene correlation
##################################################
##################################################

#############################################
########## 1. Peak-gene correlation table
#############################################

# Table: peak_gene_correlation
# Fields: atac_peak_id (FK→atac_peak_table), gene_id (FK→gene_table), correlation
# Purpose: Pearson correlations between bulk ATAC-seq and RNA-seq time-course
#   profiles, restricted to (atac_peak_id, gene_id) pairs already linked in
#   atac_tss_links or multiome_atac_overlaps. Avoids loading the full 110k×29k
#   matrix into the database; extracts only the ~380k relevant pairs.

@follows(prepareAtacTssLinks, prepareMultiomeAtacOverlaps, prepareAtacPeakTable, prepareGeneTable)
@files([bulk_peak_gene_corr_src,
		'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_tss_links.tsv',
		'data/tf-database/s02-atac_tables.dir/ESC_DE-multiome_atac_overlaps.tsv',
		'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_table.tsv',
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv'],
	   'data/tf-database/s17-peak_gene_correlation.dir/ESC_DE-peak_gene_correlation.tsv.gz')

def preparePeakGeneCorrelation(infiles, outfile):

	# Run — large matrix (~26 GB in memory); GB=60 to give headroom
	run_r_job('prepare_peak_gene_correlation', infiles, outfile, W='01:00', GB=60, n=1, run_locally=False, wait=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
##################################################
########## SQLite database
##################################################
##################################################

#############################################
########## 1. Create schema
#############################################

# Output: tf-perturbseq.db (empty schema)
# Purpose: Creates the SQLite database file and executes all CREATE TABLE DDL.
#   Run this first to get an inspectable empty database before the data load.

@follows(prepareGeneTable, prepareGeneTssTable, prepareGeneSynonymTable,
		 prepareAtacPeakTable, prepareAtacPeakCounts, prepareAtacTssLinks,
		 prepareMultiomeAtacOverlaps,
		 prepareTfDatasetTable, prepareTfDatasetGeneTable,
		 linkTfPeaks, linkAtacTfOverlaps,
		 prepareTfGeneBindingScores,
		 prepareGeneModuleTable, prepareTfModuleEnrichment, prepareGmtEnrichment,
		 prepareGrnaTable, prepareDeResults,
		 prepareGoTermTable, prepareGoModuleEnrichment, prepareGoGeneTable,
		 prepareGseaGrnaTable, prepareGseaTfTable,
		 prepareBulkExpression, prepareGenePublicationCount, prepareGeneCoexpression,
		 generateModuleDescriptions,
		 preparePtmDatasetTable, preparePtmAtacLinks,
		 preparePeakGeneCorrelation)
@originate('data/tf-database/sqlite.dir/tf-perturbseq.db')

def createSqliteSchema(outfile):

	# Run
	run_py_job('create_sqlite_schema', '.', outfile, W='00:05', GB=5, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. ER diagram
#############################################

# Output: tf-perturbseq-schema.pdf
# Purpose: Renders an ER diagram of the database schema using eralchemy.
@follows(createSqliteSchema)
@files('data/tf-database/sqlite.dir/tf-perturbseq.db',
	   'data/tf-database/sqlite.dir/tf-perturbseq-schema.pdf')

def renderDatabaseSchema(infile, outfile):

	# Run
	run_job(
		f'eralchemy -i "sqlite:///$(realpath {shlex.quote(infile)})" -o {shlex.quote(outfile)}', outfile, run_locally=True)

#############################################
########## 3. Load data
#############################################

# Output: tf-perturbseq.db (populated)
# Purpose: Loads all 26 tables into the existing schema. Small/medium tables loaded
#   in one shot; large tables chunked at 500k rows. Indexes built, then every FK
#   relationship verified via LEFT JOIN with violations flagged with <<<.
@follows(createSqliteSchema,
         prepareGeneTable, prepareGeneTssTable, prepareGeneSynonymTable,
         prepareAtacPeakTable, prepareAtacPeakCounts, prepareAtacTssLinks,
         prepareMultiomeAtacOverlaps,
         prepareTfDatasetTable, prepareTfDatasetGeneTable,
         linkTfPeaks, linkAtacTfOverlaps,
         prepareTfGeneBindingScores,
         prepareGeneModuleTable, prepareTfModuleEnrichment, prepareGmtEnrichment,
         prepareGrnaTable, prepareDeResults,
         prepareGoTermTable, prepareGoModuleEnrichment, prepareGoGeneTable,
         prepareGseaGrnaTable, prepareGseaTfTable,
         prepareBulkExpression, prepareGenePublicationCount, prepareGeneCoexpression,
         generateModuleDescriptions,
         preparePtmDatasetTable, preparePtmAtacLinks,
         preparePeakGeneCorrelation)
@files(db_infiles,
	   'data/tf-database/sqlite.dir/tf-perturbseq-load.log')

def loadSqliteData(infiles, outfile):

	# Run
	run_py_job('load_sqlite_data', infiles, outfile, W='08:00', GB=30, n=1, run_locally=True, wait=True, print_outfile=False, print_cmd=False)
'''
python pipeline/pipeline-tf-database.py -v 5 2>&1 | tee pipeline/logs/run-$(date +%Y%m%d_%H%M%S).log

tail -f /home/torred1/pipelines/tf-perturbseq/tf-database/pipeline/logs/$(ls -1 /home/torred1/pipelines/tf-perturbseq/tf-database/pipeline/logs | tail -n1)

'''

##################################################
##################################################
########## Schema diagram
##################################################
##################################################

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
	print('Done!')
