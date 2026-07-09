#################################################################
#################################################################
############### linkage-feature-analysis ################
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
import pandas as pd
import numpy as np
# from rpy2.robjects import r, pandas2ri
# pandas2ri.activate()

##### 2. LSF #####
# 2.1 Import
sys.path.append('/home/torred1/pipelines/support')
import job_scheduler as lsf

# 2.2 Default parameters
r_source = 'pipeline/scripts/linkage-feature-analysis.R'
py_source = 'pipeline/scripts/LinkageFeatureAnalysis.py'
q = 'cpu'
W = '00:30'
GB = 5
n = 1
mkdir_val = True

# 2.3 Wrappers
# CMD
def run_job(cmd_str, outfile, W = W, GB = GB, n = n, q = q, **kwargs):
	lsf.run_job(cmd_str, outfile, W = W, GB = GB, n = n, q = q, mkdir=mkdir_val, **kwargs)

# R
def run_r_job(func_name, func_input, outfile, W = W, GB = GB, n = n, q = q, **kwargs):
	lsf.run_r_job(func_name, func_input, outfile, r_source=r_source, W = W, GB = GB, n = n, q = q, mkdir=mkdir_val, **kwargs)

# Py
def run_py_job(func_name, func_input, outfile, W = W, GB = GB, n = n, q = q, **kwargs):
	lsf.run_py_job(func_name, func_input, outfile, py_source=py_source, W = W, GB = GB, n = n, q = q, mkdir=mkdir_val, **kwargs)

##### 3. Custom script imports #####
# 3.1 Python
#sys.path.append('pipeline/scripts')
#import LinkageFeatureAnalysis as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
# Source files (from tf-database pipeline output)
db_path           = f'/data1/huangfud/torred1/tf-perturbseq/tf-database/sqlite.dir/tf-perturbseq.db'
dataset_table_src = f'/data1/huangfud/torred1/tf-perturbseq/tf-database/s03-tf_binding.dir/TF_binding-merged-dataset_table.tsv'
grna_table_src    = f'/data1/huangfud/torred1/tf-perturbseq/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv'
de_results_src    = f'/data1/huangfud/torred1/tf-perturbseq/tf-database/s09-perturbseq_de.dir/DE-de_results.tsv.gz'

# Parsed tables (shared across job generators)
grna_table      = pd.read_csv(grna_table_src, sep='\t')
dataset_table   = pd.read_csv(dataset_table_src, sep='\t')
huangfu_table   = dataset_table[dataset_table['source'] == 'huangfu-tf_chipseq'].copy()
active_tfs      = set(grna_table.loc[grna_table['active_in'].isin(['DE', 'ES_DE']), 'gene_name'].str.upper())
active_tf_names = {r['gene_name'].upper(): r['gene_name'] for _, r in grna_table[grna_table['active_in'].isin(['DE', 'ES_DE'])].iterrows()}
all_tf_table    = dataset_table[dataset_table['tf_gene_name'].str.upper().isin(active_tfs)].copy()

#############################################
########## 01.1. Build candidate table
#############################################
# Builds the feature matrix used in all CMA-ES steps. Queries the SQLite database
# for ATAC peaks overlapping each TF's ChIP-seq peaks, then joins to multiome
# peak-gene links and peak-gene correlations. Computes engineered features per
# candidate enhancer-gene pair (z-score, -log10 padj, distance, correlation, PTM
# binary flags). Also derives the per-TF reachable gene universe and dataset
# mapping from the candidate table, stored in labels.pkl for use by downstream
# label-building steps.
# Input:  SQLite DB, gRNA table, DE results, dataset table
# Output: candidates.parquet (feature matrix), labels.pkl (reachable_genes,
#         tf_to_datasets, feature_cols)

@files([db_path, grna_table_src, de_results_src, dataset_table_src],
	   'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/candidates.parquet')

def buildCandidateTable(infiles, outfile):

	# Run
	run_py_job('buildCandidateTable', infiles, outfile, W='02:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 01.2. Build per-gRNA labels
#############################################
# Derives positive and negative gene label sets independently for each gRNA,
# rather than pooling across gRNAs per TF. For each active gRNA with ChIP data,
# filters DE results to the TF's reachable gene universe first, then takes the
# top/bottom 500 genes by coefficient as positives (up/dn) and the bottom 500
# by absolute coefficient as negatives (near-zero response genes). Labels are
# stored per gRNA ID and direction.
# Input:  DE results, gRNA table, labels.pkl (for reachable universe + tf_to_datasets)
# Output: grna_labels.pkl (per-gRNA pos/neg sets for up and dn directions)

@follows(buildCandidateTable)
@files([de_results_src, grna_table_src,
        'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/labels.pkl'],
       'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/grna_labels.pkl')

def buildGrnaLabels(infiles, outfile):

	# Run
	run_py_job('buildGrnaLabels', infiles, outfile, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 02. Run CMA-ES per gRNA
#############################################
# Optimizes a feature weight vector (theta) independently for each gRNA x
# cell_type x direction combination. Uses CMA-ES to maximize AUPRC: positives
# are the top/bottom DE genes for that gRNA, negatives are near-zero DE genes,
# and scores are derived from the summed sigmoid-weighted enhancer strength
# across the TF's ChIP-seq datasets. Initializes theta from zeros. Runs in
# parallel across all gRNAs that have matching ChIP data.
# Input:  candidates.parquet, grna_labels.pkl
# Output: per-gRNA optimization_report.tsv + theta_star.npy
#         (02-grna/{cell_type}_{direction}/{grna_id}/)

def runCmaEsGrnaJobs():
	candidates_file  = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/candidates.parquet'
	grna_labels_file = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/grna_labels.pkl'
	active_guide_file = '/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s01-active_guides.dir/active_guide_classifications.tsv'
	shared_active_guides = pd.read_csv(active_guide_file, sep='\t').query('classification == "ES_DE"')['gRNA_id'].tolist()
	shared_active_tfs = set([x.split('_')[0].upper() for x in shared_active_guides])
	# print(shared_active_guides)
	chip_tfs = set(all_tf_table['tf_gene_name'].str.upper())
	for _, row in grna_table[grna_table['active_in'].isin(['DE', 'ES_DE'])].iterrows():
		if row['gene_name'].upper() in chip_tfs:
			grna_id = int(row['grna_id'])
			grna_name = row['grna_name']
			if True:
			# if any([x in grna_name for x in shared_active_tfs]):
				for cell_type in ['ES', 'DE']:
					for direction in ['up', 'dn']:
						outfile = f'data/linkage-feature-analysis/s01-cma_es.dir/02-grna/{grna_name}-{cell_type}-{direction}-optimization_report.tsv'
						yield ([candidates_file, grna_labels_file], outfile)

@follows(buildGrnaLabels)
@files(runCmaEsGrnaJobs)

def runCmaEsGrna(infiles, outfile):

	# Run
	run_py_job('runCmaEsGrna', infiles, outfile, W='00:10', conda_env='cma_env', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)


#############################################
########## 03. Summarize per-gRNA results
#############################################
# Reads all per-gRNA optimization reports for a given cell type and direction,
# builds summary tables and a multi-page PDF. One job per (cell_type x direction).
# Tables: per-run (one row per gRNA), per-TF, per-feature (weight statistics).
# Plots: AUPRC improvement histogram, baseline vs optimized scatterplot, per-TF
# delta AUPRC ranking, feature weight summary/consistency/distributions, and a
# TF × feature weight heatmap.
# Input:  02-grna/ optimization reports (globbed inside), grna_labels.pkl
# Output: per-(cell_type, direction): {ct}-{dir}-report.pdf + three TSV tables

def summarizeCmaEsGrnaJobs():
	grna_labels_file = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/grna_labels.pkl'
	for cell_type in ['ES', 'DE']:
		for direction in ['up', 'dn']:
			outfile = f'data/linkage-feature-analysis/s01-cma_es.dir/03-grna_summary/{cell_type}-{direction}-report.pdf'
			yield ([grna_labels_file], outfile)

@follows(runCmaEsGrna)
@files(summarizeCmaEsGrnaJobs)

def summarizeCmaEsGrna(infiles, outfile):

	# Run
	run_py_job('summarizeCmaEsGrna', infiles, outfile, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)


#############################################
########## 04. Run CMA-ES global model
#############################################
# Trains a single shared weight vector (theta) per (cell_type x direction) across
# all gRNAs simultaneously. The objective is mean AUPRC across training gRNAs;
# each gRNA uses its own feature matrix (filtered to its TF's ChIP datasets) and
# its own pos/neg labels, but shares the same theta. Train/test split is at the
# gRNA level: up to 2 gRNAs per TF are used for training (random, seed=42),
# remaining gRNAs form the held-out test set. Normalization is computed globally
# across all candidates for consistency across TFs.
# Input:  candidates.parquet, grna_labels.pkl
# Output: per-(cell_type, direction): optimization_report.tsv, grna_auprc.tsv,
#         theta_star.npy, report.pdf

def runCmaEsGlobalJobs():
	candidates_file  = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/candidates.parquet'
	grna_labels_file = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/grna_labels.pkl'
	for cell_type in ['ES', 'DE']:
		for direction in ['up', 'dn']:
			outfile = f'data/linkage-feature-analysis/s01-cma_es.dir/04-global/{cell_type}-{direction}-optimization_report.tsv'
			yield ([candidates_file, grna_labels_file], outfile)

@follows(buildGrnaLabels)
@files(runCmaEsGlobalJobs)

def runCmaEsGlobal(infiles, outfile):

	# Run
	run_py_job('runCmaEsGlobal', infiles, outfile, W='48:00', conda_env='cma_env', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)


#############################################
########## 05. Summarize global model results
#############################################
# Reads the per-condition global optimization reports and per-gRNA AUPRC tables,
# and produces a multi-page PDF with summary figures. One job per (cell_type x
# direction). Plots: AUPRC improvement boxplot (train/test/baseline), baseline vs
# optimized scatter colored by split, per-gRNA delta AUPRC ranked bar, feature
# weights, and per-TF mean delta AUPRC.
# Input:  04-global/{ct}-{dir}-optimization_report.tsv + grna_auprc.tsv
# Output: 05-global_summary/{ct}-{dir}-report.pdf

def summarizeCmaEsGlobalJobs():
	global_dir = 'data/linkage-feature-analysis/s01-cma_es.dir/04-global'
	for cell_type in ['ES', 'DE']:
		for direction in ['up', 'dn']:
			infiles = [
				f'{global_dir}/{cell_type}-{direction}-optimization_report.tsv',
				f'{global_dir}/{cell_type}-{direction}-grna_auprc.tsv',
			]
			outfile = f'data/linkage-feature-analysis/s01-cma_es.dir/05-global_summary/{cell_type}-{direction}-report.pdf'
			yield (infiles, outfile)

@follows(runCmaEsGlobal)
@files(summarizeCmaEsGlobalJobs)

def summarizeCmaEsGlobal(infiles, outfile):

	# Run
	run_py_job('summarizeCmaEsGlobal', infiles, outfile, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)


#############################################
########## 06. Run CMA-ES per gRNA (warm start)
#############################################
# Same as runCmaEsGrna but initializes theta from the corresponding global model's
# theta_star instead of zeros. One job per gRNA x cell_type x direction. The global
# theta provides a starting point already aligned with broadly useful chromatin
# features; CMA-ES then fine-tunes per-gRNA from that position.
# Input:  candidates.parquet, grna_labels.pkl,
#         04-global/{cell_type}-{direction}-theta_star.npy
# Output: 06-grna_warm/{grna_name}-{cell_type}-{direction}-optimization_report.tsv
#         + theta_star.npy + report.pdf

def runCmaEsGrnaWarmJobs():
	candidates_file  = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/candidates.parquet'
	grna_labels_file = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/grna_labels.pkl'
	active_guide_file = '/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s01-active_guides.dir/active_guide_classifications.tsv'
	shared_active_guides = pd.read_csv(active_guide_file, sep='\t').query('classification == "ES_DE"')['gRNA_id'].tolist()
	shared_active_tfs = set([x.split('_')[0].upper() for x in shared_active_guides])
	chip_tfs = set(all_tf_table['tf_gene_name'].str.upper())
	for _, row in grna_table[grna_table['active_in'].isin(['DE', 'ES_DE'])].iterrows():
		if row['gene_name'].upper() in chip_tfs:
			grna_name = row['grna_name']
			if True:
				for cell_type in ['ES', 'DE']:
					for direction in ['up', 'dn']:
						global_dir   = 'data/linkage-feature-analysis/s01-cma_es.dir/04-global'
						global_theta = f'{global_dir}/{cell_type}-{direction}-theta_star.npy'
						global_means = f'{global_dir}/{cell_type}-{direction}-feat_means.npy'
						global_stds  = f'{global_dir}/{cell_type}-{direction}-feat_stds.npy'
						outfile = f'data/linkage-feature-analysis/s01-cma_es.dir/06-grna_warm/{grna_name}-{cell_type}-{direction}-optimization_report.tsv'
						yield ([candidates_file, grna_labels_file, global_theta, global_means, global_stds], outfile)

@follows(runCmaEsGlobal)
@files(runCmaEsGrnaWarmJobs)

def runCmaEsGrnaWarm(infiles, outfile):

	# Run
	run_py_job('runCmaEsGrnaWarm', infiles, outfile, W='00:10', conda_env='cma_env', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)


#############################################
########## 07. Run CMA-ES multi-start (landscape diagnostic)
#############################################
# Runs CMA-ES N times with different random seeds for a fixed subset of gRNAs.
# Each run is identical to the cold-start per-gRNA run (local normalization,
# theta0=zeros) but with a seeded RNG, so the only source of variation is the
# stochastic CMA-ES sampler. Used to distinguish flat-ridge (divergent weights,
# same AUPRC) from multimodal (divergent weights AND different AUPRC) landscapes.
# Input:  candidates.parquet, grna_labels.pkl
# Output: per-(grna, cell_type, direction, seed): optimization_report.tsv
#         (07-grna_multistart/)

multistart_grnas = [
	'ARID2_1',  'ARID2_4',
	'FOXA2_2',  'FOXA2_3',
	'GATA4_2',  'GATA4_3',
	'SOX17_1',  'SOX17_4',
	'SMAD4_1',  'SMAD4_2',
	'TBX3_1',   'TBX3_2',
]
n_multistart_seeds = 5

def runCmaEsGrnaMultiStartJobs():
	candidates_file  = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/candidates.parquet'
	grna_labels_file = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/grna_labels.pkl'
	chip_tfs = set(all_tf_table['tf_gene_name'].str.upper())
	for grna_name in multistart_grnas:
		tf_upper = grna_name.split('_')[0].upper()
		if tf_upper not in chip_tfs:
			continue
		for cell_type in ['ES', 'DE']:
			for direction in ['up', 'dn']:
				for seed in range(n_multistart_seeds):
					outfile = f'data/linkage-feature-analysis/s01-cma_es.dir/07-grna_multistart/{grna_name}-{cell_type}-{direction}-seed{seed}-optimization_report.tsv'
					yield ([candidates_file, grna_labels_file], outfile)

@follows(buildGrnaLabels)
@files(runCmaEsGrnaMultiStartJobs)

def runCmaEsGrnaMultiStart(infiles, outfile):

	# Run
	run_py_job('runCmaEsGrnaMultiStart', infiles, outfile, W='00:15', conda_env='cma_env', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)


#############################################
########## 08. Summarize multi-start results
#############################################
# Aggregates across seeds for each (grna_name x cell_type x direction). Produces
# per-gRNA AUPRC distribution, per-feature weight distributions, pairwise cosine
# similarity matrix, and a regime classification (stable / flat_ridge / multimodal).
# Input:  07-grna_multistart/ reports (globbed inside)
# Output: per-(grna, cell_type, direction): summary.tsv + report.pdf
#         (08-multistart_summary/)

def summarizeCmaEsGrnaMultiStartJobs():
	grna_labels_file = 'data/linkage-feature-analysis/s01-cma_es.dir/01-candidate_table/grna_labels.pkl'
	for grna_name in multistart_grnas:
		for cell_type in ['ES', 'DE']:
			for direction in ['up', 'dn']:
				outfile = f'data/linkage-feature-analysis/s01-cma_es.dir/08-multistart_summary/{grna_name}-{cell_type}-{direction}-report.pdf'
				yield ([grna_labels_file], outfile)

@follows(runCmaEsGrnaMultiStart)
@files(summarizeCmaEsGrnaMultiStartJobs)

def summarizeCmaEsGrnaMultiStart(infiles, outfile):

	# Run
	run_py_job('summarizeCmaEsGrnaMultiStart', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)


if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
