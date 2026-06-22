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
active_tfs      = set(grna_table.loc[grna_table['active'] == 1, 'gene_name'].str.upper())
active_tf_names = {r['gene_name'].upper(): r['gene_name'] for _, r in grna_table[grna_table['active'] == 1].iterrows()}
all_tf_table    = dataset_table[dataset_table['tf_gene_name'].str.upper().isin(active_tfs)].copy()

##################################################
##################################################
########## S4. CMA-ES Feature Optimization
##################################################
##################################################

#############################################
########## 1. Build candidate table
#############################################
# Builds the feature matrix used in all CMA-ES steps. Queries the SQLite database
# for ATAC peaks overlapping each TF's ChIP-seq peaks, then joins to multiome
# peak-gene links and peak-gene correlations. Computes engineered features per
# candidate enhancer-gene pair (z-score, -log10 padj, distance, correlation, PTM
# binary flags). Also derives TF-level DEG label sets (pos/neg, up/dn) from DE
# results, computes the per-TF reachable gene universe from the candidate table,
# and performs a held-out TF train/test split.
# Input:  SQLite DB, gRNA table, DE results, dataset table
# Output: candidates.parquet (feature matrix), labels.pkl (TF-level label sets
#         + universe + train/test split)

@files([db_path, grna_table_src, de_results_src, dataset_table_src],
	   'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/candidates.parquet')

def buildCandidateTable(infiles, outfile):

	# Run
	run_py_job('buildCandidateTable', infiles, outfile, W='02:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Build per-gRNA labels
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
        'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/labels.pkl'],
       'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/grna_labels.pkl')

def buildGrnaLabels(infiles, outfile):

	# Run
	run_py_job('buildGrnaLabels', infiles, outfile, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Run CMA-ES per gRNA
#############################################
# Optimizes a feature weight vector (theta) independently for each gRNA x
# cell_type x direction combination. Uses CMA-ES to maximize AUPRC: positives
# are the top/bottom DE genes for that gRNA, negatives are near-zero DE genes,
# and scores are derived from the summed sigmoid-weighted enhancer strength
# across the TF's ChIP-seq datasets. Initializes theta from zeros. Runs in
# parallel across all gRNAs that have matching ChIP data.
# Input:  candidates.parquet, grna_labels.pkl
# Output: per-gRNA optimization_report.tsv + theta_star.npy
#         (04-grna/{cell_type}_{direction}/{grna_id}/)

def runCmaEsGrnaJobs():
	candidates_file  = 'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/candidates.parquet'
	grna_labels_file = 'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/grna_labels.pkl'
	chip_tfs = set(all_tf_table['tf_gene_name'].str.upper())
	for _, row in grna_table[grna_table['active'] == 1].iterrows():
		if row['gene_name'].upper() in chip_tfs:
			grna_id = int(row['grna_id'])
			for cell_type in ['ES', 'DE']:
				for direction in ['up', 'dn']:
					outfile = f'data/linkage-feature-analysis/s04-cma_es.dir/04-grna/{cell_type}_{direction}/{grna_id}/optimization_report.tsv'
					yield ([candidates_file, grna_labels_file], outfile)

@follows(buildGrnaLabels)
@files(runCmaEsGrnaJobs)

def runCmaEsGrna(infiles, outfile):

	# Run
	run_py_job('runCmaEsGrna', infiles, outfile, W='02:00', conda_env='cma_env', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Run CMA-ES combined (single model across all TFs)
#############################################
# Learns a single shared theta across all training TFs simultaneously, optimizing
# mean AUPRC over the training set. Uses the TF-level label sets from labels.pkl
# (union of gRNA-level DEGs per TF, pooled across gRNAs). Pre-builds per-TF
# sorted index structures once to make each CMA-ES iteration efficient. Reports
# train and held-out test TF AUPRC. The resulting theta_star.npy serves as the
# warm start for per-TF fine-tuning in step 5.
# Input:  candidates.parquet, labels.pkl
# Output: per cell_type x direction optimization_report.tsv + theta_star.npy
#         (03-combined/{cell_type}_{direction}/)

def runCmaEsCombinedJobs():
	candidates_file = 'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/candidates.parquet'
	labels_file     = 'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/labels.pkl'
	for cell_type in ['ES', 'DE']:
		for direction in ['up', 'dn']:
			outfile = f'data/linkage-feature-analysis/s04-cma_es.dir/03-combined/{cell_type}_{direction}/{cell_type}_{direction}_optimization_report.tsv'
			yield ([candidates_file, labels_file], outfile)

@follows(buildCandidateTable)
@files(runCmaEsCombinedJobs)

def runCmaEsCombined(infiles, outfile):

	# Run
	run_py_job('runCmaEsCombined', infiles, outfile, W='50:00', conda_env='cma_env', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Run CMA-ES per TF (warm-started from combined theta)
#############################################
# Fine-tunes the combined theta independently for each TF, using that TF's own
# candidate rows and TF-level label sets. Initializing from the combined theta
# (rather than zeros) anchors each TF's solution near the shared optimum and
# typically converges faster. The baseline AUPRC reported is the combined theta
# evaluated on this TF before fine-tuning, making it directly comparable to the
# final per-TF AUPRC. Runs in parallel across all TFs x cell_type x direction.
# Input:  candidates.parquet, labels.pkl, combined theta_star.npy
# Output: per-TF optimization_report.tsv + theta_star.npy
#         (05-tf/{cell_type}_{direction}/{tf_name}/)

def runCmaEsTfJobs():
	candidates_file = 'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/candidates.parquet'
	labels_file     = 'data/linkage-feature-analysis/s04-cma_es.dir/01-candidate_table/labels.pkl'
	for cell_type in ['ES', 'DE']:
		for direction in ['up', 'dn']:
			combined_theta_file = f'data/linkage-feature-analysis/s04-cma_es.dir/03-combined/{cell_type}_{direction}/theta_star.npy'
			for tf_name in sorted(active_tf_names.values()):
				outfile = f'data/linkage-feature-analysis/s04-cma_es.dir/05-tf/{cell_type}_{direction}/{tf_name}/optimization_report.tsv'
				yield ([candidates_file, labels_file, combined_theta_file], outfile)

@follows(runCmaEsCombined)
@files(runCmaEsTfJobs)

def runCmaEsTf(infiles, outfile):

	# Run
	run_py_job('runCmaEsTf', infiles, outfile, W='00:30', conda_env='cma_env', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
