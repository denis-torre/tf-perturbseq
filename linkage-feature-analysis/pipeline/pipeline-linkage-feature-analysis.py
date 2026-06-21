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

#######################################################
#######################################################
########## S1. DE gene sets (perturbseq side)
#######################################################
#######################################################

#############################################
########## 1. Filter DE results to per-TF subsets
#############################################

def getPerturbseqGenesetsJobs():
	chip_tfs = set(all_tf_table['tf_gene_name'].str.upper())
	for tf in grna_table.loc[(grna_table['active'] == 1) & (grna_table['gene_name'].str.upper().isin(chip_tfs)), 'gene_name'].unique():
		yield ([grna_table_src, de_results_src], f'data/linkage-feature-analysis/s01-perturbseq_genesets.dir/{tf}-perturbseq_genesets.tsv.gz')

@files(getPerturbseqGenesetsJobs)

def getPerturbseqGenesets(infiles, outfile):

	# Run
	run_r_job('get_perturbseq_genesets', infiles, outfile, W='01:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. Target gene sets (linkage side)
#######################################################
#######################################################

#############################################
########## 1. Compute categorical binding gene sets per TF dataset
#############################################

def getBindingGenesetsCategoricalJobs():
	for _, row in all_tf_table.iterrows():
		if str(row['tf_gene_name']).upper() in active_tfs:
			dataset_id, tf = int(row['dataset_id']), row['tf_gene_name']
			yield ([db_path, dataset_table_src], f'data/linkage-feature-analysis/s02-binding_genesets.dir/01-categorical/{dataset_id}-{tf}-binding_genesets_categorical.tsv.gz')

@files(getBindingGenesetsCategoricalJobs)

def getBindingGenesetsCategorical(infiles, outfile):

	# Run
	run_r_job('get_binding_genesets_categorical', infiles, outfile, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Compute continuous binding gene sets per TF dataset
#############################################

def getBindingGenesetsContinuousJobs():
	for _, row in all_tf_table.iterrows():
		if str(row['tf_gene_name']).upper() in active_tfs:
			dataset_id, tf = int(row['dataset_id']), row['tf_gene_name']
			yield ([db_path, dataset_table_src], f'data/linkage-feature-analysis/s02-binding_genesets.dir/02-continuous/{dataset_id}-{tf}-binding_genesets_continuous.tsv.gz')

@files(getBindingGenesetsContinuousJobs)

def getBindingGenesetsContinuous(infiles, outfile):

	# Run
	run_r_job('get_binding_genesets_continuous', infiles, outfile, W='00:30', GB=20, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Compute combined binding gene sets (pairwise intersections across categorical and continuous)
#############################################

def getBindingGenesetsCombinedJobs():
	for _, row in all_tf_table.iterrows():
		if str(row['tf_gene_name']).upper() in active_tfs:
			dataset_id, tf = int(row['dataset_id']), row['tf_gene_name']
			categorical_file = f'data/linkage-feature-analysis/s02-binding_genesets.dir/01-categorical/{dataset_id}-{tf}-binding_genesets_categorical.tsv.gz'
			continuous_file  = f'data/linkage-feature-analysis/s02-binding_genesets.dir/02-continuous/{dataset_id}-{tf}-binding_genesets_continuous.tsv.gz'
			yield ([categorical_file, continuous_file], f'data/linkage-feature-analysis/s02-binding_genesets.dir/03-combined/{dataset_id}-{tf}-binding_genesets_combined.tsv.gz')

@follows(getBindingGenesetsCategorical, getBindingGenesetsContinuous)
@files(getBindingGenesetsCombinedJobs)

def getBindingGenesetsCombined(infiles, outfile):

	# Run
	run_r_job('get_binding_genesets_combined', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S3. Enrichment
#######################################################
#######################################################

#############################################
########## 1. Fisher enrichment (pairs S1 DE gene sets with S2 target gene sets)
#############################################

def computeEnrichmentJobs():
	for _, row in all_tf_table.iterrows():
		tf_chip = row['tf_gene_name']
		if tf_chip.upper() in active_tf_names:
			dataset_id = int(row['dataset_id'])
			tf_grna    = active_tf_names[tf_chip.upper()]
			perturbseq_file  = f'data/linkage-feature-analysis/s01-perturbseq_genesets.dir/{tf_grna}-perturbseq_genesets.tsv.gz'
			categorical_file = f'data/linkage-feature-analysis/s02-binding_genesets.dir/01-categorical/{dataset_id}-{tf_chip}-binding_genesets_categorical.tsv.gz'
			continuous_file  = f'data/linkage-feature-analysis/s02-binding_genesets.dir/02-continuous/{dataset_id}-{tf_chip}-binding_genesets_continuous.tsv.gz'
			combined_file    = f'data/linkage-feature-analysis/s02-binding_genesets.dir/03-combined/{dataset_id}-{tf_chip}-binding_genesets_combined.tsv.gz'
			outfile          = f'data/linkage-feature-analysis/s03-enrichment.dir/01-split/{dataset_id}-{tf_chip}-enrichment.tsv.gz'
			yield ([perturbseq_file, categorical_file, continuous_file, combined_file], outfile)

@follows(getPerturbseqGenesets, getBindingGenesetsCategorical, getBindingGenesetsContinuous, getBindingGenesetsCombined)
@files(computeEnrichmentJobs)

def computeEnrichment(infiles, outfile):

	# Run
	run_r_job('compute_enrichment', infiles, outfile, W='00:20', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Merge all enrichment results
#############################################

@merge('data/linkage-feature-analysis/s03-enrichment.dir/01-split/*-enrichment.tsv.gz',
	   'data/linkage-feature-analysis/s03-enrichment.dir/02-merged/ESC_DE-enrichment.tsv.gz')

def mergeEnrichment(infiles, outfile):

	# Run
	run_r_job('merge_enrichment', infiles, outfile, W='00:20', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)


##################################################
##################################################
########## S5. Visualization
##################################################
##################################################

#############################################
########## 1. OR heatmap (strategy x TF)
#############################################

@follows(mergeEnrichment)
@files('data/linkage-feature-analysis/s03-enrichment.dir/02-merged/ESC_DE-enrichment.tsv.gz',
       'data/linkage-feature-analysis/s04-visualization.dir/.done')

def visualizeOrHeatmap(infile, outfile):

	# Run
	run_r_job('visualize_or_heatmap', infile, outfile, W='00:20', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S5. GSEA
##################################################
##################################################

#############################################
########## 1. Extract ranked coefficients per TF
#############################################

def getRankedCoefsJobs():
	chip_tfs = set(all_tf_table['tf_gene_name'].str.upper())
	for tf in grna_table.loc[(grna_table['active'] == 1) & (grna_table['gene_name'].str.upper().isin(chip_tfs)), 'gene_name'].unique():
		yield ([grna_table_src, de_results_src], f'data/linkage-feature-analysis/s05-gsea.dir/01-ranked_coefs/{tf}-ranked_coefs.tsv.gz')

@files(getRankedCoefsJobs)

def getRankedCoefs(infiles, outfile):

	# Run
	run_r_job('get_ranked_coefs', infiles, outfile, W='01:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Run GSEA per TF dataset
#############################################

def computeGseaJobs():
	for _, row in all_tf_table.iterrows():
		tf_chip = row['tf_gene_name']
		if tf_chip.upper() in active_tf_names:
			dataset_id        = int(row['dataset_id'])
			tf_grna           = active_tf_names[tf_chip.upper()]
			ranked_coefs_file = f'data/linkage-feature-analysis/s05-gsea.dir/01-ranked_coefs/{tf_grna}-ranked_coefs.tsv.gz'
			categorical_file  = f'data/linkage-feature-analysis/s02-binding_genesets.dir/01-categorical/{dataset_id}-{tf_chip}-binding_genesets_categorical.tsv.gz'
			continuous_file   = f'data/linkage-feature-analysis/s02-binding_genesets.dir/02-continuous/{dataset_id}-{tf_chip}-binding_genesets_continuous.tsv.gz'
			combined_file     = f'data/linkage-feature-analysis/s02-binding_genesets.dir/03-combined/{dataset_id}-{tf_chip}-binding_genesets_combined.tsv.gz'
			outfile           = f'data/linkage-feature-analysis/s05-gsea.dir/02-split/{dataset_id}-{tf_chip}-gsea.tsv.gz'
			yield ([ranked_coefs_file, categorical_file, continuous_file, combined_file], outfile)

@follows(getRankedCoefs, getBindingGenesetsCategorical, getBindingGenesetsContinuous, getBindingGenesetsCombined)
@files(computeGseaJobs)

def computeGsea(infiles, outfile):

	# Run
	run_r_job('compute_gsea', infiles, outfile, W='01:00', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Merge all GSEA results
#############################################

@merge('data/linkage-feature-analysis/s05-gsea.dir/02-split/*-gsea.tsv.gz',
	   'data/linkage-feature-analysis/s05-gsea.dir/03-merged/ESC_DE-gsea.tsv.gz')

def mergeGsea(infiles, outfile):

	# Run
	run_r_job('merge_gsea', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4. NES heatmap (strategy x TF)
#############################################

@follows(mergeGsea)
@files('data/linkage-feature-analysis/s05-gsea.dir/03-merged/ESC_DE-gsea.tsv.gz',
	   'data/linkage-feature-analysis/s05-gsea.dir/04-visualization/.done')

def visualizeNesHeatmap(infile, outfile):

	# Run
	run_r_job('visualize_nes_heatmap', infile, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')