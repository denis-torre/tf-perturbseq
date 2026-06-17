#################################################################
#################################################################
############### Time-course scRNA-Seq data ################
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
r_source = 'pipeline/scripts/timecourse-scrnaseq.R'
py_source = 'pipeline/scripts/TimecourseScrnaseq.py'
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
#import TimecourseScrnaseq as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####

#######################################################
#######################################################
########## S1. Time-course scRNA-Seq data processing
#######################################################
#######################################################

#############################################
########## 1. Filter
#############################################

@transform('/home/torred1/pipelines/esc-differentiation/data/s01-expression.dir/scRNA/split/*/scanpy/*.h5ad',
		   regex(r'.*/(?!.*filtered)(.*).h5ad'),
		   add_inputs('data/timecourse-scrnaseq/rawdata/timecourse_scrnaseq-filtering_parameters.json'),
		   r'data/timecourse-scrnaseq/s01-scanpy.dir/01-split/\1/\1-filtered.h5ad')

def filterCells(infiles, outfile):
	
	# Run
	run_py_job('filterCells', infiles, outfile, W='00:30', GB=50, n=1, conda_env='hotspot_env_v2', run_locally=False, print_outfile=False)

#############################################
########## 2. Merge timepoints
#############################################

@collate(filterCells,
		 regex(r'(.*.dir)/01-split/.*-filtered.h5ad'),
		 r'\1/02-merged/ESC_DE-merged-filtered.h5ad')

def mergeTimepoints(infiles, outfile):

	# Run
	run_py_job('mergeTimepoints', infiles, outfile, W='00:30', GB=30, n=1, conda_env='hotspot_env_v2', run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Run basic scanpy
#############################################

@transform((filterCells, mergeTimepoints),
		   suffix('.h5ad'),
		   add_inputs('/home/torred1/pipelines/genome-indices/data/human/hg38/seurat_cell_cycle_genes.tsv', '/home/torred1/pipelines/esc-differentiation/data/rawdata/msigdbr/msigdb-gene_sets-human.tsv'),
		   '-scanpy.h5ad')

def runScanpy(infile, outfile):
	
	# Run
	run_py_job('runScanpy', infile, outfile, W='00:30', GB=30, n=1, conda_env='hotspot_env_v2', run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. Get TF expression
#######################################################
#######################################################

#############################################
########## 1. Map TF names
#############################################

@files(('data/timecourse-scrnaseq/s01-scanpy.dir/02-merged/ESC_DE-merged-filtered.h5ad', 'data/perturbseq-regression/rawdata/regression_v2/DE_coefs.hdf', 'data/tf-database/rawdata/hgnc/hgnc_complete_set.txt'),
	   'data/timecourse-scrnaseq/s02-tf_expression.dir/01-gene_name_mapping/ESC_DE-merged-filtered-tf_mapping.tsv')

def mapTfNames(infiles, outfile):

	# Run
	run_r_job('map_tf_names', infiles, outfile, W='00:05', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Calculate expected expressed TFs
#############################################

def permutationJobs():
	# for adata_file in glob.glob('data/timecourse-scrnaseq/s01-scanpy.dir/01-split/*/*-scanpy.h5ad')[:1]:
	for adata_file in [f'data/timecourse-scrnaseq/s01-scanpy.dir/01-split/{x}/{x}-filtered-scanpy.h5ad' for x in ('ESC-0h', 'DE-72h')]:
		timepoint = os.path.basename(adata_file).split('-filtered')[0]
		for nr_tfs in range(1,21):
			for umi_cutoff in [1, 5, 10]:
				for nr_permutations in [10000]:
					for depth_target in [8000]:
						infiles = (adata_file, 'data/timecourse-scrnaseq/s02-tf_expression.dir/01-gene_name_mapping/ESC_DE-merged-filtered-tf_mapping.tsv')
						outfile = f'data/timecourse-scrnaseq/s02-tf_expression.dir/02-expected_expressed_tfs/{timepoint}_expected_expressed_tfs_n{nr_tfs}_umi{umi_cutoff}_perm{nr_permutations}_depth{depth_target}.tsv'
						yield (infiles, outfile, nr_tfs, umi_cutoff, nr_permutations, depth_target)

@files(permutationJobs)

def getExpectedExpressedTfs(infiles, outfile, nr_tfs, umi_cutoff, nr_permutations, depth_target):

	# Run
	run_r_job('get_expected_expressed_tfs', infiles, outfile, additional_params=(nr_tfs, umi_cutoff, nr_permutations, depth_target), W='00:30', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')