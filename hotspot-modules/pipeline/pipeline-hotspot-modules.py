#################################################################
#################################################################
############### Hotspot modules ################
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
r_source = 'pipeline/scripts/hotspot-modules.R'
py_source = 'pipeline/scripts/HotspotModules.py'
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
#import HotspotModules as P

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
########## S1. Hotspot gene modules
#######################################################
#######################################################

#############################################
########## 1. Get hotspot modules
#############################################

def hotspotModulesJobs():
	for infile in glob.glob('data/hotspot-modules/rawdata/??_active_hs.pkl'):
		cell_type = os.path.basename(infile).replace('_active_hs.pkl', '')
		for min_gene_threshold in set([10,20,30,40,50] + list(range(50, 301, 25)) + list(range(200, 250, 10))):
		# for min_gene_threshold in set(list(range(5, 51, 1)) + list(range(50, 301, 25)) + list(range(200, 250, 10))):
			for core_only in [True, False]:
			# for core_only in [False]:
				core_str = 'true' if core_only else 'false'
				outfile = f'data/hotspot-modules/s01-hotspot_modules.dir/{cell_type}/{cell_type}-modules-min_genes_{min_gene_threshold}-core_only_{core_str}.csv'
				additional_params = {'min_gene_threshold': min_gene_threshold, 'core_only': core_only}
				yield [infile, outfile, additional_params]

@files(hotspotModulesJobs)

def getHotspotModules(infile, outfile, additional_params):

	# Run
	run_py_job('getHotspotModules', infile, outfile, additional_params=additional_params, conda_env='hotspot_env_v2', W='00:10', GB=50, n=6, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. Get cluster metrics
#######################################################
#######################################################

#############################################
########## 1. Get Z matrix
#############################################

@transform('data/hotspot-modules/rawdata/*_hs.pkl',
		   suffix('.pkl'),
		   '_z_matrix.parquet')

def getZMatrix(infile, outfile):

	# Run
	run_py_job('getZMatrix', infile, outfile, conda_env='hotspot_env_v2', W='00:05', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Evaluate cluster metrics
#############################################

@transform(getZMatrix,
	regex(r'data/hotspot-modules/rawdata/(.*)_hs_z_matrix.parquet'),
	add_inputs(r'data/hotspot-modules/s01-hotspot_modules.dir'),
	r'data/hotspot-modules/s02-cluster_metrics.dir/\1-cluster_metrics.csv')

def evaluateClusterMetrics(infiles, outfile):

	# Run
	run_r_job('evaluate_cluster_metrics', infiles, outfile, W='01:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S3. Get module tables
#######################################################
#######################################################

#############################################
########## 1. Get module table
#############################################

@transform('data/hotspot-modules/s03-selected_modules.dir/DE/supermodules/*.csv',
		   regex(r'(.*)/(..)/supermodules/.*.csv'),
		   add_inputs(r'\1/\2/submodules/*.csv'),
		   r'\1/\2/\2-hotspot_modules.tsv')

def getModuleTable(infiles, outfile):

	# Run
	run_r_job('get_module_table', infiles, outfile, W='01:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Get module colors
#############################################

@subdivide(getModuleTable,
		   regex(r'(.*)/(.*).tsv'),
		   r'\1/colors/\2-colors*.tsv',
		   r'\1/colors/\2-colors_{i}.tsv')

def getModuleColors(infile, outfiles, outfileRoot):

	# Run
	run_r_job('get_module_colors', infile, outfileRoot, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S4. Pathway enrichment
##################################################
##################################################

#############################################
########## 1. Run gProfiler
#############################################

@subdivide(getModuleTable,
		   regex(r'(.*)/s03-selected_modules\.dir/(.*)/.*-hotspot_modules\.tsv'),
		   r'\1/s04-pathway_enrichment.dir/01-gprofiler/\2/\2-gprofiler_*.tsv',
		   r'\1/s04-pathway_enrichment.dir/01-gprofiler/\2/\2-gprofiler_{module_level}.tsv')

def runGprofilerModules(infile, outfiles, outfileRoot):

	# Module levels
	module_levels = ['supermodule', 'submodule']

	# Loop
	for module_level in module_levels:

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('run_gprofiler_modules', infile, outfile, W='00:30', GB=15, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Enrichr
#############################################

@subdivide(getModuleTable,
		   regex(r'(.*)/s03-selected_modules\.dir/(.*)/.*-hotspot_modules\.tsv'),
		   r'\1/s04-pathway_enrichment.dir/02-enrichr/\2/\2-enrichr_*.tsv',
		   r'\1/s04-pathway_enrichment.dir/02-enrichr/\2/\2-enrichr_{module_level}.tsv')

def runEnrichrModules(infile, outfiles, outfileRoot):

	# Module levels
	module_levels = ['supermodule', 'submodule']

	# Loop
	for module_level in module_levels:

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('run_enrichr_modules', infile, outfile, W='00:30', GB=15, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Merge enrichment
#############################################

@collate((runGprofilerModules, runEnrichrModules),
		 regex(r'.*/(..)-.*.tsv'),
		 r'data/hotspot-modules/s04-pathway_enrichment.dir/03-merged/\1-merged_enrichment.tsv')

def collateEnrichment(infiles, outfile):

	# Run
	run_r_job('collate_enrichment', infiles, outfile, W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Pathway enrichment from GMT
#############################################

@transform(('data/hotspot-modules/s03-selected_modules.dir/*/*-hotspot_modules.tsv', 'data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/var0.3/ESC_DE-gene_clustering_data_var0.3_k7.tsv'),
		   regex(r'(.*)/s03-selected_modules.dir/(.*)/*-hotspot_modules.tsv'),
		   add_inputs(r'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/gmt/*.tsv'),
		   r'\1/s04-pathway_enrichment.dir/04-gmt/\2/DE-hotspot_module_enrichment_gmt.tsv')

def runModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('run_module_enrichment', infiles, outfile, W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Run gProfiler on raw ES modules
#############################################

@transform('data/hotspot-modules/s03-selected_modules.dir/ES/submodules/ES-modules-min_genes_10-core_only_true.csv',
		   regex(r'(.*)/s03-selected_modules.dir/ES/submodules/(.*).csv'),
		   r'\1/s04-pathway_enrichment.dir/01-gprofiler/ES/\2-gprofiler.tsv')

def runGprofilerRawModules(infile, outfile):

	# Run
	run_r_job('run_gprofiler_raw_modules', infile, outfile, W='01:00', GB=60, n=1, run_locally=False, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')