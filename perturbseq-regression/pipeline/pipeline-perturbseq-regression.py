#################################################################
#################################################################
############### TF PerturbSeq Regression ################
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
r_source = 'pipeline/scripts/perturbseq-regression.R'
py_source = 'pipeline/scripts/PerturbseqRegression.py'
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
#import PerturbseqRegression as P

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
########## S1. Get active guides
#######################################################
#######################################################

#############################################
########## 1. Get guides
#############################################

@transform('data/perturbseq-regression/rawdata/regression_v2/active_guides/*/th_1.5_on_target_guides.csv',
		   regex(r'.*/active_guides/(..)/.*.csv'),
		   r'data/perturbseq-regression/s01-active_guides.dir/\1-active_guides.csv')

def getActiveGuides(infile, outfile):
	
	# Run
	run_r_job('get_active_guides', infile, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Classify guides
#############################################

@collate(getActiveGuides,
		 regex(r'.*/(.*)-active_guides.csv'),
		 r'data/perturbseq-regression/s01-active_guides.dir/active_guide_classifications.tsv')

def classifyActiveGuides(infiles, outfile):

	# Run
	run_r_job('classify_active_guides', infiles, outfile, W='00:15', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. Correlations
#######################################################
#######################################################

#############################################
########## 1. gRNA correlations
#############################################

@transform('data/perturbseq-regression/rawdata/regression_v2/*_coefs.hdf',
		   regex(r'.*/(.*)_coefs.hdf'),
		   add_inputs(r'data/perturbseq-regression/s01-active_guides.dir/\1-active_guides.csv'),
		   r'data/perturbseq-regression/s02-correlations.dir/\1-active_guide_correlations.csv')

def getGuideCorrelations(infiles, outfile):

	# Run
	run_py_job('getGuideCorrelations', infiles, outfile, W='05:00', GB=150, n=10, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Cluster
#############################################

@transform(getGuideCorrelations,
		   regex(r'(.*)/(.*?).csv'),
		   add_inputs('data/perturbseq-regression/rawdata/lambert/lambert-TF_table.csv', 'data/perturbseq-regression/s01-active_guides.dir/active_guide_classifications.tsv'),
		   r'\1/heatmap/\2_clustered.rda')

def clusterActiveGuides(infiles, outfile):

	# Run
	run_r_job('cluster_active_guides', infiles, outfile, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False, ow=True)

#######################################################
#######################################################
########## S3. GSEA
#######################################################
#######################################################

#############################################
########## 1. Get coefficient matrices
#############################################

@transform('data/perturbseq-regression/rawdata/regression_v2/*_coefs.hdf',
		   regex(r'.*/(.*)_coefs.hdf'),
		   add_inputs(r'data/perturbseq-regression/s01-active_guides.dir/\1-active_guides.csv'),
		   r'data/perturbseq-regression/s03-gsea.dir/01-coefficients/\1/\1-coefficients-active_guides.qs')

def getRegressionCoefficients(infiles, outfile):

	# Run
	run_r_job('get_regression_coefficients', infiles, outfile, W='00:30', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False, ow=True)

#############################################
########## 2. Module gene sets
#############################################

@transform('data/hotspot-modules/s03-selected_modules.dir/*/*-hotspot_modules.tsv',
		   regex(r'.*/(.*)-hotspot_modules.tsv'),
		   r'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/hotspot_perturbseq/\1-hotspot_modules_20260624.tsv')

def getHotspotGenesets(infile, outfile):

	# Run
	run_r_job('get_hotspot_genesets', infile, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False, ow=False)

#############################################
########## 3. Mfuzz gene sets
#############################################

# @subdivide('data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/*.tsv',
# 		   regex(r'(.*)/3-cluster_membership/(.*).tsv'),
# 		   r'\1/5-gene_sets/\2_membership*.tsv',
# 		   r'\1/5-gene_sets/\2_membership{membership_threshold}.tsv')

@subdivide('data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/var0.3/ESC_DE-gene_clustering_data_var0.3_k6.tsv',
		   regex(r'(.*)/3-cluster_membership/.*?/(.*).tsv'),
		   add_inputs('data/perturbseq-regression/rawdata/regression_v2/*_coefs.hdf'),
		   r'/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/\2_top*.tsv',
		   r'/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/\2_top{top_n}_{filtering_type}.tsv')

def getMfuzzGenesets(infiles, outfiles, outfileRoot):

	# Top N genes per cluster to export
	top_n_values = [100, 200, 250, 300, 350, 400, 500, 1000, 2000]

	# Loop 
	for top_n in top_n_values:
		for filtering_type in ['DE', 'ES', 'unfiltered']:

			# Get outfile
			outfile = outfileRoot.format(**locals())

			# Run
			run_r_job('get_mfuzz_genesets', infiles, outfile, W='00:05', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=False)

# @subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/06-NE_timecourse_mfuzz/3-cluster_membership/var0.3/NE_differentiation-gene_clustering_data_var0.3_k6.tsv',
@subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/07-NE_timecourse_mfuzz/3-cluster_membership/var0.3/NE_differentiation-gene_clustering_data_var0.3_k6.tsv',
		   regex(r'(.*)/3-cluster_membership/.*?/(.*).tsv'),
		   add_inputs('data/perturbseq-regression/rawdata/regression_v2/*_coefs.hdf'),
		   r'/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/\2_top*.tsv',
		   r'/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/\2_top{top_n}_{filtering_type}.tsv')

def getMfuzzGenesetsNE(infiles, outfiles, outfileRoot):

	# Top N genes per cluster to export
	top_n_values = [100, 200, 250, 300, 350, 400, 500, 1000, 2000]

	# Loop
	for top_n in top_n_values:
		for filtering_type in ['DE', 'ES', 'unfiltered']:

			# Get outfile
			outfile = outfileRoot.format(**locals())

			# Run
			run_r_job('get_mfuzz_genesets', infiles, outfile, W='00:05', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False, ow=False)

#############################################
########## 4. GMT gene sets
#############################################

@transform('data/perturbseq-regression/rawdata/gmt/*.gmt',
		   regex(r'(.*)/rawdata/gmt/(.*).gmt'),
		   r'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/gmt/\2.tsv')

def formatGmtFiles(infile, outfile):

	# Run
	run_r_job('format_gmt_files', infile, outfile, W='00:05', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False, ow=False)

#############################################
########## 5. Run GSEA
#############################################

def gseaJobs():
	for coefficient_file in glob.glob('data/perturbseq-regression/s03-gsea.dir/01-coefficients/*/*active*.qs'):
		cell_type = os.path.basename(coefficient_file).split('-')[0]
		guide_universe = os.path.basename(coefficient_file).split('-')[-1].replace('.qs', '')

		# GMT collections, scored against every cell type
		geneset_files = glob.glob('data/perturbseq-regression/s03-gsea.dir/02-gene_sets/*mfuzz*/NE*k6*300*.tsv')

		# NE timecourse mfuzz clusters, stage-matched: the ES coefficients are scored
		# against the ES-filtered gene sets and the DE coefficients against the DE-filtered
		# ones, so each stage only sees clusters restricted to genes it can measure.
		geneset_files += glob.glob(f'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/NE_differentiation-gene_clustering_data_var0.3_k7_top300_{cell_type}.tsv')

		for geneset_file in geneset_files:
			geneset_type = os.path.basename(geneset_file).replace('.tsv', '')
			outfile = f'data/perturbseq-regression/s03-gsea.dir/03-results/{cell_type}/{cell_type}-gsea-{geneset_type}-{guide_universe}.tsv'
			yield [(coefficient_file, geneset_file), outfile]

@files(gseaJobs)

def runGSEA(infiles, outfile):

	# Walltime
	W = '06:00' if 'active_guides' in outfile else '150:00'

	# Run
	run_r_job('run_gsea', infiles, outfile, W=W, GB=150, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=False)

#######################################################
#######################################################
########## S4. DEGs
#######################################################
#######################################################

#############################################
########## 1. Melt
#############################################

@transform('data/perturbseq-regression/rawdata/regression_v2/*_coefs.hdf',
		   regex(r'(.*)/(rawdata/.*)/(..)_coefs.hdf'),
		   add_inputs(r'\1/\2/\3_adj_ps.hdf'),#, '/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv'),
		   r'\1/s04-deg_tables.dir/\3/\3-regression.qs')

def getDifferentialGenes(infiles, outfile):
	
	# Run
	run_r_job('get_differential_genes', infiles, outfile, W='00:30', GB=150, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Get DEG counts
#############################################

@transform(getDifferentialGenes,
		   suffix('.qs'),
		   '_deg_count.tsv')

def countDEGs(infile, outfile):
    
	# Run
	run_r_job('count_degs', infile, outfile, W='00:30', GB=150, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################


##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')