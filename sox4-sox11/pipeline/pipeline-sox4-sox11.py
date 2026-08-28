#################################################################
#################################################################
############### SOX4-SOX11 analysis ################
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
r_source = 'pipeline/scripts/sox4-sox11.R'
py_source = 'pipeline/scripts/Sox4Sox11.py'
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
#import Sox4Sox11 as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

#######################################################
#######################################################
########## S1. SOX4/Sox11 ES0h target genes and networks
#######################################################
#######################################################

#############################################
########## 1. ATAC peaks overlapping SOX4/Sox11 binding data (motif or CUT&RUN, per TF)
#############################################

def sox4Sox11AtacPeakOverlapJobs():
	atac_peak_table_file = 'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv'
	genrich_peak_file = 'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak'
	tf_binding_files = {
		('sox4', 'motif'):   'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/SOX4_MA0867.3/beds/SOX4_MA0867.3_all.bed',
		('sox4', 'cutrun'):  'data/sox4-sox11/rawdata/cutrun_peaks/SOX4_clean_peaks.bed',
		('sox11', 'motif'):  'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/Sox11_MA0869.3/beds/Sox11_MA0869.3_all.bed',
		('sox11', 'cutrun'): 'data/sox4-sox11/rawdata/cutrun_peaks/SOX11_clean_peaks.bed',
	}
	for (tf, binding_type), tf_binding_file in sorted(tf_binding_files.items()):
		infiles = [atac_peak_table_file, genrich_peak_file, tf_binding_file]
		outfile = f'data/sox4-sox11/s01-tf_to_atac.dir/ES_0h-{tf}_{binding_type}-tf_to_atac_peak_overlap.tsv'
		yield infiles, outfile

@files(sox4Sox11AtacPeakOverlapJobs)

def getAtacPeaksWithTfOverlap(infiles, outfile):

	# Run
	run_r_job('get_atac_peaks_with_tf_overlap', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. TF-bound ATAC peaks linked to genes (TSS or Multiome linkage)
#############################################

def sox4Sox11TfToGeneJobs():
	tss_bed_file = 'data/tf-gene-mapping/s01-tss_definition.dir/06-tss_windows/ESC_DE-TSS_ranges-at_tss.bed'
	scent_file = 'data/sc-multiome/s04-scent.dir/6-merged/ESC/ESC-scent_merged.tsv'
	linkage_files = {
		'tss':      tss_bed_file,
		'multiome': scent_file,
	}
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	for tf, binding_type in tf_binding_combos:
		tf_to_atac_file = f'data/sox4-sox11/s01-tf_to_atac.dir/ES_0h-{tf}_{binding_type}-tf_to_atac_peak_overlap.tsv'
		for linkage, linkage_file in sorted(linkage_files.items()):
			infiles = [tf_to_atac_file, linkage_file]
			outfile = f'data/sox4-sox11/s02-tf_to_gene.dir/ES_0h-{tf}_{binding_type}-{linkage}-tf_to_gene.tsv'
			yield infiles, outfile

@follows(getAtacPeaksWithTfOverlap)
@files(sox4Sox11TfToGeneJobs)

def getTfToGeneLinks(infiles, outfile):

	# Run
	run_r_job('get_tf_to_gene_links', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
