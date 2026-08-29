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
########## S1. TSS windows
#######################################################
#######################################################

#############################################
########## 1. Fixed +/-500bp TSS windows
#############################################

@files('data/tf-gene-mapping/s01-tss_definition.dir/06-tss_windows/ESC_DE-TSS_ranges-at_tss.bed',
	   'data/sox4-sox11/s01-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-all.bed.gz')

def getTssWindows(infile, outfile):

	# Run
	run_r_job('get_tss_windows', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Restrict windows to ES_0h-accessible regions
#############################################

@transform(getTssWindows,
		   suffix('-all.bed.gz'),
		   add_inputs('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak'),
		   '-accessible.bed.gz')

def getAccessibleTssWindows(infiles, outfile):

	# Run
	run_r_job('get_accessible_tss_windows', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Overlap windows against SOX4/SOX11 binding data (motif or CUT&RUN, per TF)
#############################################

def sox4Sox11TssWindowOverlapJobs():
	window_files = {
		'-all':        'data/sox4-sox11/s01-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-all.bed.gz',
		'-accessible': 'data/sox4-sox11/s01-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-accessible.bed.gz',
	}
	tf_binding_files = {
		('sox4', 'motif'):   'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/SOX4_MA0867.3/beds/SOX4_MA0867.3_all.bed',
		('sox4', 'cutrun'):  'data/sox4-sox11/rawdata/cutrun_peaks/SOX4_clean_peaks.bed',
		('sox11', 'motif'):  'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/Sox11_MA0869.3/beds/Sox11_MA0869.3_all.bed',
		('sox11', 'cutrun'): 'data/sox4-sox11/rawdata/cutrun_peaks/SOX11_clean_peaks.bed',
	}
	for variant, window_file in sorted(window_files.items()):
		for (tf, binding_type), tf_binding_file in sorted(tf_binding_files.items()):
			infiles = [window_file, tf_binding_file]
			outfile = f'data/sox4-sox11/s01-tss_windows.dir/02-overlaps/ES_0h-{tf}_{binding_type}-tss_window_overlap{variant}.tsv'
			yield infiles, outfile

@follows(getAccessibleTssWindows)
@files(sox4Sox11TssWindowOverlapJobs)

def getTssWindowTfOverlap(infiles, outfile):

	# Run
	run_r_job('get_tss_window_tf_overlap', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4. Gene sets (one gene name per line)
#############################################

@transform(getTssWindowTfOverlap,
		   regex(r'(.*)/02-overlaps/(.*)-tss_window_overlap(-all|-accessible).tsv'),
		   r'\1/03-genes/\2-tss_window_geneset\3.txt')

def writeTssWindowGenesets(infile, outfile):

	# Run
	run_r_job('write_tss_window_geneset', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
