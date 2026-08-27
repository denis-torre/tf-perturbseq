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

##### 2. Variables #####

#######################################################
#######################################################
########## S1. Motif-under-peak target genes
#######################################################
#######################################################

#############################################
########## 1. SOX4/Sox11 ES0h motif-under-peak peaks
#############################################

@transform('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak',
		   regex(r'.*/(.*)-genrich.narrowPeak'),
		   add_inputs('data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/Sox11_MA0869.3/beds/Sox11_MA0869.3_all.bed',
					  'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/SOX4_MA0867.3/beds/SOX4_MA0867.3_all.bed'),
		   r'data/sox4-sox11/s01-motif_under_peak.dir/\1-sox4_sox11_motif_under_peak_peaks.tsv')

def getSox4Sox11Es0hMotifUnderPeakPeaks(infiles, outfile):

	# Run
	run_r_job('get_sox4_sox11_es0h_motif_under_peak_peaks', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Multiome-linked target genes
#############################################

@transform(getSox4Sox11Es0hMotifUnderPeakPeaks,
		   regex(r'(.*)/s01-motif_under_peak.dir/(.*)-sox4_sox11_motif_under_peak_peaks.tsv'),
		   add_inputs('data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv',
					  'data/tf-gene-mapping/s04-atac_gene_links.dir/05-multiome_atac_links/ESC_DE-multiome_atac_links.tsv',
					  'data/tf-gene-mapping/s04-atac_gene_links.dir/03-multiome_links/ESC_DE-multiome_links.tsv'),
		   r'\1/s02-multiome_linked_genes.dir/\2-sox4_sox11_motif_under_peak_multiome_linked_genes.tsv')

def getSox4Sox11Es0hMultiomeLinkedPeakGenes(infiles, outfile):

	# Run
	run_r_job('get_sox4_sox11_es0h_multiome_linked_peak_genes', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Write gene set
#############################################

@transform(getSox4Sox11Es0hMultiomeLinkedPeakGenes,
		   regex(r'.*'),
		   'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/sox4_sox11/SOX4_SOX11_ES0h_motif_under_peak_multiome_sig_pos_ES.tsv')

def writeSox4Sox11Es0hMotifTargetGeneSet(infile, outfile):

	# Run
	run_r_job('write_sox4_sox11_es0h_motif_target_gene_set', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4. Filter to ES dKO downregulated genes
#############################################

@subdivide(writeSox4Sox11Es0hMotifTargetGeneSet,
		   regex(r'(.*)/sox4_sox11/(.*).tsv'),
		   add_inputs('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'),
		   r'data/sox4-sox11/s03-dko_down.dir/*.txt',
		   r'data/sox4-sox11/s03-dko_down.dir/\2-dko_down_log2fc{lfc_threshold}.txt')

def filterSox4Sox11Es0hMotifTargetGeneSetDkoDown(infiles, outfiles, outfileRoot):

	# Run
	run_r_job('filter_sox4_sox11_es0h_motif_target_gene_set_dko_down', infiles, outfileRoot, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)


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