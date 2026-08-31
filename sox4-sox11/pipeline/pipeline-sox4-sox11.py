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
########## S1. TSS definition (Ensembl GRCh38.112, CAGE + ATAC two-tier)
#######################################################
#######################################################

#############################################
########## 1. CAGE- and ATAC-supported TSS regions
#############################################

@files(('data/tf-gene-mapping/s01-tss_definition.dir/01-cage/Homo_sapiens.GRCh38.112.cage_best_promoters.tsv',
		'data/tf-gene-mapping/s01-tss_definition.dir/02-atacseq/Homo_sapiens.GRCh38.112.promoters/ES_0h-Homo_sapiens.GRCh38.112.promoters-accessible_promoters.tsv',
		'/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv'),
	   'data/sox4-sox11/s01-tss_definition.dir/ES_0h-TSS_ranges-at_tss.bed')

def defineTssRegions(infiles, outfile):

	# Run
	run_r_job('define_tss_regions', infiles, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. TSS windows
#######################################################
#######################################################

#############################################
########## 1. Fixed +/-500bp TSS windows
#############################################

@follows(defineTssRegions)
@files('data/sox4-sox11/s01-tss_definition.dir/ES_0h-TSS_ranges-at_tss.bed',
	   'data/sox4-sox11/s02-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-all.bed.gz')

def getTssWindows(infile, outfile):

	# Run
	run_r_job('get_tss_windows', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Restrict windows to ES_0h-accessible regions
#############################################

@transform(getTssWindows,
		   suffix('-all.bed.gz'),
		   add_inputs('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak'),
		   '-accessible.bed.gz')

def getAccessibleTssWindows(infiles, outfile):

	# Run
	run_r_job('get_accessible_tss_windows', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Overlap windows against SOX4/SOX11 binding data (motif or CUT&RUN, per TF)
#############################################

def sox4Sox11TssWindowOverlapJobs():
	window_files = {
		'-all':        'data/sox4-sox11/s02-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-all.bed.gz',
		'-accessible': 'data/sox4-sox11/s02-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-accessible.bed.gz',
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
			outfile = f'data/sox4-sox11/s02-tss_windows.dir/02-overlaps/ES_0h-{tf}_{binding_type}-tss_window_overlap{variant}.tsv'
			yield infiles, outfile

@follows(getAccessibleTssWindows)
@files(sox4Sox11TssWindowOverlapJobs)

def getTssWindowTfOverlap(infiles, outfile):

	# Run
	run_r_job('get_tss_window_tf_overlap', infiles, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Gene sets (gene_id + gene_name per gene)
#############################################

@transform(getTssWindowTfOverlap,
		   regex(r'(.*)/02-overlaps/(.*)-tss_window_overlap(-all|-accessible).tsv'),
		   r'\1/03-genes/\2-tss_window_geneset\3.tsv')

def writeTssWindowGenesets(infile, outfile):

	# Run
	run_r_job('write_tss_window_geneset', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Merged gene sets (SOX4+SOX11 union, per binding type)
#############################################

def sox4Sox11MergeTssWindowGenesetJobs():
	binding_types = ['motif', 'cutrun']
	variants = ['-all', '-accessible']
	for binding_type in binding_types:
		for variant in variants:
			sox4_file  = f'data/sox4-sox11/s02-tss_windows.dir/03-genes/ES_0h-sox4_{binding_type}-tss_window_geneset{variant}.tsv'
			sox11_file = f'data/sox4-sox11/s02-tss_windows.dir/03-genes/ES_0h-sox11_{binding_type}-tss_window_geneset{variant}.tsv'
			outfile = f'data/sox4-sox11/s02-tss_windows.dir/03-genes/ES_0h-{binding_type}_merged-tss_window_geneset{variant}.tsv'
			yield [sox4_file, sox11_file], outfile

@follows(writeTssWindowGenesets)
@files(sox4Sox11MergeTssWindowGenesetJobs)

def mergeTssWindowGenesets(infiles, outfile):

	# Run
	run_r_job('merge_gene_lists', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 6. Background genes (any TOBIAS motif footprint, all TFs)
#############################################

def sox4Sox11TssWindowBackgroundJobs():
	window_files = {
		'-all':        'data/sox4-sox11/s02-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-all.bed.gz',
		'-accessible': 'data/sox4-sox11/s02-tss_windows.dir/01-regions/ES_0h-tss_window_500bp-accessible.bed.gz',
	}
	tobias_dir = 'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h'
	for variant, window_file in sorted(window_files.items()):
		infiles = [window_file, tobias_dir]
		outfile = f'data/sox4-sox11/s02-tss_windows.dir/04-background/ES_0h-tss_window_background{variant}.tsv'
		yield infiles, outfile

@follows(getAccessibleTssWindows)
@files(sox4Sox11TssWindowBackgroundJobs)

def getTssWindowBackground(infiles, outfile):

	# Run
	run_r_job('get_tss_window_background', infiles, outfile, W='01:00', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 7. GO Biological Process enrichment (gprofiler, run twice - pure Ensembl ID vs symbol+ID fallback)
#############################################

@follows(writeTssWindowGenesets, mergeTssWindowGenesets, getTssWindowBackground)
@subdivide('data/sox4-sox11/s02-tss_windows.dir/03-genes/*-tss_window_geneset*.tsv',
		   regex(r'(.*)/03-genes/(.*)-tss_window_geneset(-all|-accessible).tsv'),
		   add_inputs(r'\1/04-background/ES_0h-tss_window_background\3.tsv'),
		   r'\1/05-gprofiler/\2-tss_window-gprofiler_go_bp\3-*.tsv',
		   r'\1/05-gprofiler/\2-tss_window-gprofiler_go_bp\3-{id_mode}.tsv')

def runGprofilerGoBp(infiles, outfiles, outfileRoot):

	# Run
	run_r_job('run_gprofiler_go_bp', infiles, outfileRoot, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 8. clusterProfiler GO:BP enrichResult objects (saved as .rds for reuse: emapplot, treeplot, cnetplot, ...)
#############################################

@follows(writeTssWindowGenesets, mergeTssWindowGenesets, getTssWindowBackground)
@transform('data/sox4-sox11/s02-tss_windows.dir/03-genes/*-tss_window_geneset*.tsv',
		   regex(r'(.*)/03-genes/(.*)-tss_window_geneset(-all|-accessible).tsv'),
		   add_inputs(r'\1/04-background/ES_0h-tss_window_background\3.tsv'),
		   r'\1/08-clusterprofiler/\2-tss_window-clusterprofiler_go_bp\3.rds')

def runClusterProfilerGoBp(infiles, outfile):

	# Run
	run_r_job('run_clusterprofiler_go_bp', infiles, outfile, W='00:20', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 9. Lollipop charts (top 50 terms by FDR)
#############################################

@transform(runGprofilerGoBp,
		   regex(r'(.*)/05-gprofiler/(.*).tsv'),
		   r'\1/06-lollipop_charts/\2.pdf')

def plotGprofilerLollipop(infile, outfile):

	# Run
	run_r_job('plot_gprofiler_lollipop', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 10. TF-target enrichment/depletion in ES dKO differential expression
#############################################

def sox4Sox11DkoEnrichmentInfiles():
	de_file = 'data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	binding_types = ['motif', 'cutrun']
	variants = ['-all', '-accessible']
	geneset_files = []
	for tf, binding_type in tf_binding_combos:
		for variant in variants:
			geneset_files.append(f'data/sox4-sox11/s02-tss_windows.dir/03-genes/ES_0h-{tf}_{binding_type}-tss_window_geneset{variant}.tsv')
	for binding_type in binding_types:
		for variant in variants:
			geneset_files.append(f'data/sox4-sox11/s02-tss_windows.dir/03-genes/ES_0h-{binding_type}_merged-tss_window_geneset{variant}.tsv')
	return [de_file] + geneset_files

@follows(writeTssWindowGenesets, mergeTssWindowGenesets)
@merge(sox4Sox11DkoEnrichmentInfiles(),
	   'data/sox4-sox11/s02-tss_windows.dir/07-differential_expression/ES_0h-dko_target_enrichment.tsv')

def testDkoTargetEnrichment(infiles, outfile):

	# Run
	run_r_job('test_dko_target_enrichment', infiles, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 11. TF-target enrichment/depletion vs the non-differential gene set only
#############################################

@follows(writeTssWindowGenesets, mergeTssWindowGenesets)
@merge(sox4Sox11DkoEnrichmentInfiles(),
	   'data/sox4-sox11/s02-tss_windows.dir/07-differential_expression/ES_0h-dko_target_enrichment_vs_nonde.tsv')

def testDkoTargetEnrichmentVsNonDe(infiles, outfile):

	# Run
	run_r_job('test_dko_target_enrichment_vs_nonde', infiles, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
