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

#############################################
########## 3. Gene sets and backgrounds (s05-genesets.dir/01-split, 02-merged_level1, 03-merged_level2, 04-backgrounds)
#############################################

##### 3.1 Split gene sets (one per TF x binding type x linkage combination) #####

def sox4Sox11GenesetJobs():
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	linkages = ['tss', 'multiome']
	for tf, binding_type in tf_binding_combos:
		for linkage in linkages:
			infile = f'data/sox4-sox11/s02-tf_to_gene.dir/ES_0h-{tf}_{binding_type}-{linkage}-tf_to_gene.tsv'
			outfile = f'data/sox4-sox11/s05-genesets.dir/01-split/ES_0h-{tf}_{binding_type}-{linkage}-geneset.txt'
			yield infile, outfile

@follows(getTfToGeneLinks)
@files(sox4Sox11GenesetJobs)

def writeTfToGeneGenesets(infile, outfile):

	# Run
	run_r_job('write_tf_to_gene_geneset', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 3.2 Merged level 1: SOX4+SOX11 combined (per binding type x linkage) #####

def sox4Sox11MergeTfGenesetsJobs():
	binding_types = ['motif', 'cutrun']
	linkages = ['tss', 'multiome']
	for binding_type in binding_types:
		for linkage in linkages:
			sox4_geneset_file = f'data/sox4-sox11/s05-genesets.dir/01-split/ES_0h-sox4_{binding_type}-{linkage}-geneset.txt'
			sox11_geneset_file = f'data/sox4-sox11/s05-genesets.dir/01-split/ES_0h-sox11_{binding_type}-{linkage}-geneset.txt'
			infiles = [sox4_geneset_file, sox11_geneset_file]
			outfile = f'data/sox4-sox11/s05-genesets.dir/02-merged_level1/ES_0h-{binding_type}-{linkage}-merged_geneset.txt'
			yield infiles, outfile

@follows(writeTfToGeneGenesets)
@files(sox4Sox11MergeTfGenesetsJobs)

def mergeTfGenesets(infiles, outfile):

	# Run
	run_r_job('merge_gene_lists', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 3.3 Merged level 2: TSS+Multiome combined (per binding type) #####

def sox4Sox11MergeLinkageGenesetsJobs():
	binding_types = ['motif', 'cutrun']
	for binding_type in binding_types:
		tss_geneset_file = f'data/sox4-sox11/s05-genesets.dir/02-merged_level1/ES_0h-{binding_type}-tss-merged_geneset.txt'
		multiome_geneset_file = f'data/sox4-sox11/s05-genesets.dir/02-merged_level1/ES_0h-{binding_type}-multiome-merged_geneset.txt'
		infiles = [tss_geneset_file, multiome_geneset_file]
		outfile = f'data/sox4-sox11/s05-genesets.dir/03-merged_level2/ES_0h-{binding_type}-merged_linkage_geneset.txt'
		yield infiles, outfile

@follows(mergeTfGenesets)
@files(sox4Sox11MergeLinkageGenesetsJobs)

def mergeLinkageGenesets(infiles, outfile):

	# Run
	run_r_job('merge_gene_lists', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 3.4 Background gene sets (TSS, Multiome, and merged, TF-agnostic) #####

def sox4Sox11BackgroundJobs():
	atac_peak_table_file = 'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv'
	genrich_peak_file = 'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak'
	tss_bed_file = 'data/tf-gene-mapping/s01-tss_definition.dir/06-tss_windows/ESC_DE-TSS_ranges-at_tss.bed'
	scent_file = 'data/sc-multiome/s04-scent.dir/6-merged/ESC/ESC-scent_merged.tsv'
	background_infiles = {
		'tss':      [atac_peak_table_file, genrich_peak_file, tss_bed_file],
		'multiome': [scent_file],
	}
	for linkage, infiles in sorted(background_infiles.items()):
		outfile = f'data/sox4-sox11/s05-genesets.dir/04-backgrounds/ES_0h-{linkage}-background.txt'
		yield infiles, outfile

@files(sox4Sox11BackgroundJobs)

def writeTfToGeneBackgrounds(infiles, outfile):

	# Run
	run_r_job('write_tf_to_gene_background', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

def sox4Sox11MergeLinkageBackgroundJobs():
	tss_background_file = 'data/sox4-sox11/s05-genesets.dir/04-backgrounds/ES_0h-tss-background.txt'
	multiome_background_file = 'data/sox4-sox11/s05-genesets.dir/04-backgrounds/ES_0h-multiome-background.txt'
	infiles = [tss_background_file, multiome_background_file]
	outfile = 'data/sox4-sox11/s05-genesets.dir/04-backgrounds/ES_0h-merged_linkage-background.txt'
	yield infiles, outfile

@follows(writeTfToGeneBackgrounds)
@files(sox4Sox11MergeLinkageBackgroundJobs)

def mergeLinkageBackground(infiles, outfile):

	# Run
	run_r_job('merge_gene_lists', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4. GO Biological Process enrichment (gprofiler, s06-gprofiler.dir)
#############################################

def sox4Sox11GprofilerJobs():
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	binding_types = ['motif', 'cutrun']
	linkages = ['tss', 'multiome']

	geneset_background_outfile = []

	# 01-split: per TF x binding type x linkage
	for tf, binding_type in tf_binding_combos:
		for linkage in linkages:
			geneset_file = f'data/sox4-sox11/s05-genesets.dir/01-split/ES_0h-{tf}_{binding_type}-{linkage}-geneset.txt'
			background_file = f'data/sox4-sox11/s05-genesets.dir/04-backgrounds/ES_0h-{linkage}-background.txt'
			outfile = f'data/sox4-sox11/s06-gprofiler.dir/ES_0h-{tf}_{binding_type}-{linkage}-gprofiler_go_bp.tsv'
			geneset_background_outfile.append((geneset_file, background_file, outfile))

	# 02-merged_level1: SOX4+SOX11 merged, per binding type x linkage
	for binding_type in binding_types:
		for linkage in linkages:
			geneset_file = f'data/sox4-sox11/s05-genesets.dir/02-merged_level1/ES_0h-{binding_type}-{linkage}-merged_geneset.txt'
			background_file = f'data/sox4-sox11/s05-genesets.dir/04-backgrounds/ES_0h-{linkage}-background.txt'
			outfile = f'data/sox4-sox11/s06-gprofiler.dir/ES_0h-{binding_type}-{linkage}-merged-gprofiler_go_bp.tsv'
			geneset_background_outfile.append((geneset_file, background_file, outfile))

	# 03-merged_level2: TSS+Multiome merged, per binding type
	for binding_type in binding_types:
		geneset_file = f'data/sox4-sox11/s05-genesets.dir/03-merged_level2/ES_0h-{binding_type}-merged_linkage_geneset.txt'
		background_file = 'data/sox4-sox11/s05-genesets.dir/04-backgrounds/ES_0h-merged_linkage-background.txt'
		outfile = f'data/sox4-sox11/s06-gprofiler.dir/ES_0h-{binding_type}-merged_linkage-gprofiler_go_bp.tsv'
		geneset_background_outfile.append((geneset_file, background_file, outfile))

	for geneset_file, background_file, outfile in geneset_background_outfile:
		infiles = [geneset_file, background_file]
		yield infiles, outfile

@follows(mergeLinkageGenesets, mergeLinkageBackground)
@files(sox4Sox11GprofilerJobs)

def runGprofilerGoBp(infiles, outfile):

	# Run
	run_r_job('run_gprofiler_go_bp', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 5. TF-target enrichment/depletion in ES dKO differential expression
#############################################

def sox4Sox11DkoEnrichmentJobs():
	de_file = 'data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	binding_types = ['motif', 'cutrun']
	linkages = ['tss', 'multiome']

	geneset_files = []
	for tf, binding_type in tf_binding_combos:
		for linkage in linkages:
			geneset_files.append(f'data/sox4-sox11/s05-genesets.dir/01-split/ES_0h-{tf}_{binding_type}-{linkage}-geneset.txt')
	for binding_type in binding_types:
		for linkage in linkages:
			geneset_files.append(f'data/sox4-sox11/s05-genesets.dir/02-merged_level1/ES_0h-{binding_type}-{linkage}-merged_geneset.txt')
	for binding_type in binding_types:
		geneset_files.append(f'data/sox4-sox11/s05-genesets.dir/03-merged_level2/ES_0h-{binding_type}-merged_linkage_geneset.txt')

	infiles = [de_file] + geneset_files
	outfile = 'data/sox4-sox11/s07-differential_expression.dir/ES_0h-dko_target_enrichment.tsv'
	yield infiles, outfile

@follows(mergeLinkageGenesets)
@files(sox4Sox11DkoEnrichmentJobs)

def testDkoTargetEnrichment(infiles, outfile):

	# Run
	run_r_job('test_dko_target_enrichment', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. Fixed +/-500bp TSS-window TF binding overlap (width-confound-free)
#######################################################
#######################################################

##### 1. Extract fixed TSS windows #####

def sox4Sox11TssWindowJobs():
	yield 'data/tf-gene-mapping/s01-tss_definition.dir/06-tss_windows/ESC_DE-TSS_ranges-at_tss.bed', \
	      'data/sox4-sox11/s08-tss_window.dir/01-regions/ES_0h-tss_window_500bp.tsv'

@files(sox4Sox11TssWindowJobs)

def getTssWindows(infile, outfile):

	# Run
	run_r_job('get_tss_windows', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 2. Overlap fixed windows against raw TF binding data #####

def sox4Sox11TssWindowOverlapJobs():
	region_file = 'data/sox4-sox11/s08-tss_window.dir/01-regions/ES_0h-tss_window_500bp.tsv'
	tf_binding_files = {
		('sox4', 'motif'):   'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/SOX4_MA0867.3/beds/SOX4_MA0867.3_all.bed',
		('sox4', 'cutrun'):  'data/sox4-sox11/rawdata/cutrun_peaks/SOX4_clean_peaks.bed',
		('sox11', 'motif'):  'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/Sox11_MA0869.3/beds/Sox11_MA0869.3_all.bed',
		('sox11', 'cutrun'): 'data/sox4-sox11/rawdata/cutrun_peaks/SOX11_clean_peaks.bed',
	}
	for (tf, binding_type), tf_binding_file in sorted(tf_binding_files.items()):
		infiles = [region_file, tf_binding_file]
		outfile = f'data/sox4-sox11/s08-tss_window.dir/02-overlaps/ES_0h-{tf}_{binding_type}-tss_window_overlap.tsv'
		yield infiles, outfile

@follows(getTssWindows)
@files(sox4Sox11TssWindowOverlapJobs)

def getTssWindowTfOverlap(infiles, outfile):

	# Run
	run_r_job('get_tss_window_tf_overlap', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 3. Gene sets #####

def sox4Sox11TssWindowGenesetJobs():
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	for tf, binding_type in tf_binding_combos:
		infile = f'data/sox4-sox11/s08-tss_window.dir/02-overlaps/ES_0h-{tf}_{binding_type}-tss_window_overlap.tsv'
		outfile = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{tf}_{binding_type}-tss_window_geneset.txt'
		yield infile, outfile

@follows(getTssWindowTfOverlap)
@files(sox4Sox11TssWindowGenesetJobs)

def writeTssWindowGenesets(infile, outfile):

	# Run
	run_r_job('write_tf_to_gene_geneset', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 4. Background (all genes, no accessibility gate) #####

def sox4Sox11TssWindowBackgroundJobs():
	yield 'data/sox4-sox11/s08-tss_window.dir/01-regions/ES_0h-tss_window_500bp.tsv', \
	      'data/sox4-sox11/s08-tss_window.dir/04-backgrounds/ES_0h-tss_window-background.txt'

@follows(getTssWindows)
@files(sox4Sox11TssWindowBackgroundJobs)

def writeTssWindowBackground(infile, outfile):

	# Run
	run_r_job('write_tf_to_gene_geneset', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 5. GO:BP enrichment #####

def sox4Sox11TssWindowGprofilerJobs():
	background_file = 'data/sox4-sox11/s08-tss_window.dir/04-backgrounds/ES_0h-tss_window-background.txt'
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	for tf, binding_type in tf_binding_combos:
		geneset_file = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{tf}_{binding_type}-tss_window_geneset.txt'
		outfile = f'data/sox4-sox11/s09-tss_window_gprofiler.dir/ES_0h-{tf}_{binding_type}-tss_window-gprofiler_go_bp.tsv'
		yield [geneset_file, background_file], outfile

@follows(writeTssWindowGenesets, writeTssWindowBackground)
@files(sox4Sox11TssWindowGprofilerJobs)

def runGprofilerGoBpTssWindow(infiles, outfile):

	# Run
	run_r_job('run_gprofiler_go_bp', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 6. dKO differential-expression target enrichment #####

def sox4Sox11TssWindowDkoEnrichmentJobs():
	de_file = 'data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	geneset_files = [f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{tf}_{binding_type}-tss_window_geneset.txt'
	                 for tf, binding_type in tf_binding_combos]
	infiles = [de_file] + geneset_files
	outfile = 'data/sox4-sox11/s10-tss_window_differential_expression.dir/ES_0h-tss_window-dko_target_enrichment.tsv'
	yield infiles, outfile

@follows(writeTssWindowGenesets)
@files(sox4Sox11TssWindowDkoEnrichmentJobs)

def testDkoTargetEnrichmentTssWindow(infiles, outfile):

	# Run
	run_r_job('test_dko_target_enrichment', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 1b. Restrict fixed TSS windows to ES_0h-accessible ones #####

def sox4Sox11AccessibleTssWindowJobs():
	region_file = 'data/sox4-sox11/s08-tss_window.dir/01-regions/ES_0h-tss_window_500bp.tsv'
	genrich_file = 'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak'
	outfile = 'data/sox4-sox11/s08-tss_window.dir/01-regions/ES_0h-tss_window_500bp-accessible.tsv'
	yield [region_file, genrich_file], outfile

@follows(getTssWindows)
@files(sox4Sox11AccessibleTssWindowJobs)

def getAccessibleTssWindows(infiles, outfile):

	# Run
	run_r_job('get_accessible_tss_windows', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 2b. Overlap accessible fixed windows against raw TF binding data #####

def sox4Sox11TssWindowOverlapAccessibleJobs():
	region_file = 'data/sox4-sox11/s08-tss_window.dir/01-regions/ES_0h-tss_window_500bp-accessible.tsv'
	tf_binding_files = {
		('sox4', 'motif'):   'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/SOX4_MA0867.3/beds/SOX4_MA0867.3_all.bed',
		('sox4', 'cutrun'):  'data/sox4-sox11/rawdata/cutrun_peaks/SOX4_clean_peaks.bed',
		('sox11', 'motif'):  'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/Sox11_MA0869.3/beds/Sox11_MA0869.3_all.bed',
		('sox11', 'cutrun'): 'data/sox4-sox11/rawdata/cutrun_peaks/SOX11_clean_peaks.bed',
	}
	for (tf, binding_type), tf_binding_file in sorted(tf_binding_files.items()):
		infiles = [region_file, tf_binding_file]
		outfile = f'data/sox4-sox11/s08-tss_window.dir/02-overlaps/ES_0h-{tf}_{binding_type}-tss_window_overlap-accessible.tsv'
		yield infiles, outfile

@follows(getAccessibleTssWindows)
@files(sox4Sox11TssWindowOverlapAccessibleJobs)

def getTssWindowTfOverlapAccessible(infiles, outfile):

	# Run
	run_r_job('get_tss_window_tf_overlap', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 3b. Gene sets (accessible) #####

def sox4Sox11TssWindowGenesetAccessibleJobs():
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	for tf, binding_type in tf_binding_combos:
		infile = f'data/sox4-sox11/s08-tss_window.dir/02-overlaps/ES_0h-{tf}_{binding_type}-tss_window_overlap-accessible.tsv'
		outfile = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{tf}_{binding_type}-tss_window_geneset-accessible.txt'
		yield infile, outfile

@follows(getTssWindowTfOverlapAccessible)
@files(sox4Sox11TssWindowGenesetAccessibleJobs)

def writeTssWindowGenesetsAccessible(infile, outfile):

	# Run
	run_r_job('write_tf_to_gene_geneset', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 4b. Background (accessible) #####

def sox4Sox11TssWindowBackgroundAccessibleJobs():
	yield 'data/sox4-sox11/s08-tss_window.dir/01-regions/ES_0h-tss_window_500bp-accessible.tsv', \
	      'data/sox4-sox11/s08-tss_window.dir/04-backgrounds/ES_0h-tss_window-background-accessible.txt'

@follows(getAccessibleTssWindows)
@files(sox4Sox11TssWindowBackgroundAccessibleJobs)

def writeTssWindowBackgroundAccessible(infile, outfile):

	# Run
	run_r_job('write_tf_to_gene_geneset', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 5b. GO:BP enrichment (accessible) #####

def sox4Sox11TssWindowGprofilerAccessibleJobs():
	background_file = 'data/sox4-sox11/s08-tss_window.dir/04-backgrounds/ES_0h-tss_window-background-accessible.txt'
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	for tf, binding_type in tf_binding_combos:
		geneset_file = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{tf}_{binding_type}-tss_window_geneset-accessible.txt'
		outfile = f'data/sox4-sox11/s09-tss_window_gprofiler.dir/ES_0h-{tf}_{binding_type}-tss_window-gprofiler_go_bp-accessible.tsv'
		yield [geneset_file, background_file], outfile

@follows(writeTssWindowGenesetsAccessible, writeTssWindowBackgroundAccessible)
@files(sox4Sox11TssWindowGprofilerAccessibleJobs)

def runGprofilerGoBpTssWindowAccessible(infiles, outfile):

	# Run
	run_r_job('run_gprofiler_go_bp', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 6b. dKO differential-expression target enrichment (accessible) #####

def sox4Sox11TssWindowDkoEnrichmentAccessibleJobs():
	de_file = 'data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'
	tf_binding_combos = [('sox4', 'motif'), ('sox4', 'cutrun'), ('sox11', 'motif'), ('sox11', 'cutrun')]
	geneset_files = [f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{tf}_{binding_type}-tss_window_geneset-accessible.txt'
	                 for tf, binding_type in tf_binding_combos]
	infiles = [de_file] + geneset_files
	outfile = 'data/sox4-sox11/s10-tss_window_differential_expression.dir/ES_0h-tss_window-dko_target_enrichment-accessible.tsv'
	yield infiles, outfile

@follows(writeTssWindowGenesetsAccessible)
@files(sox4Sox11TssWindowDkoEnrichmentAccessibleJobs)

def testDkoTargetEnrichmentTssWindowAccessible(infiles, outfile):

	# Run
	run_r_job('test_dko_target_enrichment', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 3c. Merged (SOX4+SOX11) gene sets #####

def sox4Sox11TssWindowMergedGenesetJobs():
	binding_types = ['motif', 'cutrun']
	variants = ['', '-accessible']
	for variant in variants:
		for binding_type in binding_types:
			sox4_file  = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-sox4_{binding_type}-tss_window_geneset{variant}.txt'
			sox11_file = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-sox11_{binding_type}-tss_window_geneset{variant}.txt'
			outfile = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{binding_type}-tss_window_merged_geneset{variant}.txt'
			yield [sox4_file, sox11_file], outfile

@follows(writeTssWindowGenesets, writeTssWindowGenesetsAccessible)
@files(sox4Sox11TssWindowMergedGenesetJobs)

def mergeTssWindowGenesets(infiles, outfile):

	# Run
	run_r_job('merge_gene_lists', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 5b/c. GO:BP enrichment (merged) #####

def sox4Sox11TssWindowMergedGprofilerJobs():
	binding_types = ['motif', 'cutrun']
	background_files = {'': 'ES_0h-tss_window-background.txt', '-accessible': 'ES_0h-tss_window-background-accessible.txt'}
	for variant, bg_name in background_files.items():
		background_file = f'data/sox4-sox11/s08-tss_window.dir/04-backgrounds/{bg_name}'
		for binding_type in binding_types:
			geneset_file = f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{binding_type}-tss_window_merged_geneset{variant}.txt'
			outfile = f'data/sox4-sox11/s09-tss_window_gprofiler.dir/ES_0h-{binding_type}-tss_window_merged-gprofiler_go_bp{variant}.tsv'
			yield [geneset_file, background_file], outfile

@follows(mergeTssWindowGenesets)
@files(sox4Sox11TssWindowMergedGprofilerJobs)

def runGprofilerGoBpTssWindowMerged(infiles, outfile):

	# Run
	run_r_job('run_gprofiler_go_bp', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##### 6b/c. dKO differential-expression target enrichment (merged) #####

def sox4Sox11TssWindowMergedDkoEnrichmentJobs():
	de_file = 'data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'
	binding_types = ['motif', 'cutrun']
	for variant in ['', '-accessible']:
		geneset_files = [f'data/sox4-sox11/s08-tss_window.dir/03-genesets/ES_0h-{bt}-tss_window_merged_geneset{variant}.txt' for bt in binding_types]
		infiles = [de_file] + geneset_files
		outfile = f'data/sox4-sox11/s10-tss_window_differential_expression.dir/ES_0h-tss_window_merged-dko_target_enrichment{variant}.tsv'
		yield infiles, outfile

@follows(mergeTssWindowGenesets)
@files(sox4Sox11TssWindowMergedDkoEnrichmentJobs)

def testDkoTargetEnrichmentTssWindowMerged(infiles, outfile):

	# Run
	run_r_job('test_dko_target_enrichment', infiles, outfile, W='00:10', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
