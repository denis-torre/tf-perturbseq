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
#######################################################
########## S3. Multiome linking
#######################################################
#######################################################

#############################################
########## 1. ES_0h Genrich ATAC peaks overlapping a SOX4 or SOX11 motif (per-TF flags)
#############################################

@files(('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak',
		'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/SOX4_MA0867.3/beds/SOX4_MA0867.3_all.bed',
		'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/Sox11_MA0869.3/beds/Sox11_MA0869.3_all.bed'),
	   'data/sox4-sox11/s03-multiome_linking.dir/01-genrich_motif_peaks/ES_0h-genrich_motif_peaks.tsv')

def getGenrichMotifPeaks(infiles, outfile):

	# Run
	run_r_job('get_genrich_motif_peaks', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. ES-stage, significant, positive multiome peak-gene links, and their peak coordinates
#############################################

@files('data/sc-multiome/s04-scent.dir/6-merged/ESC/ESC-scent_merged.tsv',
	   'data/sox4-sox11/s03-multiome_linking.dir/02-multiome_sig_peaks/ES_0h-multiome_links-positive_sig.tsv')

def getSigPositiveMultiomeLinks(infile, outfile):

	# Run
	run_r_job('get_sig_positive_multiome_links', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

@follows(getSigPositiveMultiomeLinks)
@files('data/sox4-sox11/s03-multiome_linking.dir/02-multiome_sig_peaks/ES_0h-multiome_links-positive_sig.tsv',
	   'data/sox4-sox11/s03-multiome_linking.dir/02-multiome_sig_peaks/ES_0h-multiome_links-positive_sig-peaks.tsv')

def getSigPositiveMultiomePeaks(infile, outfile):

	# Run
	run_r_job('get_sig_positive_multiome_peaks', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Overlap the Genrich/motif peaks against the significant multiome peaks (every overlapping pair kept)
#############################################

@follows(getGenrichMotifPeaks, getSigPositiveMultiomePeaks)
@files(('data/sox4-sox11/s03-multiome_linking.dir/01-genrich_motif_peaks/ES_0h-genrich_motif_peaks.tsv',
		'data/sox4-sox11/s03-multiome_linking.dir/02-multiome_sig_peaks/ES_0h-multiome_links-positive_sig-peaks.tsv'),
	   'data/sox4-sox11/s03-multiome_linking.dir/03-peak_overlaps/ES_0h-genrich_multiome_peak_overlap.tsv')

def getGenrichMultiomePeakOverlap(infiles, outfile):

	# Run
	run_r_job('get_genrich_multiome_peak_overlap', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Distribution of overlap bp amount across all kept pairs
#############################################

@transform(getGenrichMultiomePeakOverlap,
		   regex(r'(.*)/03-peak_overlaps/(.*)_peak_overlap.tsv'),
		   r'\1/03-peak_overlaps/\2_peak_overlap_bp_distribution.pdf')

def plotGenrichMultiomePeakOverlapDistribution(infile, outfile):

	# Run
	run_r_job('plot_genrich_multiome_peak_overlap_distribution', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Genrich peak -> gene links (every overlapping (Genrich peak, multiome peak, gene) triple kept)
#############################################

@follows(getGenrichMotifPeaks, getSigPositiveMultiomeLinks, getGenrichMultiomePeakOverlap)
@files(('data/sox4-sox11/s03-multiome_linking.dir/03-peak_overlaps/ES_0h-genrich_multiome_peak_overlap.tsv',
		'data/sox4-sox11/s03-multiome_linking.dir/01-genrich_motif_peaks/ES_0h-genrich_motif_peaks.tsv',
		'data/sox4-sox11/s03-multiome_linking.dir/02-multiome_sig_peaks/ES_0h-multiome_links-positive_sig.tsv'),
	   'data/sox4-sox11/s03-multiome_linking.dir/04-gene_links/ES_0h-genrich_peak_gene_links.tsv')

def getGenrichPeakGeneLinks(infiles, outfile):

	# Run
	run_r_job('get_genrich_peak_gene_links', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 6. Final deduplicated gene list, by motif category
#############################################

@transform(getGenrichPeakGeneLinks,
		   regex(r'(.*)/04-gene_links/(.*)-genrich_peak_gene_links.tsv'),
		   r'\1/05-genes/\2-multiome_sox_target_genes.tsv')

def writeMultiomeSoxTargetGenes(infile, outfile):

	# Run
	run_r_job('write_multiome_sox_target_genes', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 7. ES dKO DESeq2 results, annotated with multiome SOX linkage
#############################################

@follows(writeMultiomeSoxTargetGenes)
@files(('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv',
		'data/sox4-sox11/s03-multiome_linking.dir/05-genes/ES_0h-multiome_sox_target_genes.tsv'),
	   'data/sox4-sox11/s03-multiome_linking.dir/06-differential_expression/ES_0h-dko_multiome_sox_annotated.tsv')

def annotateDkoDeWithMultiomeLinks(infiles, outfile):

	# Run
	run_r_job('annotate_dko_de_with_multiome_links', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 8. Candidate SOX4/SOX11 targets: significantly downregulated, multiome-linked genes, at several log2FC thresholds
#############################################

def sox4Sox11CandidateTargetJobs():
	de_file = 'data/sox4-sox11/s03-multiome_linking.dir/06-differential_expression/ES_0h-dko_multiome_sox_annotated.tsv'
	lfc_thresholds = [0, -0.5, -1, -1.5]
	for lfc_threshold in lfc_thresholds:
		label = str(lfc_threshold).replace('-', 'neg').replace('.', '_')
		outfile = f'data/sox4-sox11/s03-multiome_linking.dir/07-candidate_targets/ES_0h-candidate_targets-log2fc_lt_{label}.tsv'
		yield de_file, outfile, lfc_threshold

@follows(annotateDkoDeWithMultiomeLinks)
@files(sox4Sox11CandidateTargetJobs)

def getCandidateTargets(infile, outfile, lfc_threshold):

	# Run
	run_r_job('get_candidate_targets', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[lfc_threshold])

#############################################
########## 9. TF -> Genrich peak -> gene network, per log2FC threshold (Kamada-Kawai layout, Cytoscape export)
#############################################

@transform(getCandidateTargets,
		   regex(r'(.*)/07-candidate_targets/(.*)-candidate_targets-(log2fc_lt_.*).tsv'),
		   add_inputs(r'\1/04-gene_links/\2-genrich_peak_gene_links.tsv',
					  r'\1/01-genrich_motif_peaks/\2-genrich_motif_peaks.tsv'),
		   r'\1/08-network/\3/\2-tf_target_network-nodes.tsv')

def makeTfTargetNetwork(infiles, outfile):

	# Run
	run_r_job('make_tf_target_network', infiles, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S4. CUT&RUN linking
#######################################################
#######################################################

#############################################
########## 1. ES_0h Genrich ATAC peaks overlapping a SOX4 or SOX11 CUT&RUN peak (per-TF flags)
#############################################

@files(('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak',
		'data/sox4-sox11/rawdata/cutrun_peaks/SOX4_clean_peaks.bed',
		'data/sox4-sox11/rawdata/cutrun_peaks/SOX11_clean_peaks.bed'),
	   'data/sox4-sox11/s04-cutrun_linking.dir/01-genrich_cutrun_peaks/ES_0h-genrich_cutrun_peaks.tsv')

def getGenrichCutrunPeaks(infiles, outfile):

	# Run
	run_r_job('get_genrich_cutrun_peaks', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Overlap the Genrich/CUT&RUN peaks against the significant multiome peaks (reusing the S3 sig-peaks table)
#############################################

@follows(getGenrichCutrunPeaks)
@files(('data/sox4-sox11/s04-cutrun_linking.dir/01-genrich_cutrun_peaks/ES_0h-genrich_cutrun_peaks.tsv',
		'data/sox4-sox11/s03-multiome_linking.dir/02-multiome_sig_peaks/ES_0h-multiome_links-positive_sig-peaks.tsv'),
	   'data/sox4-sox11/s04-cutrun_linking.dir/02-peak_overlaps/ES_0h-genrich_cutrun_multiome_peak_overlap.tsv')

def getGenrichCutrunMultiomePeakOverlap(infiles, outfile):

	# Run
	run_r_job('get_genrich_cutrun_multiome_peak_overlap', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Distribution of overlap bp amount and %-of-multiome-peak-covered, across all kept pairs
#############################################

@transform(getGenrichCutrunMultiomePeakOverlap,
		   regex(r'(.*)/02-peak_overlaps/(.*)_peak_overlap.tsv'),
		   r'\1/02-peak_overlaps/\2_peak_overlap_bp_distribution.pdf')

def plotGenrichCutrunMultiomePeakOverlapDistribution(infile, outfile):

	# Run
	run_r_job('plot_genrich_cutrun_multiome_peak_overlap_distribution', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Genrich peak -> gene links (every overlapping (Genrich peak, multiome peak, gene) triple kept)
#############################################

@follows(getGenrichCutrunPeaks, getGenrichCutrunMultiomePeakOverlap)
@files(('data/sox4-sox11/s04-cutrun_linking.dir/02-peak_overlaps/ES_0h-genrich_cutrun_multiome_peak_overlap.tsv',
		'data/sox4-sox11/s04-cutrun_linking.dir/01-genrich_cutrun_peaks/ES_0h-genrich_cutrun_peaks.tsv',
		'data/sox4-sox11/s03-multiome_linking.dir/02-multiome_sig_peaks/ES_0h-multiome_links-positive_sig.tsv'),
	   'data/sox4-sox11/s04-cutrun_linking.dir/03-gene_links/ES_0h-genrich_cutrun_peak_gene_links.tsv')

def getGenrichCutrunPeakGeneLinks(infiles, outfile):

	# Run
	run_r_job('get_genrich_cutrun_peak_gene_links', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Final deduplicated gene list, by CUT&RUN category
#############################################

@transform(getGenrichCutrunPeakGeneLinks,
		   regex(r'(.*)/03-gene_links/(.*)-genrich_cutrun_peak_gene_links.tsv'),
		   r'\1/04-genes/\2-cutrun_sox_target_genes.tsv')

def writeCutrunSoxTargetGenes(infile, outfile):

	# Run
	run_r_job('write_cutrun_sox_target_genes', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 6. ES dKO DESeq2 results, annotated with CUT&RUN SOX linkage
#############################################

@follows(writeCutrunSoxTargetGenes)
@files(('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv',
		'data/sox4-sox11/s04-cutrun_linking.dir/04-genes/ES_0h-cutrun_sox_target_genes.tsv'),
	   'data/sox4-sox11/s04-cutrun_linking.dir/05-differential_expression/ES_0h-dko_cutrun_sox_annotated.tsv')

def annotateDkoDeWithCutrunLinks(infiles, outfile):

	# Run
	run_r_job('annotate_dko_de_with_cutrun_links', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 7. Candidate SOX4/SOX11 CUT&RUN targets: significantly downregulated, CUT&RUN-linked genes, at several log2FC thresholds
#############################################

def sox4Sox11CutrunCandidateTargetJobs():
	de_file = 'data/sox4-sox11/s04-cutrun_linking.dir/05-differential_expression/ES_0h-dko_cutrun_sox_annotated.tsv'
	lfc_thresholds = [0, -0.5, -1, -1.5]
	for lfc_threshold in lfc_thresholds:
		label = str(lfc_threshold).replace('-', 'neg').replace('.', '_')
		outfile = f'data/sox4-sox11/s04-cutrun_linking.dir/06-candidate_targets/ES_0h-candidate_targets-log2fc_lt_{label}.tsv'
		yield de_file, outfile, lfc_threshold

@follows(annotateDkoDeWithCutrunLinks)
@files(sox4Sox11CutrunCandidateTargetJobs)

def getCutrunCandidateTargets(infile, outfile, lfc_threshold):

	# Run
	run_r_job('get_cutrun_candidate_targets', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[lfc_threshold])

#######################################################
#######################################################
########## S5. ENCODE H1 hESC ChIP-seq TSS-binding enrichment
#######################################################
#######################################################

#############################################
########## 1. Collect ENCODE H1 hESC ChIP-seq peaks (76 datasets, 62 TFs)
#############################################

@files(('data/tf-gene-mapping/s03-tf_binding.dir/02-encode/encode_chipseq-peaks.bed.gz',
		'data/tf-gene-mapping/s03-tf_binding.dir/02-encode/encode_chipseq-sample_metadata.tsv'),
	   'data/sox4-sox11/s05-encode_chip_enrichment.dir/01-peaks/ES_0h-encode_h1_chip_peaks.tsv')

def collectEncodeH1ChipPeaks(infiles, outfile):

	# Run
	run_r_job('collect_encode_h1_chip_peaks', infiles, outfile, W='01:00', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. TSS-window ChIP regulons (bound-gene set per ENCODE dataset, +/-1kb around each canonical TSS)
#############################################

def sox4Sox11EncodeChipRegulonJobs():
	tss_range_file = 'data/sox4-sox11/s01-tss_definition.dir/ES_0h-TSS_ranges-at_tss.bed'
	genrich_file   = 'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak'
	peak_file      = 'data/sox4-sox11/s05-encode_chip_enrichment.dir/01-peaks/ES_0h-encode_h1_chip_peaks.tsv'
	variant_infiles = {
		'-all':        [tss_range_file, peak_file],
		'-accessible': [tss_range_file, genrich_file, peak_file],
	}
	for variant, infiles in sorted(variant_infiles.items()):
		outfile = f'data/sox4-sox11/s05-encode_chip_enrichment.dir/02-regulons/ES_0h-encode_h1_chip_tss_window_regulons{variant}.tsv'
		yield infiles, outfile

@follows(defineTssRegions, collectEncodeH1ChipPeaks)
@files(sox4Sox11EncodeChipRegulonJobs)

def getEncodeChipTssWindowRegulons(infiles, outfile):

	# Run
	run_r_job('get_encode_chip_tss_window_regulons', infiles, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. ChIP TSS-binding enrichment/depletion in ES dKO differential expression (log2FC sweep)
#############################################

def sox4Sox11EncodeChipEnrichmentJobs():
	de_file = 'data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'
	lfc_thresholds = [0.5, 1, 1.5]
	for variant in ['-all', '-accessible']:
		regulon_file = f'data/sox4-sox11/s05-encode_chip_enrichment.dir/02-regulons/ES_0h-encode_h1_chip_tss_window_regulons{variant}.tsv'
		for lfc_threshold in lfc_thresholds:
			label = str(lfc_threshold).replace('.', '_')
			outfile = f'data/sox4-sox11/s05-encode_chip_enrichment.dir/03-differential_expression/ES_0h-encode_chip_enrichment{variant}-log2fc_{label}.tsv'
			yield [de_file, regulon_file], outfile, lfc_threshold

@follows(getEncodeChipTssWindowRegulons)
@files(sox4Sox11EncodeChipEnrichmentJobs)

def testEncodeChipEnrichment(infiles, outfile, lfc_threshold):

	# Run
	run_r_job('test_encode_chip_enrichment', infiles, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[lfc_threshold])

#############################################
########## 4. ChIP TSS-binding enrichment/depletion vs the non-differential gene set only (log2FC sweep)
#############################################

def sox4Sox11EncodeChipEnrichmentVsNondeJobs():
	de_file = 'data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'
	lfc_thresholds = [0.5, 1, 1.5]
	for variant in ['-all', '-accessible']:
		regulon_file = f'data/sox4-sox11/s05-encode_chip_enrichment.dir/02-regulons/ES_0h-encode_h1_chip_tss_window_regulons{variant}.tsv'
		for lfc_threshold in lfc_thresholds:
			label = str(lfc_threshold).replace('.', '_')
			outfile = f'data/sox4-sox11/s05-encode_chip_enrichment.dir/03-differential_expression/ES_0h-encode_chip_enrichment_vs_nonde{variant}-log2fc_{label}.tsv'
			yield [de_file, regulon_file], outfile, lfc_threshold

@follows(getEncodeChipTssWindowRegulons)
@files(sox4Sox11EncodeChipEnrichmentVsNondeJobs)

def testEncodeChipEnrichmentVsNonde(infiles, outfile, lfc_threshold):

	# Run
	run_r_job('test_encode_chip_enrichment_vs_nonde', infiles, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[lfc_threshold])

#############################################
########## 5. Volcano chart per enrichment table (log2 odds ratio vs FDR, up-in-dKO)
#############################################

@follows(testEncodeChipEnrichment, testEncodeChipEnrichmentVsNonde)
@transform('data/sox4-sox11/s05-encode_chip_enrichment.dir/03-differential_expression/ES_0h-encode_chip_enrichment*-log2fc_*.tsv',
		   regex(r'(.*)/03-differential_expression/(ES_0h-encode_chip_enrichment(?:_vs_nonde)?)-((?:all|accessible)-log2fc_[0-9_]+).tsv'),
		   r'\1/04-volcano/\2_volcano-\3.pdf')

def plotEncodeChipEnrichmentVolcano(infile, outfile):

	# Run
	run_r_job('plot_encode_chip_enrichment_volcano', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 6. Collect ENCODE H1 hESC histone PTM ChIP-seq peaks
#############################################

@files(('data/tf-gene-mapping/s07-histone_binding.dir/01-encode/encode_ptm_chipseq-peaks.bed.gz',
		'data/tf-gene-mapping/s07-histone_binding.dir/01-encode/encode_ptm_chipseq-sample_metadata.tsv'),
	   'data/sox4-sox11/s05-encode_chip_enrichment.dir/01-peaks/ES_0h-encode_h1_histone_chip_peaks.tsv')

def collectEncodeH1HistoneChipPeaks(infiles, outfile):

	# Run (histone peak BED is ~3x the TF one, so give it more time/memory)
	run_r_job('collect_encode_h1_histone_chip_peaks', infiles, outfile, W='02:00', GB=80, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 7. TSS-window histone regulons (bound-gene set per ENCODE dataset, +/-1kb around each canonical TSS)
#############################################

@follows(defineTssRegions, collectEncodeH1HistoneChipPeaks)
@files(('data/sox4-sox11/s01-tss_definition.dir/ES_0h-TSS_ranges-at_tss.bed',
		'data/sox4-sox11/s05-encode_chip_enrichment.dir/01-peaks/ES_0h-encode_h1_histone_chip_peaks.tsv'),
	   'data/sox4-sox11/s05-encode_chip_enrichment.dir/02-regulons/ES_0h-encode_h1_histone_chip_tss_window_regulons-all.tsv')

def getEncodeHistoneChipTssWindowRegulons(infiles, outfile):

	# Run
	run_r_job('get_encode_histone_chip_tss_window_regulons', infiles, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 8. Histone ChIP TSS-binding enrichment/depletion in ES dKO differential expression (log2FC>0.5, matches the TF-side figure)
#############################################

@follows(getEncodeHistoneChipTssWindowRegulons)
@files(('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv',
		'data/sox4-sox11/s05-encode_chip_enrichment.dir/02-regulons/ES_0h-encode_h1_histone_chip_tss_window_regulons-all.tsv'),
	   'data/sox4-sox11/s05-encode_chip_enrichment.dir/03-differential_expression/ES_0h-encode_histone_chip_enrichment-all-log2fc_0_5.tsv',
	   0.5)

def testEncodeHistoneChipEnrichment(infiles, outfile, lfc_threshold):

	# Run
	run_r_job('test_encode_histone_chip_enrichment', infiles, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[lfc_threshold])

#######################################################
#######################################################
########## S6. deepTools ENCODE ChIP-seq signal at ES dKO gene groups
#######################################################
#######################################################

#############################################
########## 1. Gene group BEDs (protein-coding; up / down / invariant at padj<0.05 & |log2FC|>0.5)
#############################################

def dkoGeneGroupBedJobs():
	infiles = ['data/bulk-rnaseq/s06-differential_expression.dir/SOX4_SOX11_KO_ES/Ctrl_ES-vs-SOX11_SOX4_dKO_ES.tsv',
			   '/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112.gtf']
	for group in ['up', 'down', 'invariant']:
		outfile = f'data/sox4-sox11/s06-deeptools.dir/01-gene_groups/ES_dKO-protein_coding_genes-{group}.bed'
		yield [infiles, outfile, group]

@files(dkoGeneGroupBedJobs)

def makeDkoGeneGroupBed(infiles, outfile, group):

	# Run
	run_r_job('make_dko_gene_group_bed', infiles, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[group])

#############################################
########## 2. Gene group BEDs at CAGE/ATAC TSSs (one TSS per gene: strongest CAGE, else closest to ATAC summit)
#############################################

def dkoGeneGroupTssBedJobs():
	infiles = ['data/bulk-rnaseq/s06-differential_expression.dir/SOX4_SOX11_KO_ES/Ctrl_ES-vs-SOX11_SOX4_dKO_ES.tsv',
			   'data/tf-gene-mapping/s01-tss_definition.dir/01-cage/Homo_sapiens.GRCh38.112.cage_best_promoters.tsv',
			   'data/tf-gene-mapping/s01-tss_definition.dir/02-atacseq/Homo_sapiens.GRCh38.112.promoters/ES_0h-Homo_sapiens.GRCh38.112.promoters-accessible_promoters.tsv']
	for group in ['up', 'down', 'invariant']:
		outfile = f'data/sox4-sox11/s06-deeptools.dir/01-gene_groups/ES_dKO-protein_coding_genes-{group}-cage_atac_tss.bed'
		yield [infiles, outfile, group]

@files(dkoGeneGroupTssBedJobs)

def makeDkoGeneGroupTssBed(infiles, outfile, group):

	# Run
	run_r_job('make_dko_gene_group_tss_bed', infiles, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[group])

#############################################
########## 3. computeMatrix (one job per bigWig x view; TSS +/-3kb, gene body scaled to 5kb +/-3kb)
#############################################

def deeptoolsMatrixJobs():
	bigwig_dir = '/home/torred1/pipelines/encode-data/data/s02-download.dir/es_hg38_chipseq_bigWig/original'
	metadata_dataframe = pd.read_csv('/home/torred1/pipelines/encode-data/data/s01-source_files.dir/es_hg38_chipseq_bigWig/es_hg38_chipseq_bigWig-metadata.tsv', sep='\t')
	metadata_dataframe = metadata_dataframe[metadata_dataframe['target'].isin(['H3K27me3', 'H3K4me3', 'CBX8', 'EZH2', 'RNF2', 'SUZ12'])]
	bed_suffixes = {'tss': '', 'gene_body': '', 'tss_cage_atac': '-cage_atac_tss'}
	for index, rowData in metadata_dataframe.iterrows():
		sample_label = '{target}_{cell_type}_{file_id}'.format(**rowData)
		for view, bed_suffix in bed_suffixes.items():
			bed_files = [f'data/sox4-sox11/s06-deeptools.dir/01-gene_groups/ES_dKO-protein_coding_genes-{group}{bed_suffix}.bed' for group in ['up', 'down', 'invariant']]
			outfile = f'data/sox4-sox11/s06-deeptools.dir/02-matrices/{view}/{sample_label}-{view}_matrix.gz'
			yield [[f'{bigwig_dir}/{rowData["file_id"]}.bigWig'] + bed_files, outfile, view, sample_label]

@follows(makeDkoGeneGroupBed, makeDkoGeneGroupTssBed)
@files(deeptoolsMatrixJobs)

def computeDeeptoolsMatrix(infiles, outfile, view, sample_label):

	# Infiles
	bigwig_file = infiles[0]
	bed_files = ' '.join(infiles[1:])

	# Mode
	if view.startswith('tss'):
		mode_str = 'reference-point --referencePoint TSS'
	else:
		mode_str = 'scale-regions --regionBodyLength 5000'

	# Command
	cmd_str = '''computeMatrix {mode_str} \
		-b 3000 \
		-a 3000 \
		-R {bed_files} \
		-S {bigwig_file} \
		--samplesLabel {sample_label} \
		--binSize 50 \
		--missingDataAsZero \
		--numberOfProcessors 8 \
		-o {outfile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='01:00', GB=20, n=8, run_locally=False, print_cmd=False)

#############################################
########## 4. Heatmap (profile on top, regions sorted by mean signal)
#############################################

@transform(computeDeeptoolsMatrix,
		   regex(r'(.*)/02-matrices/(.*)/(.*)_matrix.gz'),
		   r'\1/03-heatmaps/\2/\3_heatmap.pdf')

def plotDeeptoolsHeatmap(infile, outfile):

	# Command
	cmd_str = '''plotHeatmap \
		-m {infile} \
		--sortRegions descend \
		--sortUsing mean \
		--regionsLabel "dKO up" "dKO down" "invariant" \
		--colorMap Reds \
		--zMin 0 \
		--zMax auto \
		--heatmapHeight 15 \
		-o {outfile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='00:30', GB=10, n=1, run_locally=False, print_cmd=False)

#############################################
########## 5. Profile (up / down / invariant overlaid)
#############################################

@transform(computeDeeptoolsMatrix,
		   regex(r'(.*)/02-matrices/(.*)/(.*)_matrix.gz'),
		   r'\1/04-profiles/\2/\3_profile.pdf')

def plotDeeptoolsProfile(infile, outfile):

	# Command
	cmd_str = '''plotProfile \
		-m {infile} \
		--regionsLabel "dKO up" "dKO down" "invariant" \
		--colors "#d7301f" "#2171b5" "#969696" \
		-o {outfile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='00:30', GB=10, n=1, run_locally=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
