#################################################################
#################################################################
############### TF-gene mapping ################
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
r_source = 'pipeline/scripts/tf-gene-mapping.R'
py_source = 'pipeline/scripts/TfGeneMapping.py'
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
#import TfGeneMapping as P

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
########## S1. TSS definition
#######################################################
#######################################################

#############################################
########## 1. CAGE
#############################################

@transform('/data1/huangfud/torred1/genome-indices/human/hg38/promoters/*.bed',
		   regex(r'.*/(.*).promoters.bed'),
		   add_inputs('/home/torred1/pipelines/esc-differentiation/data/rawdata/encode/cage/ENCODE-H1-CAGE-peaks.bed.gz'),
		   r'data/tf-gene-mapping/s01-tss_definition.dir/01-cage/\1.cage_best_promoters.tsv')

def getCagePromoters(infiles, outfile):

	# Run
	run_r_job('get_cage_promoters', infiles, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. ATAC
#############################################

def atacPromoterJobs():
	for promoter_file in glob.glob('/data1/huangfud/torred1/genome-indices/human/hg38/promoters/*.bed'):
		# for atacseq_file in glob.glob('data/s06-bulk_atacseq.dir/2-genrich/q_0.01/*/*-genrich.narrowPeak'):
		for atacseq_file in glob.glob('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/*/*-genrich.narrowPeak'):
			promoter_file_name = os.path.basename(promoter_file).replace('.bed', '')
			timepoint = os.path.basename(atacseq_file).split('-genrich')[0]
			outfile = f'data/tf-gene-mapping/s01-tss_definition.dir/02-atacseq/{promoter_file_name}/{timepoint}-{promoter_file_name}-accessible_promoters.tsv'
			yield [(atacseq_file, promoter_file), outfile]

@files(atacPromoterJobs)

def findAccessiblePromoters(infiles, outfile):

	# Run
	run_r_job('find_accessible_promoters', infiles, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3.1 Run proActiv
#############################################

@transform(('/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112.gtf', '/data1/huangfud/torred1/genome-indices/human/hg38/refseq/RefSeq_GRCh38_latest_genomic.renamed.gtf', '/data1/huangfud/torred1/genome-indices/human/hg38/gencode.v49.annotation.gtf', '/data1/huangfud/torred1/genome-indices/human/hg38/gencode.v49.chr_patch_hapl_scaff.basic.annotation.gtf'),
		   regex(r'.*/(.*).gtf'),
		   add_inputs('/home/torred1/pipelines/esc-differentiation/data/s05-bulk_rnaseq.dir1/2-alignment/*/*-SJ.out.tab'),
		   r'data/tf-gene-mapping/s01-tss_definition.dir/03-proactiv/ESC_DE-\1-proactiv.tsv')

def runProactiv(infiles, outfile):

	# Run
	run_r_job('run_proactiv', infiles, outfile, W='00:30', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3.2 Filter proActiv promoters
#############################################

@transform(runProactiv,
		   suffix('.tsv'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv'),
		   '_filtered_promoters.tsv')

def filterProactivPromoters(infiles, outfile):

	# Run
	run_r_job('filter_proactiv_promoters', infiles, outfile, W='00:30', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Salmon promoters
#############################################

@merge(('data/bulk-rnaseq/s02-salmon.dir/*/quant.sf', '/home/torred1/pipelines/genome-indices/data/human/hg38/Homo_sapiens.GRCh38.112.gtf'),
	   'data/tf-gene-mapping/s01-tss_definition.dir/04-salmon/ESC_DE-salmon-merged_promoters.tsv')

def getSalmonPromoters(infiles, outfile):

	# Run
	run_r_job('get_salmon_promoters', infiles, outfile, W='01:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)#, stdout=outfile.replace('.csv', '.log'), stderr=outfile.replace('.csv', '.err'))

#############################################
########## 5. Merge all promoters
#############################################

@transform('data/tf-gene-mapping/s01-tss_definition.dir/01-cage/Homo_sapiens.GRCh38.112.cage_best_promoters.tsv',
		   regex(r'(.*)/01-cage/(.*).cage_best_promoters.tsv'),
		   add_inputs(r'data/tf-gene-mapping/s01-tss_definition.dir/03-proactiv/ESC_DE-\2-proactiv_filtered_promoters.tsv', r'data/tf-gene-mapping/s01-tss_definition.dir/02-atacseq/\2.promoters/*-accessible_promoters.tsv', 'data/tf-gene-mapping/s01-tss_definition.dir/04-salmon/ESC_DE-salmon-merged_promoters.tsv'),
		   r'data/tf-gene-mapping/s01-tss_definition.dir/05-merged/\2-merged_promoters.tsv')

def mergeAllPromoters(infiles, outfile):

	# Run
	run_r_job('merge_all_promoters', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 6. Get windows around TSSs
#############################################

@subdivide('data/tf-gene-mapping/s01-tss_definition.dir/05-merged/Homo_sapiens.GRCh38.112-merged_promoters.tsv',
		   regex(r'(.*)/05-merged/(.*).tsv'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv'),
		   r'\1/06-tss_windows/*.bed',
		   r'\1/06-tss_windows/ESC_DE-TSS_ranges-{range_type}.bed')

def getTssRanges(infiles, outfiles, outfileRoot):

	# Run
	run_r_job('get_tss_ranges', infiles, outfileRoot, W='00:15', GB=50, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 7. Gene and TSS tables
#############################################

@transform('data/tf-gene-mapping/s01-tss_definition.dir/05-merged/Homo_sapiens.GRCh38.112-merged_promoters.tsv',
		   regex(r'(.*)/05-merged/(.*)-merged_promoters.tsv'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv'),
		   r'\1/07-gene_tables/ESC_DE-gene_table.tsv')

def makeGeneTables(infiles, outfile):

	# Run
	run_r_job('make_gene_tables', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. Multiome peak-gene links
#######################################################
#######################################################

#############################################
########## 1. Process SCENT results
#############################################

@transform('data/sc-multiome/s04-scent.dir/6-merged/*/*-scent_merged.tsv',
		   regex(r'(.*)/6-merged/(.*?)/.*.tsv'),
		   add_inputs(r'\1/3-gene_peak_files/\2/\2-gene_peak_file_annotated.tsv', '/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv'),
		   r'data/tf-gene-mapping/s02-multiome.dir/\2/\2-multiome_linked_peaks.bed')

def processScentResults(infiles, outfile):

	# Run
	run_r_job('process_scent_results', infiles, outfile, W='00:15', GB=50, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S3. TF binding
#######################################################
#######################################################

#############################################
########## 1. Process Huangfu ChIP-Seq
#############################################

@merge(('/home/torred1/pipelines/tf-perturbseq/data/bulk-chipseq/s03-peaks.dir/*/*/*/*.narrowPeak', '/home/torred1/pipelines/tf-perturbseq-model/data/rawdata/metadata/huangfu_chipseq_metadata.tsv'),
	   'data/tf-gene-mapping/s03-tf_binding.dir/01-huangfu_tf/huangfu-tf_chipseq-peaks.bed.gz')

def processHuangfuChip(infiles, outfile):

	# Run
	run_r_job('process_huangfu_chip', infiles, outfile, W='00:15', GB=50, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Process Encode ChIP-Seq
#############################################

@merge(('/home/torred1/pipelines/encode-data/data/s02-download.dir/all_hg38_chipseq_bigBed/original', '/home/torred1/pipelines/encode-data/data/s01-source_files.dir/all_hg38_chipseq_bigBed/all_hg38_chipseq_bigBed-metadata_annotated.tsv'),
	   'data/tf-gene-mapping/s03-tf_binding.dir/02-encode/encode_chipseq-peaks.bed.gz')

def processEncodeChip(infiles, outfile):

	# Run
	run_r_job('process_encode_chip', infiles, outfile, W='01:00', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. ReMAP ChIP-Seq
#############################################

@files('data/tf-gene-mapping/rawdata/remap/remap2022_all_macs2_hg38_v1_0.bed.gz',
	   'data/tf-gene-mapping/s03-tf_binding.dir/03-remap/remap_chipseq-peaks.bed.gz')

def processRemapChip(infile, outfile):

	# Run
	run_r_job('process_remap_chip', infile, outfile, W='01:30', GB=150, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. TOBIAS Footprints
#############################################

@files(('data/bulk-atacseq/s05-tobias.dir/04-tf_binding', '/data1/huangfud/torred1/genome-indices/human/hg38/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt'),
	   'data/tf-gene-mapping/s03-tf_binding.dir/04-tobias/tobias-peaks.bed.gz')

def processTobiasFootprints(infiles, outfile):

	# Run
	run_r_job('process_tobias_footprints', infiles, outfile, W='06:00', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. ATAC peaks table
#############################################

@files('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed',
	   'data/tf-gene-mapping/s03-tf_binding.dir/05-atac_peak_table/ESC_DE-atac_peak_table.tsv')

def makeAtacPeaksTable(infile, outfile):

	# Run
	run_r_job('make_atac_peaks_table', infile, outfile, W='00:10', n=1, GB=10, run_locally=True)

#############################################
########## 5.1 ATAC peak counts (long format)
#############################################

@transform(makeAtacPeaksTable,
		   suffix('_table.tsv'),
		   add_inputs('/home/torred1/pipelines/tf-perturbseq/data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-count_matrix_normalised_counts.tsv'),
		   '_counts.tsv')

def makeAtacPeakCounts(infiles, outfile):

	# Run
	run_r_job('make_atac_peak_counts', infiles, outfile, W='00:30', n=1, GB=30, run_locally=True)

#############################################
########## 5.2 Get ATAC overlaps
#############################################

@transform('data/tf-gene-mapping/s03-tf_binding.dir/*/*-peaks.bed.gz',
		   regex(r'(.*)/(.*)/(.*)-peaks.bed.gz'),
		   add_inputs('data/tf-gene-mapping/s03-tf_binding.dir/05-atac_peak_table/ESC_DE-atac_peak_table.tsv'),
		   r'\1/06-chip_atac_overlaps/\3-atac_overlaps.tsv.gz')

def getAtacOverlaps(infiles, outfile):

	# Run
	run_r_job('get_atac_overlaps', infiles, outfile, W='00:30', n=1, GB=75, print_cmd=False)

#############################################
########## 5.2 Overlap bp distribution
#############################################

@transform('data/tf-gene-mapping/s03-tf_binding.dir/06-chip_atac_overlaps/*-atac_overlaps.tsv.gz',
           regex(r'(.*)/06-chip_atac_overlaps/(.*)-atac_overlaps.tsv.gz'),
           r'\1/06-chip_atac_overlaps/stats/\2-overlap_bp_counts.tsv')

def getOverlapBpCounts(infile, outfile):

    # Run
    run_r_job('get_overlap_bp_counts', infile, outfile, W='00:30', n=1, GB=30, print_cmd=False)

#############################################
########## 6. Get TF binding dataset tables
#############################################

@merge('data/tf-gene-mapping/s03-tf_binding.dir/*/*-sample_metadata.tsv',
	   'data/tf-gene-mapping/s03-tf_binding.dir/07-dataset_table/TF_binding-merged-dataset_table.tsv')

def makeTfDatasetTable(infiles, outfile):

	# Run
	run_r_job('make_tf_dataset_table', infiles, outfile, W='01:00', n=1, GB=50, run_locally=True)

#############################################
########## 7. Merge ATAC overlaps
#############################################

@merge(('data/tf-gene-mapping/s03-tf_binding.dir/06-chip_atac_overlaps/*-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s03-tf_binding.dir/07-dataset_table/TF_binding-merged-dataset_table.tsv'),
	   'data/tf-gene-mapping/s03-tf_binding.dir/08-merged_chip_peaks/TF_binding-merged_peaks.tsv.gz')

def makeTfPeakTables(infiles, outfile):

	# Run
	run_r_job('make_tf_peak_tables', infiles, outfile, W='01:00', n=1, GB=50, run_locally=False)

#######################################################
#######################################################
########## S4. Gene regions
#######################################################
#######################################################

#############################################
########## 1. Merge TSS regions with multiome peaks
#############################################

@merge(('data/tf-gene-mapping/s01-tss_definition.dir/06-tss_windows/ESC_DE-TSS_ranges-proximal.bed', 'data/tf-gene-mapping/s01-tss_definition.dir/06-tss_windows/ESC_DE-TSS_ranges-distal.bed', 'data/tf-gene-mapping/s02-multiome.dir/*/*-multiome_linked_peaks.bed'),
	   'data/tf-gene-mapping/s04-gene_regions.dir/ESC_DE-merged_gene_region_table.tsv')

def mergeGeneRegions(infiles, outfile):

	# Run
	run_r_job('merge_gene_regions', infiles, outfile, W='00:30', n=1, GB=30, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S5. TF-gene overlaps
#######################################################
#######################################################

#############################################
########## 1. Get overlaps
#############################################

@merge(('data/tf-gene-mapping/s04-gene_regions.dir/ESC_DE-merged_gene_region_table.tsv', 'data/tf-gene-mapping/s03-tf_binding.dir/08-merged_chip_peaks/TF_binding-merged_peaks.tsv.gz'),
	   'data/tf-gene-mapping/s05-tf_gene_overlaps.dir/ESC_DE-merged_tf_gene_overlaps.tsv.gz')

def getTfGeneOverlaps(infiles, outfile):

	# Run
	run_r_job('get_tf_gene_overlaps', infiles, outfile, W='01:00', n=1, GB=50, run_locally=False, print_outfile=False, print_cmd=False)

# Intersect the gene regions with the peak regions and make it just the IDs - relational ready for sql

# #############################################
# ########## 1. Region overlaps (level 1)
# #############################################

# # Overlap two sources of binding (ChIP-Seq and motif footprints) with three sources of gene regions (TSS ranges, multiome peaks, hicar distal peaks)
# overlap_data = {
# 	'tf_regions' : {
# 		'huangfu_tf_chipseq': {'directory': '/home/torred1/pipelines/tf-perturbseq/data/bulk-chipseq/s03-peaks.dir/', 'regex': '*/*/*/*.narrowPeak'},
# 		'huangfu_ptm_chipseq': {'directory': '/home/torred1/pipelines/tf-perturbseq/data/bulk-chipseq/s03-peaks.dir/', 'regex': '*/*/*/*H3*.broadPeak'},
# 		'encode_H1_chipseq': {'directory': '/home/torred1/pipelines/encode-data/data/s02-download.dir/01-H1_chipseq/renamed/', 'regex': '*.bigBed'},
# 		'atac_footprints': {'directory': '/home/torred1/pipelines/tf-perturbseq/data/bulk-atacseq/s05-tobias.dir/04-tf_binding/', 'regex': '*/*/beds/*_bound.bed'},
# 		'pauklim_ptm_chipseq': {'directory': '/home/torred1/pipelines/tf-perturbseq-model/data/s01-processed_data.dir/pauklin/', 'regex': '*.bed'},
# 		'encode_non_H1_chipseq': {'directory': '/home/torred1/pipelines/encode-data/data/s02-download.dir/02-non_H1_chipseq_bed/renamed/', 'regex': '*.bigBed'},
# 		'remap_chipseq': {'directory': '/home/torred1/pipelines/tf-perturbseq-model/data/rawdata/remap/', 'regex': 'remap2022_nr_macs2_hg38_v1_0.bed.gz'}
# 	},
# 	'gene_regions': {
# 		'tss': {'directory': '/home/torred1/pipelines/tf-perturbseq-model/data/s01-processed_data.dir/tss/', 'regex': '*.bed'},
# 		'multiome': {'directory': '/home/torred1/pipelines/tf-perturbseq/data/tf-gene-mapping/s02-multiome.dir/', 'regex': '*/*.bed'},
# 	}
# }

# def overlapJobs():
# 	for tf_region_type, tf_region_info in overlap_data['tf_regions'].items():
# 		for gene_region_type, gene_region_info in overlap_data['gene_regions'].items():
# 			for tf_region_overlap in ('', '-atac'):
# 				infiles = [tf_region_info['directory'], gene_region_info['directory']]
# 				if tf_region_overlap == '-atac':
# 					infiles.append('/home/torred1/pipelines/tf-perturbseq/data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed')
# 					# infiles += ['/home/torred1/pipelines/tf-perturbseq-model/data/s01-processed_data.dir/pauklin/pauklin-histone_ptms.bed', '/home/torred1/pipelines/esc-differentiation/data/s08-chipseq.dir/06-peaks/kihyun/DE-H3K27ac-1/DE-H3K27ac-1_q0.05_broad/DE-H3K27ac-1_q0.05_broad_peaks-signalValue_5.bed', '/home/torred1/pipelines/esc-differentiation/data/s08-chipseq.dir/06-peaks/kihyun/DE-H3K27ac-2/DE-H3K27ac-2_q0.05_broad/DE-H3K27ac-2_q0.05_broad_peaks-signalValue_5.bed']
# 				outfile = f'data/tf-gene-mapping/s03-tf_binding.dir/level1/{tf_region_type}-{gene_region_type}{tf_region_overlap}-overlap-level1.tsv.gz'
# 				additional_params = (tf_region_type, gene_region_type, tf_region_info['regex'], gene_region_info['regex'])
# 				yield (infiles, outfile, additional_params)

# @files(overlapJobs)

# def getOverlaps(infiles, outfile, additional_params):

# 	# Run
# 	run_r_job('get_overlaps', infiles, outfile, additional_params=additional_params, W='01:00', GB=25, n=1, run_locally=False, print_outfile=True, print_cmd=False)

# # Structure: dataset, gene_region_name, gene_region_source

# #############################################
# ########## 2. Condense overlaps (level 2)
# #############################################
# # Condense overlapping regions across datasets, keeping cell type and region type information
# # Structure: tf_gene_name, gene_id, gene_name, gene_region_source, cell_type

# @transform(getOverlaps,
# 		   regex(r'(.*)/level1/(.*)-level1.tsv.gz'),
# 		   add_inputs('/home/torred1/pipelines/encode-data/data/s01-source_files.dir/metadata/ENCODE-human-ChIPseq-metadata.tsv', '/home/torred1/pipelines/tf-perturbseq-model/data/rawdata/metadata/huangfu_chipseq_metadata.tsv'),
# 		   r'\1/level2/\2-level2.tsv.gz')

# def collapseOverlapsLevel2(infiles, outfile):

# 	# Run
# 	run_r_job('collapse_overlaps_level2', infiles, outfile, W='01:00', GB=50, n=1, run_locally=False, print_outfile=True, print_cmd=False)

# #############################################
# ########## 3. Condense overlaps (level 3)
# #############################################
# # Merge all files into one, filter for selected region types of interest (e.g. TSS-proximal, other ± ATAC), and fix some gene names (SMARCC1, SMAD2_3), and label cell types
# # Structure: tf_gene_name, gene_id, gene_name, gene_region_source, cell_type, tf_region_type
# @collate(collapseOverlapsLevel2,
# 		 regex(r'(.*)/level2/.*.tsv.gz'),
# 		 r'\1/level3/chipseq_gene_overlap-level3.qs')

# def collapseOverlapsLevel3(infiles, outfile):

# 	# Run
# 	run_r_job('collapse_overlaps_level3', infiles, outfile, W='01:00', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

# #############################################
# ########## 4. Filter overlaps (level 3)
# #############################################
# # Filter to genes of interest, keep all TFs (for the website), and label cell type groups, same structure otherwise

# @transform(collapseOverlapsLevel3,
# 		   regex(r'(.*)/level3/(.*)-level3.qs'),
# 		   add_inputs('data/perturbseq-regression/rawdata/regression_v2/ES_coefs.hdf', 'data/perturbseq-regression/rawdata/regression_v2/DE_coefs.hdf'),
# 		   r'\1/level3/\2-level3_filtered.tsv.gz')

# def filterOverlapsLevel3(infiles, outfile):
	
# 	# Run
# 	run_r_job('filter_overlaps_level3', infiles, outfile, W='01:00', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S6. TF-gene enrichment
#######################################################
#######################################################

#############################################
########## 1. Make TF-gene links per source
#############################################

SOURCES = sorted(['encode_chipseq', 'huangfu-tf_chipseq', 'remap_chipseq', 'tobias'])
TF_GENE_LINKS_DIR = 'data/tf-gene-mapping/s06-enrichment.dir/01-tf_gene_links'
GENE_SETS_DIR = 'data/perturbseq-regression/s03-gsea.dir/02-gene_sets'

@files(
	[
		'data/tf-gene-mapping/s05-tf_gene_overlaps.dir/ESC_DE-merged_tf_gene_overlaps.tsv.gz',
		'data/tf-gene-mapping/s04-gene_regions.dir/ESC_DE-merged_gene_region_table.tsv',
		'data/tf-gene-mapping/s03-tf_binding.dir/08-merged_chip_peaks/TF_binding-merged_peaks.tsv.gz',
		'data/tf-gene-mapping/s03-tf_binding.dir/07-dataset_table/TF_binding-merged-dataset_table.tsv',
	],
	f'{TF_GENE_LINKS_DIR}/TF_binding-tf_gene_links.tsv'
)

def makeTfGeneLinks(infiles, outfile):

	# Run
	run_r_job('make_tf_gene_links', infiles, outfile, W='02:00', GB=50, n=1)

#############################################
########## 2. Calculate enrichment
#############################################

def generate_enrichment_tasks():
	tf_links = f'{TF_GENE_LINKS_DIR}/TF_binding-tf_gene_links.tsv'
	gene_set_files = glob.glob(f'{GENE_SETS_DIR}/**/*.tsv', recursive=True)
	for gs_file in sorted(gene_set_files):
		rel  = os.path.relpath(gs_file, GENE_SETS_DIR)
		cat  = os.path.dirname(rel)
		stem = os.path.splitext(os.path.basename(gs_file))[0]
		outfile = f'data/tf-gene-mapping/s06-enrichment.dir/02-enrichment/{cat}/{stem}-tf_module_enrichment.tsv'
		yield ([tf_links, gs_file], outfile)

@follows(makeTfGeneLinks)
@files(generate_enrichment_tasks)

def getTfModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('get_tf_module_enrichment', infiles, outfile, W='01:00', GB=100, n=1, print_outfile=False)

# #############################################
# ########## 5. Condense overlaps (level 5)
# #############################################
# # Just focusing on TSS-proximal binding, ChIP and footprints - make a pivot table containing the number of datasets supporting across cell type groups

# # @transform(collapseOverlapsLevel4,
# # 		   regex(r'(.*)/level4/(.*)-level4.qs'),
# # 		   r'\1/level5/\2-level5.qs')

# # def collapseOverlapsLevel5(infile, outfile):
	
# # 	# Run
# # 	run_r_job('collapse_overlaps_level5', infile, outfile, W='01:00', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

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