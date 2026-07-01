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
########## S2. ATAC-seq peak definitions
#######################################################
#######################################################

#############################################
########## 1. ATAC peaks table
#############################################

@files('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed',
	   'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv')

def makeAtacPeaksTable(infile, outfile):

	# Run
	run_r_job('make_atac_peaks_table', infile, outfile, W='00:10', n=1, GB=10, run_locally=True)

#############################################
########## 2. ATAC peak counts (long format)
#############################################

@transform(makeAtacPeaksTable,
		   suffix('_table.tsv'),
		   add_inputs('/home/torred1/pipelines/tf-perturbseq/data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-count_matrix_normalised_counts.tsv'),
		   '_counts.tsv')

def makeAtacPeakCounts(infiles, outfile):

	# Run
	run_r_job('make_atac_peak_counts', infiles, outfile, W='00:30', n=1, GB=30, run_locally=True)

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
########## 5. Get TF binding dataset tables
#############################################

@merge('data/tf-gene-mapping/s03-tf_binding.dir/*/*-sample_metadata.tsv',
	   'data/tf-gene-mapping/s03-tf_binding.dir/05-dataset_table/TF_binding-merged-dataset_table.tsv')

def makeTfDatasetTable(infiles, outfile):

	# Run
	run_r_job('make_tf_dataset_table', infiles, outfile, W='01:00', n=1, GB=50, run_locally=True)

#######################################################
#######################################################
########## S4. ATAC-gene links
#######################################################
#######################################################

#############################################
########## 1. Get ATAC peak-TSS distance links
#############################################

@merge(['data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv',
	 'data/tf-gene-mapping/s01-tss_definition.dir/07-gene_tables/ESC_DE-gene_tss_table.tsv'],
	'data/tf-gene-mapping/s04-atac_gene_links.dir/01-atac_tss_links/ESC_DE-atac_tss_links.tsv')

def getAtacTssLinks(infiles, outfile):

	# Run
	run_r_job('get_atac_tss_links', infiles, outfile, W='01:00', n=1, GB=20)

#############################################
########## 2. Get unique multiome peaks
#############################################

@merge(sorted(glob.glob('data/sc-multiome/s04-scent.dir/6-merged/*/*-scent_merged.tsv')),
	   'data/tf-gene-mapping/s04-atac_gene_links.dir/02-multiome_peaks/ESC_DE-multiome_peak_table.tsv')

def getUniqueMultiomePeaks(infiles, outfile):

	# Run
	run_r_job('get_unique_multiome_peaks', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True)

#############################################
########## 3. Process SCENT results
#############################################

def scentJobs():
	scent_files = sorted(glob.glob('data/sc-multiome/s04-scent.dir/6-merged/*/*-scent_merged.tsv'))
	annotation_files = [f.replace('/6-merged/', '/3-gene_peak_files/').replace('-scent_merged.tsv', '-gene_peak_file_annotated.tsv') for f in scent_files]
	peak_table_file = ['data/tf-gene-mapping/s04-atac_gene_links.dir/02-multiome_peaks/ESC_DE-multiome_peak_table.tsv']
	yield scent_files + annotation_files + peak_table_file, 'data/tf-gene-mapping/s04-atac_gene_links.dir/03-multiome_links/ESC_DE-multiome_links.tsv'

@files(scentJobs)

def processScentResults(infiles, outfile):

	# Run
	run_r_job('process_scent_results', infiles, outfile, W='00:15', GB=50, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4. Explore multiome-ATAC overlaps
#############################################

@merge(['data/tf-gene-mapping/s04-atac_gene_links.dir/02-multiome_peaks/ESC_DE-multiome_peak_table.tsv',
		'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv'],
	   'data/tf-gene-mapping/s04-atac_gene_links.dir/04-multiome_atac_eda/ESC_DE-multiome_atac_eda.tsv')

def exploreMultiomePeaksAtacOverlaps(infiles, outfile):

	# Run
	run_r_job('explore_multiome_atac_overlaps', infiles, outfile, W='00:30', GB=20, n=1, run_locally=True)

#############################################
########## 5. Link multiome peaks to ATAC reference
#############################################

@merge(['data/tf-gene-mapping/s04-atac_gene_links.dir/02-multiome_peaks/ESC_DE-multiome_peak_table.tsv',
		'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv'],
	   'data/tf-gene-mapping/s04-atac_gene_links.dir/05-multiome_atac_links/ESC_DE-multiome_atac_links.tsv')

def linkMultiomePeaksToAtac(infiles, outfile):

	# Run
	run_r_job('link_multiome_peaks_to_atac', infiles, outfile, W='00:15', GB=50, n=1, run_locally=True)

#######################################################
#######################################################
########## S5. ATAC-ChIP links
#######################################################
#######################################################

#############################################
########## 1. Get ATAC overlaps
#############################################

@transform('data/tf-gene-mapping/s03-tf_binding.dir/*/*-peaks.bed.gz',
		   regex(r'.*/.*/(.*)-peaks.bed.gz'),
		   add_inputs('data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv'),
		   r'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/\1-atac_overlaps.tsv.gz')

def getAtacOverlaps(infiles, outfile):

	# Run
	run_r_job('get_atac_overlaps', infiles, outfile, W='00:30', n=1, GB=75, print_cmd=False)

#############################################
########## 2. Overlap bp distribution
#############################################

@transform('data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/*-atac_overlaps.tsv.gz',
           regex(r'.*/01-atac_overlaps/(.*)-atac_overlaps.tsv.gz'),
           r'data/tf-gene-mapping/s05-atac_chip_links.dir/02-overlap_stats/\1-overlap_bp_counts.tsv')

def getOverlapBpCounts(infile, outfile):

    # Run
    run_r_job('get_overlap_bp_counts', infile, outfile, W='00:30', n=1, GB=30, print_cmd=False)

#######################################################
#######################################################
########## S6. ChIP-gene links
#######################################################
#######################################################

#############################################
########## 1. Make TF-gene links per source
#############################################

@follows(getAtacTssLinks)
@files(
	[
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/encode_chipseq-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/huangfu-tf_chipseq-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/remap_chipseq-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/tobias-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s04-atac_gene_links.dir/01-atac_tss_links/ESC_DE-atac_tss_links.tsv',
		'data/tf-gene-mapping/s03-tf_binding.dir/05-dataset_table/TF_binding-merged-dataset_table.tsv',
		'data/tf-gene-mapping/s01-tss_definition.dir/07-gene_tables/ESC_DE-gene_table.tsv',
	],
	'data/tf-gene-mapping/s06-enrichment.dir/01-tf_gene_links/TF_binding-tf_gene_links.tsv'
)

def makeTfGeneLinks(infiles, outfile):

	# Run
	run_r_job('make_tf_gene_links', infiles, outfile, W='02:00', GB=50, n=1)

#############################################
########## 2. Make TF-gene binding scores
#############################################

@follows(getAtacTssLinks)
@files(
	[
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/encode_chipseq-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/huangfu-tf_chipseq-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/remap_chipseq-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s05-atac_chip_links.dir/01-atac_overlaps/tobias-atac_overlaps.tsv.gz',
		'data/tf-gene-mapping/s04-atac_gene_links.dir/01-atac_tss_links/ESC_DE-atac_tss_links.tsv',
		'data/tf-gene-mapping/s03-tf_binding.dir/05-dataset_table/TF_binding-merged-dataset_table.tsv',
		'data/tf-gene-mapping/s01-tss_definition.dir/07-gene_tables/ESC_DE-gene_table.tsv',
		'data/tf-gene-mapping/s04-atac_gene_links.dir/05-multiome_atac_links/ESC_DE-multiome_atac_links.tsv',
	],
	'data/tf-gene-mapping/s06-enrichment.dir/02-tf_gene_scores/TF_binding-tf_gene_binding_scores.tsv'
)

def makeTfGeneBindingScores(infiles, outfile):

	# Run
	run_r_job('make_tf_gene_binding_scores', infiles, outfile, W='06:00', GB=150, n=1)

#############################################
########## 3. Calculate enrichment
#############################################

def generate_enrichment_tasks():
	tf_links = 'data/tf-gene-mapping/s06-enrichment.dir/01-tf_gene_links/TF_binding-tf_gene_links.tsv'
	gene_set_files = (
		'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/hotspot_perturbseq/DE-hotspot_modules.tsv',
		'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/gmt/GO_Biological_Process_2026.tsv',
		'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/ESC_DE-gene_clustering_data_var0.3_k7_top2000_unfiltered.tsv'
	)
	for gene_set_file in sorted(gene_set_files):
		gene_set_category = os.path.dirname(os.path.relpath(gene_set_file, 'data/perturbseq-regression/s03-gsea.dir/02-gene_sets'))
		gene_set_name     = os.path.splitext(os.path.basename(gene_set_file))[0]
		outfile = f'data/tf-gene-mapping/s06-enrichment.dir/03-enrichment/{gene_set_category}/{gene_set_name}-tf_module_enrichment.tsv'
		yield ([tf_links, gene_set_file], outfile)

@follows(makeTfGeneLinks)
@files(generate_enrichment_tasks)

def getTfModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('get_tf_module_enrichment', infiles, outfile, W='01:00', GB=100, n=1, print_outfile=False)

#############################################
########## 4. Calculate enrichment (per-dataset)
#############################################

def generate_dataset_enrichment_tasks():
	tf_links = 'data/tf-gene-mapping/s06-enrichment.dir/01-tf_gene_links/TF_binding-tf_gene_links.tsv'
	gene_set_files = (
		'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/hotspot_perturbseq/DE-hotspot_modules.tsv',
		'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/gmt/GO_Biological_Process_2026.tsv',
		'data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/ESC_DE-gene_clustering_data_var0.3_k7_top2000_unfiltered.tsv'
	)
	for gene_set_file in sorted(gene_set_files):
		gene_set_category = os.path.dirname(os.path.relpath(gene_set_file, 'data/perturbseq-regression/s03-gsea.dir/02-gene_sets'))
		gene_set_name     = os.path.splitext(os.path.basename(gene_set_file))[0]
		outfile = f'data/tf-gene-mapping/s06-enrichment.dir/03-enrichment/{gene_set_category}/{gene_set_name}-tf_dataset_module_enrichment.tsv'
		yield ([tf_links, gene_set_file], outfile)

@follows(makeTfGeneLinks)
@files(generate_dataset_enrichment_tasks)

def getTfDatasetModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('get_tf_dataset_module_enrichment', infiles, outfile, W='03:00', GB=150, n=1, print_outfile=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
