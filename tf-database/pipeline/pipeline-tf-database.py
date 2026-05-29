#################################################################
#################################################################
############### TF-PerturbSeq database ################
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
r_source = 'pipeline/scripts/tf-database.R'
py_source = 'pipeline/scripts/TfDatabase.py'
q = 'cpu'
W = '00:30'
GB = 5
n = 1
mkdir_val = True

# 2.3 Wrappers
# CMD
def run_job(cmd_str, outfile, W=W, GB=GB, n=n, q=q, **kwargs):
	lsf.run_job(cmd_str, outfile, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

# R
def run_r_job(func_name, func_input, outfile, W=W, GB=GB, n=n, q=q, **kwargs):
	lsf.run_r_job(func_name, func_input, outfile, r_source=r_source, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

# Py
def run_py_job(func_name, func_input, outfile, W=W, GB=GB, n=n, q=q, **kwargs):
	lsf.run_py_job(func_name, func_input, outfile, py_source=py_source, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

##### 3. Custom script imports #####
# 3.1 Python
#sys.path.append('pipeline/scripts')
#import TfDatabase as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
# Source paths (from tf-gene-mapping pipeline output)
gene_table_src        = 'data/tf-gene-mapping/s01-tss_definition.dir/07-gene_tables/ESC_DE-gene_table.tsv'
gene_tss_table_src    = 'data/tf-gene-mapping/s01-tss_definition.dir/07-gene_tables/ESC_DE-gene_tss_table.tsv'
atac_peak_table_src   = 'data/tf-gene-mapping/s03-tf_binding.dir/05-atac_peak_table/ESC_DE-atac_peak_table.tsv'
atac_peak_counts_src  = 'data/tf-gene-mapping/s03-tf_binding.dir/05-atac_peak_table/ESC_DE-atac_peak_counts.tsv'
dataset_table_src     = 'data/tf-gene-mapping/s03-tf_binding.dir/07-dataset_table/TF_binding-merged-dataset_table.tsv'
tf_peaks_src          = 'data/tf-gene-mapping/s03-tf_binding.dir/08-merged_chip_peaks/TF_binding-merged_peaks.tsv.gz'
atac_tf_overlaps_src  = 'data/tf-gene-mapping/s03-tf_binding.dir/08-merged_chip_peaks/TF_binding-merged_atac_tf_overlaps.tsv.gz'
gene_region_table_src = 'data/tf-gene-mapping/s04-gene_regions.dir/ESC_DE-merged_gene_region_table.tsv'
tf_gene_overlaps_src  = 'data/tf-gene-mapping/s05-tf_gene_overlaps.dir/ESC_DE-merged_tf_gene_overlaps.tsv.gz'
tf_gene_links_src     = 'data/tf-gene-mapping/s06-enrichment.dir/01-tf_gene_links/TF_binding-tf_gene_links.tsv'
# mfuzz + hotspot only — GMT files are processed separately (too large to bind_rows)
enrichment_src        = sorted(
	glob.glob('data/tf-gene-mapping/s06-enrichment.dir/02-enrichment/mfuzz/*-tf_module_enrichment.tsv') +
	glob.glob('data/tf-gene-mapping/s06-enrichment.dir/02-enrichment/hotspot_perturbseq/*-tf_module_enrichment.tsv')
)
gmt_enrichment_src    = sorted(glob.glob('data/tf-gene-mapping/s06-enrichment.dir/02-enrichment/gmt/*-tf_module_enrichment.tsv'))
multiome_src          = sorted(glob.glob('data/tf-gene-mapping/s02-multiome.dir/*/*.bed'))
active_guides_src     = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/s01-active_guides.dir/DE-active_guides.csv'
de_coefs_src          = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/rawdata/regression_v2/DE_coefs.hdf'
hgnc_src              = 'data/tf-database/rawdata/hgnc/hgnc_complete_set.txt'
de_adj_ps_src         = '/home/torred1/pipelines/tf-perturbseq/perturbseq-regression/data/perturbseq-regression/rawdata/regression_v2/DE_adj_ps.hdf'
hotspot_modules_src   = 'data/hotspot-modules/s03-selected_modules.dir/DE/DE-hotspot_modules.tsv'
mfuzz_k7_src          = 'data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/var0.3/ESC_DE-gene_clustering_data_var0.3_k7.tsv'
go_obo_src            = 'data/tf-database/rawdata/gene_ontology/go.obo'
gene2go_src           = 'data/tf-database/rawdata/gene_info/gene2go.gz'
gene2ensembl_src      = 'data/tf-database/rawdata/gene_info/gene2ensembl.gz'
bulk_expression_src   = 'data/bulk-rnaseq/s03-expression.dir/ESC_DE-merged_expression.tsv'
gsea_src              = sorted(glob.glob('data/perturbseq-regression/s03-gsea.dir/03-results/DE/*.tsv'))
mfuzz_gprofiler_src   = 'data/bulk-rnaseq/s05-gene_clustering.dir/4-gprofiler/var0.3/ESC_DE-gene_clustering_data_var0.3_k7_gprofiler.tsv'
hotspot_sub_gp_src    = 'data/hotspot-modules/s04-pathway_enrichment.dir/01-gprofiler/DE/DE-gprofiler_submodule.tsv'
hotspot_super_gp_src  = 'data/hotspot-modules/s04-pathway_enrichment.dir/01-gprofiler/DE/DE-gprofiler_supermodule.tsv'

# Processed output (tf-database)
dataset_table_out = 'data/tf-database/s03-tf_binding.dir/TF_binding-merged-dataset_table.tsv'

# All processed tables fed into the SQLite builder (order matches unpack in TfDatabase.py)
db_infiles = [
	'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv',
	'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_tss_table.tsv',
	'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_table.tsv',
	'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_counts.tsv',
	'data/tf-database/s02-atac_tables.dir/ESC_DE-multiome_linked_peaks.tsv',
	'data/tf-database/s03-tf_binding.dir/TF_binding-merged-dataset_table.tsv',
	'data/tf-database/s03-tf_binding.dir/TF_binding-dataset_gene_table.tsv',
	'data/tf-database/s03-tf_binding.dir/TF_binding-merged_peaks.tsv.gz',
	'data/tf-database/s03-tf_binding.dir/TF_binding-merged_atac_tf_overlaps.tsv.gz',
	'data/tf-database/s04-gene_regions.dir/ESC_DE-merged_gene_region_table.tsv',
	'data/tf-database/s05-tf_gene_overlaps.dir/ESC_DE-merged_tf_gene_overlaps.tsv.gz',
	'data/tf-database/s06-tf_gene_links.dir/TF_binding-tf_gene_links.tsv',
	'data/tf-database/s07-tf_module_enrichment.dir/TF_binding-tf_module_enrichment.tsv',
	'data/tf-database/s07-tf_module_enrichment.dir/TF_binding-gmt_enrichment.tsv',
	'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv',
	'data/tf-database/s09-perturbseq_de.dir/DE-de_results.tsv.gz',
	'data/tf-database/s10-gene_modules.dir/ESC_DE-gene_module_table.tsv',
	'data/tf-database/s11-gene_ontology.dir/go_term_table.tsv',
	'data/tf-database/s12-go_module_enrichment.dir/go_module_enrichment.tsv',
	'data/tf-database/s13-go_gene.dir/go_gene_table.tsv.gz',
	'data/tf-database/s14-gsea.dir/gsea_grna_table.tsv.gz',
	'data/tf-database/s14-gsea.dir/gsea_tf_table.tsv',
	'data/tf-database/s15-bulk_expression.dir/ESC_DE-bulk_expression.tsv.gz',
	'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv',
]

#######################################################
#######################################################
########## S1. Gene tables
#######################################################
#######################################################

#############################################
########## 1. Gene table
#############################################

@files([gene_table_src,
		'/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112.gtf',
		'data/tf-database/rawdata/gene_info/gene2ensembl.gz',
		'data/tf-database/rawdata/gene_info/gene_info.gz',
		'data/tf-database/rawdata/gene_info/gene_summary.gz',
		de_coefs_src,
		hgnc_src,
		bulk_expression_src],
	   'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv')

def prepareGeneTable(infiles, outfile):

	# Run
	run_r_job('prepare_gene_table', infiles, outfile, W='00:10', GB=15, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Gene TSS table
#############################################

@files(gene_tss_table_src,
	   'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_tss_table.tsv')

def prepareGeneTssTable(infile, outfile):

	# Run
	run_r_job('prepare_gene_tss_table', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Gene synonym table
#############################################

@follows(prepareGeneTable)
@files([hgnc_src,
		'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv'],
	   'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv')

def prepareGeneSynonymTable(infiles, outfile):

	# Run
	run_r_job('prepare_gene_synonym_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. ATAC tables
#######################################################
#######################################################

#############################################
########## 1. ATAC peak table
#############################################

@files(atac_peak_table_src,
	   'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_table.tsv')

def prepareAtacPeakTable(infile, outfile):

	# Run
	run_r_job('prepare_atac_peak_table', infile, outfile, W='00:05', GB=2, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. ATAC peak counts
#############################################

@files(atac_peak_counts_src,
	   'data/tf-database/s02-atac_tables.dir/ESC_DE-atac_peak_counts.tsv')

def prepareAtacPeakCounts(infile, outfile):

	# Run
	run_r_job('prepare_atac_peak_counts', infile, outfile, W='00:15', GB=15, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Multiome linked peaks
#############################################

@files(multiome_src + [gene_table_src],
	   'data/tf-database/s02-atac_tables.dir/ESC_DE-multiome_linked_peaks.tsv')

def prepareMultiomePeakTable(infiles, outfile):

	# Run
	run_r_job('prepare_multiome_peak_table', infiles, outfile, W='00:05', GB=2, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S3. TF binding tables
#######################################################
#######################################################

#############################################
########## 1. TF dataset table
#############################################

@files([dataset_table_src, gene_table_src],
	   dataset_table_out)

def prepareTfDatasetTable(infiles, outfile):

	# Run
	run_r_job('prepare_tf_dataset_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. TF dataset gene table
#############################################

@follows(prepareTfDatasetTable)
@files([dataset_table_out, gene_table_src],
	   'data/tf-database/s03-tf_binding.dir/TF_binding-dataset_gene_table.tsv')

def prepareTfDatasetGeneTable(infiles, outfile):

	# Run
	run_r_job('prepare_tf_dataset_gene_table', infiles, outfile, W='00:15', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. TF peaks
#############################################

@files(tf_peaks_src,
	   'data/tf-database/s03-tf_binding.dir/TF_binding-merged_peaks.tsv.gz')

def linkTfPeaks(infile, outfile):

	# Symlink
	run_job(f'ln -sf "$(realpath \'{infile}\')" "{outfile}"', outfile, run_locally=True)

#############################################
########## 4. ATAC-TF overlaps
#############################################

@files(atac_tf_overlaps_src,
	   'data/tf-database/s03-tf_binding.dir/TF_binding-merged_atac_tf_overlaps.tsv.gz')

def linkAtacTfOverlaps(infile, outfile):

	# Symlink
	run_job(f'ln -sf "$(realpath \'{infile}\')" "{outfile}"', outfile, run_locally=True)

#######################################################
#######################################################
########## S4. Gene region table
#######################################################
#######################################################

#############################################
########## 1. Gene region table
#############################################

@files([gene_region_table_src, gene_table_src],
	   'data/tf-database/s04-gene_regions.dir/ESC_DE-merged_gene_region_table.tsv')

def prepareGeneRegionTable(infiles, outfile):

	# Run
	run_r_job('prepare_gene_region_table', infiles, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S5. TF-gene overlaps
#######################################################
#######################################################

#############################################
########## 1. TF-gene overlaps
#############################################

@files(tf_gene_overlaps_src,
	   'data/tf-database/s05-tf_gene_overlaps.dir/ESC_DE-merged_tf_gene_overlaps.tsv.gz')

def linkTfGeneOverlaps(infile, outfile):

	# Symlink
	run_job(f'ln -sf "$(realpath \'{infile}\')" "{outfile}"', outfile, run_locally=True)

#######################################################
#######################################################
########## S6. TF-gene links
#######################################################
#######################################################

#############################################
########## 1. TF-gene links with FKs
#############################################

@follows(prepareTfDatasetTable)
@files([tf_gene_links_src, dataset_table_out, gene_table_src],
	   'data/tf-database/s06-tf_gene_links.dir/TF_binding-tf_gene_links.tsv')

def prepareTfGeneLinks(infiles, outfile):

	# Run
	run_r_job('prepare_tf_gene_links', infiles, outfile, W='00:15', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S7. TF module enrichment
#######################################################
#######################################################

#############################################
########## 1. Merged enrichment table
#############################################

@follows(prepareTfDatasetTable)
@files(enrichment_src + [dataset_table_out],
	   'data/tf-database/s07-tf_module_enrichment.dir/TF_binding-tf_module_enrichment.tsv')

def prepareTfModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('prepare_tf_module_enrichment', infiles, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. GMT enrichment (chunked, filtered)
#############################################

@follows(prepareTfDatasetTable)
@files(gmt_enrichment_src + [dataset_table_out],
	   'data/tf-database/s07-tf_module_enrichment.dir/TF_binding-gmt_enrichment.tsv')

def prepareGmtEnrichment(infiles, outfile):

	# Run — large files (up to 12GB each), processed one at a time; GB=100 needed
	run_r_job('prepare_gmt_enrichment', infiles, outfile, W='02:00', GB=100, n=1, run_locally=False, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S9. PerturbSeq DE results
##################################################
##################################################

#############################################
########## 1. gRNA table
#############################################

@files([active_guides_src, gene_table_src],
	   'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv')

def prepareGrnaTable(infiles, outfile):

	# Run
	run_r_job('prepare_grna_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. DE results
#############################################

@follows(prepareGrnaTable)
@files([de_coefs_src, de_adj_ps_src,
		'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv',
		gene_table_src],
	   'data/tf-database/s09-perturbseq_de.dir/DE-de_results.tsv.gz')

def prepareDeResults(infiles, outfile):

	# Run
	run_r_job('prepare_de_results', infiles, outfile, W='00:30', GB=20, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S10. Gene module table
##################################################
##################################################

#############################################
########## 1. Gene module table
#############################################

@files([hotspot_modules_src, mfuzz_k7_src, gene_table_src],
	   'data/tf-database/s10-gene_modules.dir/ESC_DE-gene_module_table.tsv')

def prepareGeneModuleTable(infiles, outfile):

	# Run
	run_r_job('prepare_gene_module_table', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S11. Gene ontology terms
##################################################
##################################################

#############################################
########## 1. GO term table
#############################################

@files(go_obo_src,
	   'data/tf-database/s11-gene_ontology.dir/go_term_table.tsv')

def prepareGoTermTable(infile, outfile):

	# Run
	run_r_job('prepare_go_term_table', infile, outfile, W='00:05', GB=2, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S12. GO module enrichment
##################################################
##################################################

#############################################
########## 1. GO module enrichment table
#############################################

@files([mfuzz_gprofiler_src, hotspot_sub_gp_src, hotspot_super_gp_src],
	   'data/tf-database/s12-go_module_enrichment.dir/go_module_enrichment.tsv')

def prepareGoModuleEnrichment(infiles, outfile):

	# Run
	run_r_job('prepare_go_module_enrichment', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S13. GO gene table
##################################################
##################################################

#############################################
########## 1. GO gene table
#############################################

@files([gene2go_src, gene2ensembl_src, gene_table_src,
		'data/tf-database/s11-gene_ontology.dir/go_term_table.tsv'],
	   'data/tf-database/s13-go_gene.dir/go_gene_table.tsv.gz')

def prepareGoGeneTable(infiles, outfile):

	# Run
	run_r_job('prepare_go_gene_table', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S14. GSEA results
##################################################
##################################################

#############################################
########## 1. GSEA gRNA-level table
#############################################

@files(gsea_src + [
		'data/tf-database/s09-perturbseq_de.dir/DE-grna_table.tsv',
		'data/tf-database/s11-gene_ontology.dir/go_term_table.tsv'],
	   'data/tf-database/s14-gsea.dir/gsea_grna_table.tsv.gz')

def prepareGseaGrnaTable(infiles, outfile):

	# Run
	run_r_job('prepare_gsea_grna_table', infiles, outfile, W='00:15', GB=20, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. GSEA TF-level table
#############################################

@follows(prepareGseaGrnaTable)
@files(['data/tf-database/s14-gsea.dir/gsea_grna_table.tsv.gz', gene_table_src],
	   'data/tf-database/s14-gsea.dir/gsea_tf_table.tsv')

def prepareGseaTfTable(infiles, outfile):

	# Run
	run_r_job('prepare_gsea_tf_table', infiles, outfile, W='00:10', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## S15. Bulk expression
##################################################
##################################################

#############################################
########## 1. Bulk expression table
#############################################

@files(bulk_expression_src,
	   'data/tf-database/s15-bulk_expression.dir/ESC_DE-bulk_expression.tsv.gz')

def prepareBulkExpression(infile, outfile):

	# Run
	run_r_job('prepare_bulk_expression', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
##################################################
########## SQLite database
##################################################
##################################################

#############################################
########## 1. Build and verify database
#############################################

@files(db_infiles,
	   'data/tf-database/sqlite.dir/tf-perturbseq.db')

def buildSqliteDatabase(infiles, outfile):

	# Run
	run_py_job('build_sqlite_database', infiles, outfile, W='08:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Schema diagram
##################################################
##################################################

#############################################
########## 1. ER diagram
#############################################

@files('data/tf-database/sqlite.dir/tf-perturbseq.db',
	   'data/tf-database/sqlite.dir/tf-perturbseq-schema.pdf')

def renderDatabaseSchema(infile, outfile):

	# Run
	run_job(f'eralchemy -i "sqlite:///$(realpath {infile})" -o "{outfile}"', outfile, run_locally=True)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
	print('Done!')
