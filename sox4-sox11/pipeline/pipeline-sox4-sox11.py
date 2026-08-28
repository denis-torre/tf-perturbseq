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
# All TOBIAS TF footprint beds at ES_0h (used for the motif-matched gprofiler background, not just SOX4/SOX11)
all_tf_bed_files = glob.glob('data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/*/beds/*_all.bed')

#######################################################
#######################################################
########## S1. SOX4/Sox11 ES0h target genes and networks
#######################################################
#######################################################

#############################################
########## 1. SOX4/Sox11 ES0h motif-under-peak peaks
#############################################

@transform('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak',
		   regex(r'.*/(.*)-genrich.narrowPeak'),
		   add_inputs('data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/Sox11_MA0869.3/beds/Sox11_MA0869.3_all.bed',
					  'data/bulk-atacseq/s05-tobias.dir/04-tf_binding/ES_0h/SOX4_MA0867.3/beds/SOX4_MA0867.3_all.bed'),
		   r'data/sox4-sox11/s01-tf_target_network.dir/01-motif_to_peak/\1-sox4_sox11_motif_to_peak.tsv')

def getEsPeaksWithSox4Sox11Motifs(infiles, outfile):

	# Run
	run_r_job('get_es_peaks_with_sox4_sox11_motifs', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 1.2 ES0h motif-under-peak peaks, any TF (for a motif-matched gprofiler background)
#############################################

@transform('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ES_0h/ES_0h-genrich.narrowPeak',
		   regex(r'.*/(.*)-genrich.narrowPeak'),
		   add_inputs(*all_tf_bed_files),
		   r'data/sox4-sox11/s01-tf_target_network.dir/01-motif_to_peak/\1-any_tf_motif_to_peak.tsv')

def getEsPeaksWithAnyTfMotif(infiles, outfile):

	# Run - heavy (~880 TF beds), submit to the cluster rather than running locally
	run_r_job('get_es_peaks_with_any_tf_motif', infiles, outfile, W='02:00', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. TF-resolved target edges
#############################################

@subdivide(getEsPeaksWithSox4Sox11Motifs,
		   regex(r'(.*)/s01-tf_target_network.dir/01-motif_to_peak/(.*)-sox4_sox11_motif_to_peak.tsv'),
		   add_inputs('data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv',
					  'data/tf-gene-mapping/s04-atac_gene_links.dir/05-multiome_atac_links/ESC_DE-multiome_atac_links.tsv',
					  'data/tf-gene-mapping/s04-atac_gene_links.dir/03-multiome_links/ESC_DE-multiome_links.tsv'),
		   r'\1/s01-tf_target_network.dir/02-peak_to_gene/\2-sox4_sox11_peak_to_gene_padj*.tsv',
		   r'\1/s01-tf_target_network.dir/02-peak_to_gene/\2-sox4_sox11_peak_to_gene_padj{padj_threshold}.tsv')

def getSox4Sox11TargetEdges(infiles, outfiles, outfileRoot):

	# Run
	run_r_job('get_sox4_sox11_target_edges', infiles, outfileRoot, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3.1 Union gene set (SOX4/SOX11 targets)
#############################################

@transform(getSox4Sox11TargetEdges,
		   regex(r'(.*)/s01-tf_target_network.dir/02-peak_to_gene/(.*)-sox4_sox11_peak_to_gene_padj(.*).tsv'),
		   r'\1/s01-tf_target_network.dir/03-genesets/padj\3/\2-sox4_sox11_geneset.tsv')

def writeSox4Sox11GeneSet(infile, outfile):

	# Run
	run_r_job('write_sox4_sox11_gene_set', infile, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3.2 Background gene set (SOX4/SOX11 targets)
#############################################

@transform(getSox4Sox11TargetEdges,
		   regex(r'(.*)/s01-tf_target_network.dir/02-peak_to_gene/(.*)-sox4_sox11_peak_to_gene_padj(.*).tsv'),
		   add_inputs('data/tf-gene-mapping/s04-atac_gene_links.dir/03-multiome_links/ESC_DE-multiome_links.tsv'),
		   r'\1/s01-tf_target_network.dir/03-genesets/padj\3/\2-sox4_sox11_background.tsv')

def writeSox4Sox11BackgroundGeneSet(infiles, outfile):

	# Run
	run_r_job('write_sox4_sox11_background_gene_set', infiles, outfile, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3.3 Motif-matched background gene set (any TF, not just SOX4/SOX11)
#############################################

@transform(getSox4Sox11TargetEdges,
		   regex(r'(.*)/s01-tf_target_network.dir/02-peak_to_gene/(.*)-sox4_sox11_peak_to_gene_padj(.*).tsv'),
		   add_inputs(getEsPeaksWithAnyTfMotif,
					  'data/tf-gene-mapping/s02-atacseq.dir/ESC_DE-atac_peak_table.tsv',
					  'data/tf-gene-mapping/s04-atac_gene_links.dir/05-multiome_atac_links/ESC_DE-multiome_atac_links.tsv',
					  'data/tf-gene-mapping/s04-atac_gene_links.dir/03-multiome_links/ESC_DE-multiome_links.tsv'),
		   r'\1/s01-tf_target_network.dir/03-genesets/padj\3/\2-sox4_sox11_motif_matched_background.tsv')

def writeSox4Sox11MotifMatchedBackgroundGeneSet(infiles, outfile):

	# Run
	run_r_job('write_sox4_sox11_motif_matched_background_gene_set', infiles, outfile, W='00:10', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4.1 Pathway enrichment (gprofiler) - all-multiome-linked background
#############################################

@transform(writeSox4Sox11GeneSet,
		   regex(r'(.*)/s01-tf_target_network.dir/03-genesets/padj(.*)/(.*)-sox4_sox11_geneset.tsv'),
		   add_inputs(r'\1/s01-tf_target_network.dir/03-genesets/padj\2/\3-sox4_sox11_background.tsv'),
		   r'\1/s01-tf_target_network.dir/04-gprofiler/\3-sox4_sox11_gprofiler_padj\2.tsv')

def runSox4Sox11PathwayEnrichment(infiles, outfile):

	# Run
	run_r_job('run_sox4_sox11_pathway_enrichment', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4.2 Pathway enrichment (gprofiler) - motif-matched (any-TF) background
#############################################

@transform(writeSox4Sox11GeneSet,
		   regex(r'(.*)/s01-tf_target_network.dir/03-genesets/padj(.*)/(.*)-sox4_sox11_geneset.tsv'),
		   add_inputs(r'\1/s01-tf_target_network.dir/03-genesets/padj\2/\3-sox4_sox11_motif_matched_background.tsv'),
		   r'\1/s01-tf_target_network.dir/04-gprofiler/\3-sox4_sox11_gprofiler_motif_bg_padj\2.tsv')

def runSox4Sox11PathwayEnrichmentMotifBackground(infiles, outfile):

	# Run
	run_r_job('run_sox4_sox11_pathway_enrichment', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 5. Filter to ES dKO downregulated genes
#############################################

@subdivide(getSox4Sox11TargetEdges,
		   regex(r'(.*)/s01-tf_target_network.dir/02-peak_to_gene/(.*)-sox4_sox11_peak_to_gene_padj(.*).tsv'),
		   add_inputs('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv'),
		   r'\1/s01-tf_target_network.dir/05-deg_filtered/padj\3/\2-sox4_sox11_dko_down_log2fc*.txt',
		   r'\1/s01-tf_target_network.dir/05-deg_filtered/padj\3/\2-sox4_sox11_dko_down_log2fc{lfc_threshold}.txt')

def filterDkoDownGenes(infiles, outfiles, outfileRoot):

	# Run
	run_r_job('filter_dko_down_genes', infiles, outfileRoot, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 6. TF-peak-gene Cytoscape network (no Venn/GO facets yet)
#############################################

@transform(filterDkoDownGenes,
		   regex(r'(.*)/s01-tf_target_network.dir/05-deg_filtered/padj(.*)/(.*)-sox4_sox11_dko_down_log2fc(.*).txt'),
		   add_inputs(r'\1/s01-tf_target_network.dir/02-peak_to_gene/\3-sox4_sox11_peak_to_gene_padj\2.tsv'),
		   r'\1/s01-tf_target_network.dir/06-cytoscape/padj\2/\3-sox4_sox11_dko_down_log2fc\4/nodes.tsv')

def exportSox4Sox11CytoscapeNetwork(infiles, outfile):

	# Run
	run_r_job('export_sox4_sox11_cytoscape_network', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

# #############################################
# ########## 7. Per-gene target table (with DE stats)
# #############################################

# @transform(getSox4Sox11TargetEdges,
# 		   regex(r'(.*)/s02-peak_to_gene.dir/(.*)-sox4_sox11_peak_to_gene_padj(.*).tsv'),
# 		   add_inputs('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/SOX4_SOX11_KO_ES_sox_ko/Ctrl_ES-vs-dKO_ES.tsv',
# 					  '/home/torred1/pipelines/tf-perturbseq/data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv'),
# 		   r'\1/s05-tf_to_gene.dir/\2-sox4_sox11_tf_to_gene_padj\3.tsv')

# def getSox4Sox11TargetGenes(infiles, outfile):

# 	# Run
# 	run_r_job('get_sox4_sox11_target_genes', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

# #############################################
# ########## 8. dKO-down 2-way Venn Cytoscape export
# #############################################

# @transform(getSox4Sox11TargetGenes,
# 		   regex(r'(.*)/s05-tf_to_gene.dir/(.*)-sox4_sox11_tf_to_gene_padj(.*).tsv'),
# 		   add_inputs(r'\1/s02-peak_to_gene.dir/\2-sox4_sox11_peak_to_gene_padj\3.tsv',
# 					  'data/tf-database/s10-gene_ontology.dir/go_term_table.tsv',
# 					  'data/tf-database/s10-gene_ontology.dir/go_gene_table.tsv.gz',
# 					  '/data1/huangfud/torred1/genome-indices/human/hg38/generif.tsv'),
# 		   r'\1/s06-dko_down_venn2_cytoscape.dir/sox4_sox11_dko_down_venn2_cytoscape_nodes_padj\3.tsv')

# def exportDkoDownVennCytoscape(infiles, outfile):

# 	# Run
# 	run_r_job('export_dko_down_venn_cytoscape', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)


##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')