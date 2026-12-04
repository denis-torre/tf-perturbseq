#################################################################
#################################################################
############### GSEA scores ################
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
r_source = 'pipeline/scripts/gsea-scores.R'
py_source = 'pipeline/scripts/GseaScores.py'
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
sys.path.append('pipeline/scripts')
import GseaScores as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
# ARCHS4: approved series reviews (source of truth for which comparisons exist) and gene annotations
archs4_review_dir = '/home/torred1/pipelines/tf-perturbseq/archs4-census/pipeline/GEO/review'
archs4_gene_annotations = 'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv'

# SOX4/SOX11 KO counts on the ARCHS4 build (alternate haplotypes collapsed, as in archs4-census)
sox_archs4_counts = 'data/bulk-rnaseq/s04-expression.dir/archs4/SOX4_SOX11_KO/SOX4_SOX11_KO-counts_collapsed.tsv'

# SOX4/SOX11 KO vs control comparisons, one per stage
sox_comparisons = [(f'Ctrl_{stage}', f'{genotype}_{stage}') for stage in ['ES', 'DE'] for genotype in ['SOX4_KO', 'SOX11_KO', 'SOX11_SOX4_dKO']]

# Gene-set library: one collection per file
geneset_dir = 'data/perturbseq-regression/s03-gsea.dir/02-gene_sets'
geneset_files = sorted(glob.glob(f'{geneset_dir}/gmt/*.tsv')) + \
	sorted(glob.glob(f'{geneset_dir}/hotspot_perturbseq/*-hotspot_modules.tsv')) + \
	sorted(glob.glob(f'{geneset_dir}/mfuzz/DE_timecourse-gene_clustering_data_var0.3_k6_top*.tsv')) + \
	['data/lineage-scores/s01-genesets.dir/lineage_stage_v18/default/lineage_stage_v18-gene_sets.tsv']

#######################################################
#######################################################
########## S1. Differential expression
#######################################################
#######################################################

#############################################
########## 1. DESeq2 - SOX4/SOX11 KO, ARCHS4 build
#############################################
# Fit as in archs4-census run_deseq2: one control vs perturbation fit per comparison, apeglm shrinkage

def deseqJobs():
	for control, perturbation in sox_comparisons:
		outfile = f'data/gsea-scores/s01-deseq2.dir/sox_archs4/{control}-vs-{perturbation}/{control}-vs-{perturbation}-deseq2.tsv'
		yield [sox_archs4_counts, archs4_gene_annotations], outfile, [control, perturbation]

@files(deseqJobs)

def runDeseq2(infiles, outfile, additional_params):

	# Run
	run_r_job('run_deseq2', infiles, outfile, W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=additional_params)

#######################################################
#######################################################
########## S2. GSEA
#######################################################
#######################################################

#############################################
########## 1. fgsea
#############################################
# One job per comparison, every collection, with the same ranking, seed and settings.
# Sources: ARCHS4 public comparisons (approved reviews), SOX4/SOX11 KO on Ensembl 112 (bulk-rnaseq per-stage fits, ashr),
# SOX4/SOX11 KO on the ARCHS4 build (S1, apeglm). Ranking column is the shrunken log2 fold change of each table

def gseaJobs():

	# ARCHS4
	for comparison_id in P.approvedComparisons(archs4_review_dir):
		de_file = f'data/archs4-census/s03-deseq.dir/{comparison_id}/archs4-{comparison_id}-deseq2.tsv'
		yield [de_file] + geneset_files, f'data/gsea-scores/s02-gsea.dir/archs4/{comparison_id}/{comparison_id}-gsea.tsv', ['lfcShrunk']

	# SOX4/SOX11 KO
	for control, perturbation in sox_comparisons:
		comparison_id = f'{control}-vs-{perturbation}'
		stage = control.split('_')[-1]
		de_files = {
			'sox_ensembl112': f'data/bulk-rnaseq/s06-differential_expression.dir/SOX4_SOX11_KO_{stage}/{comparison_id}.tsv',
			'sox_archs4': f'data/gsea-scores/s01-deseq2.dir/sox_archs4/{comparison_id}/{comparison_id}-deseq2.tsv'
		}
		lfc_columns = {'sox_ensembl112': 'log2FoldChange', 'sox_archs4': 'lfcShrunk'}
		for source, de_file in de_files.items():
			yield [de_file] + geneset_files, f'data/gsea-scores/s02-gsea.dir/{source}/{comparison_id}/{comparison_id}-gsea.tsv', [lfc_columns[source]]

@follows(runDeseq2)

@files(gseaJobs)

def runGsea(infiles, outfile, additional_params):

	# Run
	run_r_job('run_gsea', infiles, outfile, W='06:00', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=additional_params)

#######################################################
#######################################################
########## S3. Merge
#######################################################
#######################################################

#############################################
########## 1. Merge GSEA
#############################################
# Every comparison in one long table, leading edges left in the per-comparison files

@merge(runGsea,
	   'data/gsea-scores/s03-merged.dir/gsea_scores-merged.tsv.gz')

def mergeGsea(infiles, outfile):

	# Run
	run_r_job('merge_gsea', infiles, outfile, W='00:30', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S4. Lineage scores
#######################################################
#######################################################
# Whether the primed loss-of-function comparisons raise the lineage_stage_v18 Mesendoderm set more than the Neuroectoderm set,
# by significance calls and by rank-biserial, the latter also against random gene sets matched on expression and fold-change variance (see test_lineage_asymmetry)

primed_lof_comparisons = P.primedLofComparisons(archs4_review_dir)
lineage_geneset_file = 'data/lineage-scores/s01-genesets.dir/lineage_stage_v18/default/lineage_stage_v18-gene_sets.tsv'
null_set_file = 'data/gsea-scores/s04-lineage_scores.dir/01-null_sets/lineage_stage_v18-null_sets.tsv'

# Left out of the S8 network in archs4-census for comparison-specific reasons; kept here, dropped only in a sensitivity test
network_excluded_comparisons = ['GSE99202__YAP1_CTNNB1_dKO_0h', 'GSE279072__ZMYND11_KO', 'GSE279072__ZMYND11_Het', 'GSE141214__XACT_KO']

#############################################
########## 1. Matched null sets
#############################################
# 1,000 random sets per lineage set, matched gene by gene on mean expression and fold-change variance across the primed loss-of-function comparisons

@merge([f'data/archs4-census/s03-deseq.dir/{x}/archs4-{x}-deseq2.tsv' for x in primed_lof_comparisons] + [lineage_geneset_file],
	   null_set_file)

def buildNullSets(infiles, outfile):

	# Run
	run_r_job('build_null_sets', infiles, outfile, W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Null set scoring
#############################################
# fgsea through run_gsea, so the null sets get the same ranking and settings as S2, plus the rank-biserial of every set.
# The primed loss-of-function comparisons and the ES SOX4/SOX11 KOs on the ARCHS4 build

def nullScoringJobs():

	# ARCHS4
	for comparison_id in primed_lof_comparisons:
		de_file = f'data/archs4-census/s03-deseq.dir/{comparison_id}/archs4-{comparison_id}-deseq2.tsv'
		yield [de_file, null_set_file, lineage_geneset_file], f'data/gsea-scores/s04-lineage_scores.dir/02-null_scores/archs4/{comparison_id}/{comparison_id}-null_scores.tsv', ['lfcShrunk']

	# SOX4/SOX11 KO, ES
	for control, perturbation in sox_comparisons:
		if control == 'Ctrl_ES':
			comparison_id = f'{control}-vs-{perturbation}'
			de_file = f'data/gsea-scores/s01-deseq2.dir/sox_archs4/{comparison_id}/{comparison_id}-deseq2.tsv'
			yield [de_file, null_set_file, lineage_geneset_file], f'data/gsea-scores/s04-lineage_scores.dir/02-null_scores/sox_archs4/{comparison_id}/{comparison_id}-null_scores.tsv', ['lfcShrunk']

@follows(buildNullSets, runDeseq2)

@files(nullScoringJobs)

def scoreNullSets(infiles, outfile, additional_params):

	# Run
	run_r_job('score_null_sets', infiles, outfile, W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=additional_params)

#############################################
########## 3. Tests
#############################################
# One table of every test (effect size, 95% CI, p, n), plus a per-comparison table and the leave-one-series-out results

@follows(mergeGsea)

@merge([scoreNullSets, 'data/gsea-scores/s03-merged.dir/gsea_scores-merged.tsv.gz'] + sorted(set(primed_lof_comparisons.values())),
	   'data/gsea-scores/s04-lineage_scores.dir/03-tests/lineage_asymmetry-tests.tsv')

def testLineageAsymmetry(infiles, outfile):

	# Run
	run_r_job('test_lineage_asymmetry', infiles, outfile, conda_env='env', W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=network_excluded_comparisons)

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