#################################################################
#################################################################
############### Lineage Scores ################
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
import itertools
import pandas as pd
import numpy as np
# from rpy2.robjects import r, pandas2ri
# pandas2ri.activate()

##### 2. LSF #####
# 2.1 Import
sys.path.append('/home/torred1/pipelines/support')
import job_scheduler as lsf

# 2.2 Default parameters
r_source = 'pipeline/scripts/lineage-scores.R'
py_source = 'pipeline/scripts/LineageScores.py'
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
#import LineageScores as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
# ES-stage perturb-seq regression coefficients (active and all guides), from perturbseq-regression
coefficient_files = glob.glob('data/perturbseq-regression/s03-gsea.dir/01-coefficients/ES/ES-coefficients-*.qs')

# MSigDB C2 gene sets, pulled with msigdbr
msigdb_genesets = ['BHATTACHARYA_EMBRYONIC_STEM_CELL']

# Hotspot submodules from hotspot-modules
hotspot_modules = ['DE-4.1']

# Gene set methods shown as reference rows in every forest plot
reference_methods = ['msigdb', 'hotspot']

# ARCHS4 primed loss-of-function comparisons with their target genes, exported by archs4-census (exportPrimedLofComparisons) from its review JSON
# (comparisons flagged primed_lof), and their DESeq2 results from archs4-census
archs4_comparison_file = 'data/archs4-census/s07-comparison_lists.dir/archs4-primed_lof_comparisons.tsv'
archs4_deseq_files = glob.glob('data/archs4-census/s03-deseq.dir/*/archs4-*-deseq2.tsv')

# SOX4/SOX11 single and double knockout DESeq2 results (ashr-shrunken) from bulk-rnaseq, fit per stage (ES, DE) on kallisto counts processed as in archs4-census
sox_ko_deseq_files = {stage: sorted(glob.glob(f'data/bulk-rnaseq/s06-differential_expression.dir/SOX4_SOX11_KO_{stage.upper()}/Ctrl_*.tsv')) for stage in ['es', 'de']}

# Signatures scored against the gene sets: perturb-seq coefficients, ARCHS4 primed loss-of-function and the SOX4/SOX11 knockouts per stage
# (named <source>-signatures-<universe>.qs; the universe is the panel in the plots)
signature_files = coefficient_files + ['data/lineage-scores/s03-geneset_scores.dir/signatures/ARCHS4-signatures-primed_lof.qs'] + \
	[f'data/lineage-scores/s03-geneset_scores.dir/signatures/SOX4_SOX11-signatures-ko_{stage}.qs' for stage in sox_ko_deseq_files]

# Stage contrasts for lineage_stage versions 4-7: our DE and NE Ensembl 112 kallisto merges (bulk-rnaseq S3) and the ENCODE H1 Polycomb files;
# mfuzz cluster membership of the DE and NE timecourses (bulk-rnaseq S5) for version 5
stage_contrast_input_files = [
	'data/bulk-rnaseq/s04-expression.dir/ensembl112/DE_timecourse/DE_timecourse-merged_expression.tsv',
	'data/bulk-rnaseq/s04-expression.dir/ensembl112/NE_timecourse/NE_timecourse-merged_expression.tsv',
	'data/sox4-sox11/s05-encode_chip_enrichment.dir/02-regulons/ES_0h-encode_h1_histone_chip_tss_window_regulons-all.tsv',
	'data/sox4-sox11/s05-encode_chip_enrichment.dir/02-regulons/ES_0h-encode_h1_chip_tss_window_regulons-all.tsv',
]
stage_contrast_outfiles = [f'data/lineage-scores/s01-genesets.dir/stage_contrasts/stage_contrasts-{x}.tsv.gz' for x in ['contrasts', 'timepoint_tpm', 'genes']]
stage_sample_tpm_outfile = 'data/lineage-scores/s01-genesets.dir/stage_contrasts/stage_contrasts-sample_tpm.tsv.gz'

# Xu et al. NE timecourse (GSE279036, NT set1, 0-240h), kallisto merge from sandbox053 de-vs-ne-timecourse, for the v18-style Xu Neuroectoderm set
xu_ne_expression_file = '/data1/huangfud/torred1/sandbox/sandbox053-de_vs_ne_timecourse/de-vs-ne-timecourse/data/de-vs-ne-timecourse/s07-ne_ext_inputs.dir/NE_ext-merged_expression.tsv'
stage_membership_files = glob.glob('data/bulk-rnaseq/s07-gene_clustering.dir/[DN]E_timecourse/3-cluster_membership/var0.3/*_k[6-9].tsv')

# Parameter grids for lineage_stage versions 4-16: a default and alternative values per parameter (rules in get_stage_genesets_v4 to v9).
# stageGridCombinations() runs the default plus one parameter changed at a time (mode 'oat'), or every combination (mode 'factorial');
# a grid's own 'mode' overrides stage_grid_mode
stage_grid_mode = 'oat'
stage_grids = {
	'v4': {
		'defaults': {'min_lfc': 1, 'retention': 0.5, 'early_onset_h': 24, 'early_peak_h': 36, 'late_onset_h': 48, 'pluri_min_tpm': 10, 'es_filter': 'off', 'size': 50},
		'sweep': {'min_lfc': [1.5, 2], 'retention': [0.3, 0.7], 'early_onset_h': [12, 36], 'early_peak_h': [24, 48], 'late_onset_h': [36, 60], 'es_filter': ['on'], 'size': [25, 100]},
	},
	'v5': {
		'defaults': {'de_k': 6, 'ne_k': 7, 'min_membership': 0.5, 'min_spec': 1, 'es_filter': 'off', 'size': 50},
		'sweep': {'de_k': [7], 'ne_k': [8], 'min_membership': [0.3, 0.7], 'min_spec': [0, 2], 'es_filter': ['on'], 'size': [25, 100]},
	},
	'v6': {
		'defaults': {'min_peak_tpm': 10, 'min_fold': 2, 'retention': 0.5, 'early_onset_h': 24, 'early_peak_h': 36, 'late_onset_h': 48, 'es_filter': 'off', 'size': 50},
		'sweep': {'min_peak_tpm': [5, 20], 'min_fold': [1.5, 4], 'retention': [0.3, 0.7], 'early_onset_h': [12, 36], 'es_filter': ['on'], 'size': [25, 100]},
	},
	'v7': {
		'defaults': {'min_lfc': 1, 'min_peak_tpm': 10, 'min_spec': 1, 'cap': 5, 'early_onset_h': 24, 'early_peak_h': 36, 'late_onset_h': 48, 'retention': 0.5,
					 'min_score': 4, 'min_size': 25, 'max_size': 150, 'es_filter': 'off'},
		'sweep': {'min_peak_tpm': [5, 20], 'min_spec': [0.5, 2], 'cap': [3, 8], 'min_score': [3, 6], 'early_onset_h': [12, 36], 'early_peak_h': [24, 48],
				  'retention': [0.3, 0.7], 'max_size': [100, 200], 'es_filter': ['on']},
	},
	'v8': {
		'defaults': {'min_lfc': 1, 'min_peak_tpm': 10, 'min_spec': 1, 'cap': 5, 'early_onset_h': 24, 'early_peak_h': 36, 'late_onset_h': 48, 'retention': 0.5,
					 'min_score': 4, 'min_score_single': 2, 'min_size': 25, 'max_size': 200, 'rep_check': 'on', 'es_filter': 'off'},
		'sweep': {'min_peak_tpm': [5, 20], 'min_score': [3, 6], 'min_score_single': [1.5, 3], 'early_onset_h': [12, 36], 'early_peak_h': [24, 48],
				  'retention': [0.3, 0.7], 'max_size': [150, 300], 'rep_check': ['off'], 'es_filter': ['on']},
	},
}

# Versions 9 and 10: version 8 with the pluripotency and pseudogene fixes, data only (v9) or also dropping Hallmark generic-response genes (v10);
# both run by get_stage_genesets_v9. Their consensus sets keep the default genes selected in >= stage_consensus_fraction of the variants of
# stage_consensus_parameters (alternative thresholds and timing, not set size or the ES and replicate filters)
for version, exclusion in [('v9', 'none'), ('v10', 'hallmark')]:
	stage_grids[version] = {'defaults': dict(stage_grids['v8']['defaults'], exclusion=exclusion), 'sweep': dict(stage_grids['v8']['sweep'])}
# Versions 11 and 12: versions 9 and 10 with a stricter single-term threshold (min_score_single 3, an 8-fold mean loss for Pluripotency),
# which drops the proliferation and ribosome-biogenesis genes that passed at 2
for version, base in [('v11', 'v9'), ('v12', 'v10')]:
	stage_grids[version] = {'defaults': dict(stage_grids[base]['defaults'], min_score_single=3), 'sweep': dict(stage_grids[base]['sweep'], min_score_single=[2, 4])}
# Versions 13 and 14: version 12 with a narrower (stress and immediate-early only) or broader (plus hypoxia, p53, apoptosis, proliferation,
# interferon) Hallmark exclusion list; lists in STAGE_V9_EXCLUSIONS
for version, exclusion in [('v13', 'narrow'), ('v14', 'broad')]:
	stage_grids[version] = {'defaults': dict(stage_grids['v12']['defaults'], exclusion=exclusion), 'sweep': dict(stage_grids['v12']['sweep'])}
# Version 15: version 12 over every combination of the Pluripotency-only settings (loss threshold, proliferation exclusion, score, baseline floor),
# to loosen the 37-gene Pluripotency set; the lineage sets are the same as version 12
stage_grids['v15'] = {
	'defaults': dict(stage_grids['v12']['defaults'], pluri_score='mean', pluri_exclusion='none', pluri_min_tpm=10),
	'sweep': {'min_score_single': [2, 2.5], 'pluri_exclusion': ['prolif'], 'pluri_score': ['de'], 'pluri_min_tpm': [30]},
	'mode': 'factorial',
}
# Version 16: version 12 with a 5-fold mean loss for Pluripotency (and Shared_exit) and proliferation genes excluded from Pluripotency; its
# consensus grid varies that threshold to 4- and 8-fold
stage_grids['v16'] = {
	'defaults': dict(stage_grids['v12']['defaults'], min_score_single=round(np.log2(5), 4), pluri_exclusion='prolif'),
	'sweep': dict(stage_grids['v12']['sweep'], min_score_single=[2, 3]),
}
# Version 17: version 16 with every set capped at its top 85 genes by score, so the lineage sets share one size (Shared_exit, with fewer passing
# genes, keeps its min_size); a single parameter combination with no consensus set, and the grid kept as a robustness check (without max_size)
stage_grids['v17'] = {
	'defaults': dict(stage_grids['v16']['defaults'], max_size=85),
	'sweep': {key: value for key, value in stage_grids['v16']['sweep'].items() if key != 'max_size'},
}
# Version 18: version 17 with genes tied on the capped score ranked by the uncapped score, so set membership at the size cap never depends on
# row order (the v17 parameter sweep found Definitive_endoderm's top genes tied at the cap); the v17 default sets are unchanged
stage_grids['v18'] = {'defaults': dict(stage_grids['v17']['defaults'], tie_break='uncapped'), 'sweep': dict(stage_grids['v17']['sweep'])}
stage_functions = {'v10': 'v9', 'v11': 'v9', 'v12': 'v9', 'v13': 'v9', 'v14': 'v9', 'v15': 'v9', 'v16': 'v9', 'v17': 'v9', 'v18': 'v9'}
stage_consensus_versions = ['v9', 'v10', 'v11', 'v12', 'v13', 'v14', 'v16']
stage_consensus_parameters = ['min_peak_tpm', 'min_score', 'min_score_single', 'early_onset_h', 'early_peak_h', 'retention']
stage_consensus_fraction = 0.7

# lineage_stage versions run through GSEA and rank-biserial scoring, each as its default and consensus sets (formatStageGenesets)
stage_gsea_versions = ['v16', 'v17', 'v18']

# Mesendoderm network genes: lineage_stage_v18_default GSEA for perturb-seq (all guides, and active guides to flag them) and ARCHS4, our DE timecourse expression
# (its ESC samples give the hESC expression), the ARCHS4 comparison list with its target genes (archs4_comparison_file), and the ARCHS4 gene annotations (biotypes);
# selection rules in get_network_genes
network_gene_files = [
	'data/lineage-scores/s02-gsea.dir/02-results/lineage_stage_v18_default/ES-gsea-lineage_stage_v18_default-gene_sets-all_guides.tsv',
	'data/lineage-scores/s02-gsea.dir/02-results/lineage_stage_v18_default/ES-gsea-lineage_stage_v18_default-gene_sets-active_guides.tsv',
	'data/lineage-scores/s02-gsea.dir/02-results/lineage_stage_v18_default/ARCHS4-gsea-lineage_stage_v18_default-gene_sets-primed_lof.tsv',
	'data/bulk-rnaseq/s04-expression.dir/ensembl112/DE_timecourse/DE_timecourse-merged_expression.tsv',
	archs4_comparison_file,
	'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv',
]

# Genes added to the network by hand, outside the perturb-seq and ARCHS4 rules
network_manual_genes = ['SOX4', 'SOX11']

# Interaction edge sources, downloaded as-is to s06-mesendoderm_network.dir/02-edges/01-downloads/<source>/<file name in the URL>
# STRING v12 physical subnetwork (integrated experiments, databases, text mining) plus its protein info (ENSP -> preferred name);
# BioPlex 3.0 AP-MS networks in HEK293T and HCT116; BioGRID latest release, all organisms (the human file is read from inside the zip);
# HGNC complete set, used to map every source to current HGNC symbols
edge_download_dir = 'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/01-downloads'
edge_downloads = {
	'string': ['https://stringdb-downloads.org/download/protein.physical.links.detailed.v12.0/9606.protein.physical.links.detailed.v12.0.txt.gz',
			   'https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz'],
	'bioplex': ['https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv',
				'https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv'],
	'biogrid': ['https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/BIOGRID-ORGANISM-LATEST.tab3.zip'],
	'hgnc': ['https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt'],
}
edge_download_urls = {f'{edge_download_dir}/{source}/{os.path.basename(url)}': url for source, urls in edge_downloads.items() for url in urls}
hgnc_file = f'{edge_download_dir}/hgnc/hgnc_complete_set.txt'

# Null-normalized gene scores (S7): ES all-guides coefficients, guides split into chunks for the per-guide enrichment scores, hESC TPM filter on
# target genes (both ESC samples of the DE timecourse) and guide-to-gene label permutations
null_score_coefficient_file = 'data/perturbseq-regression/s03-gsea.dir/01-coefficients/ES/ES-coefficients-all_guides.qs'
null_score_nr_chunks = 10
null_score_min_tpm = 1
null_score_nr_permutations = 1000


#######################################################
#######################################################
########## S1. Gene sets
#######################################################
#######################################################
# mfuzz and lineage gene sets are copied in by hand with rsync, one folder per method under data/lineage-scores/s01-genesets.dir
# See data/lineage-scores/s01-genesets.dir/README.md for sources

#############################################
########## 1. MSigDB gene sets
#############################################

@originate('data/lineage-scores/s01-genesets.dir/msigdb/msigdb-gene_sets.tsv')

def getMsigdbGenesets(outfile):

	# Run
	run_r_job('get_msigdb_genesets', None, outfile, additional_params=msigdb_genesets, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Hotspot gene sets
#############################################

@transform('data/hotspot-modules/s03-selected_modules.dir/DE/DE-hotspot_modules.tsv',
		   regex(r'.*/DE-hotspot_modules.tsv'),
		   'data/lineage-scores/s01-genesets.dir/hotspot/hotspot-gene_sets.tsv')

def getHotspotGenesets(infile, outfile):

	# Run
	run_r_job('get_hotspot_genesets', infile, outfile, additional_params=hotspot_modules, W='00:05', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Stage contrasts (versions 4-7)
#############################################
# One joint DESeq2 model over our DE and NE kallisto merges, the four hESC libraries pooled as the baseline: shrunken contrasts, mean TPM per
# timepoint and a per-gene table, shared by every version 4-6 run; rules in get_stage_contrasts

@merge(stage_contrast_input_files,
	   stage_contrast_outfiles[0])

def getStageContrasts(infiles, outfile):

	# Run
	run_r_job('get_stage_contrasts', infiles, outfile, W='01:00', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

# TPM per sample from the same two kallisto merges, for version 8's replicate check; rules in get_stage_sample_tpm

@merge(stage_contrast_input_files[:2],
	   stage_sample_tpm_outfile)

def getStageSampleTpm(infiles, outfile):

	# Run
	run_r_job('get_stage_sample_tpm', infiles, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Stage gene sets, versions 4-8
#############################################
# Six sets (Pluripotency, Mesendoderm, Definitive_endoderm, Early_neuroectoderm, Late_neuroectoderm, Shared_exit) plus matched nulls, from contrast
# rules (v4), mfuzz clusters (v5), TPM ratios (v6) and the hybrid (v7); v8 is v7 with a single Neuroectoderm set (five sets). Each version is run
# at its default and over its parameter grid, one folder per run

def stageGridCombinations(defaults, sweep, mode):
	if mode == 'oat':
		combinations = [dict(defaults)] + [dict(defaults, **{key: value}) for key, values in sweep.items() for value in values]
	else:
		keys = list(sweep.keys())
		combinations = [dict(defaults, **dict(zip(keys, values))) for values in itertools.product(*[[defaults[key]] + sweep[key] for key in keys])]
	for params in combinations:
		name = '_'.join(f'{key}-{value}' for key, value in params.items() if value != defaults[key]) or 'default'
		yield name, params

def stageGenesetJobs():
	for version, grid in stage_grids.items():
		infiles = stage_contrast_outfiles + (stage_membership_files if version == 'v5' else []) + ([stage_sample_tpm_outfile] if version in ['v8', 'v9', 'v10', 'v11', 'v12', 'v13', 'v14', 'v15', 'v16', 'v17', 'v18'] else [])
		for name, params in stageGridCombinations(grid['defaults'], grid['sweep'], grid.get('mode', stage_grid_mode)):
			yield [infiles, f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/{name}/lineage_stage_{version}-gene_sets.tsv', version, [f'{key}={value}' for key, value in params.items()]]

@follows(getStageContrasts, getStageSampleTpm)

@files(stageGenesetJobs)

def getStageGenesetsGrid(infiles, outfile, version, params):

	# Run
	run_r_job(f'get_stage_genesets_{stage_functions.get(version, version)}', infiles, outfile, additional_params=params, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Consensus stage gene sets (versions 9-14, 16)
#############################################
# Genes of the default run also selected in >= stage_consensus_fraction of the consensus variants; rules in get_stage_consensus

def stageConsensusJobs():
	for version in stage_consensus_versions:
		grid = stage_grids[version]
		variants = [name for name, params in stageGridCombinations(grid['defaults'], {key: grid['sweep'][key] for key in stage_consensus_parameters}, 'oat') if name != 'default']
		infiles = [f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/{name}/lineage_stage_{version}-gene_sets.tsv' for name in ['default'] + variants]
		yield [infiles, f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/consensus/lineage_stage_{version}-gene_sets.tsv']

@follows(getStageGenesetsGrid)

@files(stageConsensusJobs)

def getStageConsensus(infiles, outfile):

	# Run
	run_r_job('get_stage_consensus', infiles, outfile, additional_params=[f'min_fraction={stage_consensus_fraction}'], W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 6. Stage gene set grid summaries
#############################################
# Per version: set sizes, Jaccard with the default run and marker genes per run and set; across versions: Jaccard between the three defaults

def stageGridSummaryJobs():
	for version in stage_grids:
		infiles = glob.glob(f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/*/lineage_stage_{version}-gene_sets.tsv')
		yield [infiles, f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/lineage_stage_{version}-grid_summary.tsv', 'default']
	infiles = [f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/default/lineage_stage_{version}-gene_sets.tsv' for version in stage_grids]
	infiles += [f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/consensus/lineage_stage_{version}-gene_sets.tsv' for version in stage_consensus_versions]
	yield [infiles, 'data/lineage-scores/s01-genesets.dir/lineage_stage_cross_version_summary.tsv', 'cross_version']

@follows(getStageGenesetsGrid, 'getStageConsensus')

@files(stageGridSummaryJobs)

def summarizeStageGrid(infiles, outfile, mode):

	# Run
	run_r_job('summarize_stage_grid', infiles, outfile, additional_params=[mode], W='00:10', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 7. Xu NE v18-style Neuroectoderm
#############################################
# External Neuroectoderm set from the Xu et al. NE timecourse (GSE279036, sandbox053 NE_ext merge) in place of our NE, against our DE, at
# 24/48/72h; contrasts in get_stage_contrasts_xu, then the unchanged v18 default rules (default), and the same with de_exclude=on, which also
# drops NE genes induced at any timepoint (12-72h) of our full DE timecourse in the v18 stage contrasts, since the shared 24/48/72h grid misses
# transient DE peaks and cross-lab specificity passes genes the Xu NE induces more strongly than our DE. Only the Neuroectoderm sets are meant
# for use; the v18 sets are not touched

@merge(stage_contrast_input_files[:2] + [xu_ne_expression_file] + stage_contrast_input_files[2:] + [stage_contrast_outfiles[0]],
	   'data/lineage-scores/s01-genesets.dir/stage_contrasts_xu/stage_contrasts-contrasts.tsv.gz')

def getStageContrastsXu(infiles, outfile):

	# Run
	run_r_job('get_stage_contrasts_xu', infiles, outfile, W='01:00', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

def stageGenesetXuJobs():
	infiles = [f'data/lineage-scores/s01-genesets.dir/stage_contrasts_xu/stage_contrasts-{x}.tsv.gz' for x in ['contrasts', 'timepoint_tpm', 'genes', 'sample_tpm']]
	for name, extra in [('default', {}), ('de_exclude-on', {'de_exclude': 'on'})]:
		params = dict(stage_grids['v18']['defaults'], **extra)
		yield [infiles, f'data/lineage-scores/s01-genesets.dir/lineage_stage_v18_xu/{name}/lineage_stage_v18_xu-gene_sets.tsv', [f'{key}={value}' for key, value in params.items()]]

@follows(getStageContrastsXu)

@files(stageGenesetXuJobs)

def getStageGenesetsXu(infiles, outfile, params):

	# Run
	run_r_job('get_stage_genesets_v9', infiles, outfile, additional_params=params, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. GSEA
#######################################################
#######################################################

#############################################
########## 1. Format gene sets
#############################################
# Converts each gene set file to gene_name/gene_set format; each size of a lineage set becomes its own set

# The grid versions of lineage_stage (lineage_stage_v4 onwards) are skipped here, since their directories also hold grid summaries;
# formatStageGenesets formats the ones in stage_gsea_versions

@follows(getMsigdbGenesets, getHotspotGenesets)
@transform('data/lineage-scores/s01-genesets.dir/*/*.tsv',
		   regex(r'.*/s01-genesets.dir/((?!lineage_stage_v\d)[^/]*)/(.*).tsv'),
		   r'data/lineage-scores/s02-gsea.dir/01-gene_sets/\1/\2.tsv')

def formatGenesets(infile, outfile):

	# Run
	run_r_job('format_genesets', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

# The default (and, for versions in stage_consensus_versions, consensus) gene and null sets of each version in stage_gsea_versions,
# each as its own method (e.g. lineage_stage_v18_default)

@follows(getStageConsensus)
@transform([f'data/lineage-scores/s01-genesets.dir/lineage_stage_{version}/{variant}/lineage_stage_{version}-{kind}.tsv'
			for version in stage_gsea_versions for variant in ['default', 'consensus'] for kind in ['gene_sets', 'null_sets']
			if variant == 'default' or version in stage_consensus_versions],
		   regex(r'.*/s01-genesets.dir/(lineage_stage_v[0-9]+)/(default|consensus)/lineage_stage_v[0-9]+-(.*).tsv'),
		   r'data/lineage-scores/s02-gsea.dir/01-gene_sets/\1_\2/\1_\2-\3.tsv')

def formatStageGenesets(infile, outfile):

	# Run
	run_r_job('format_genesets', infile, outfile, W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

# The Xu v18-style runs: their Neuroectoderm set and that set's nulls only, as methods lineage_stage_v18_xu_default and lineage_stage_v18_xu_de_exclude-on

@follows(getStageGenesetsXu)
@transform([f'data/lineage-scores/s01-genesets.dir/lineage_stage_v18_xu/{name}/lineage_stage_v18_xu-{kind}.tsv' for name in ['default', 'de_exclude-on'] for kind in ['gene_sets', 'null_sets']],
		   regex(r'.*/s01-genesets.dir/lineage_stage_v18_xu/(.*)/lineage_stage_v18_xu-(.*).tsv'),
		   r'data/lineage-scores/s02-gsea.dir/01-gene_sets/lineage_stage_v18_xu_\1/lineage_stage_v18_xu_\1-\2.tsv')

def formatStageGenesetsXu(infile, outfile):

	# Run
	run_r_job('format_genesets', infile, outfile, additional_params=['^(Null_)?Neuroectoderm'], W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Run GSEA
#############################################

def gseaJobs():
	for coefficient_file in signature_files:
		cell_type = os.path.basename(coefficient_file).split('-')[0]
		guide_universe = os.path.basename(coefficient_file).split('-')[-1].replace('.qs', '')
		for geneset_file in glob.glob('data/lineage-scores/s02-gsea.dir/01-gene_sets/*/*.tsv'):
			method = os.path.basename(os.path.dirname(geneset_file))
			# lineage_C sets mostly fall below minSize among the genes in the ES coefficients
			if method == 'lineage_C':
				continue
			# Matched null sets are scored with GSEA on ARCHS4 and the SOX4/SOX11 knockouts only; perturb-seq guides use rank-biserial
			if 'null_sets' in geneset_file and cell_type == 'ES':
				continue
			geneset_type = os.path.basename(geneset_file).replace('.tsv', '')
			outfile = f'data/lineage-scores/s02-gsea.dir/02-results/{method}/{cell_type}-gsea-{geneset_type}-{guide_universe}.tsv'
			yield [(coefficient_file, geneset_file), outfile]

@follows(formatGenesets, formatStageGenesets, formatStageGenesetsXu, 'getArchs4Signatures', 'getSoxKoSignatures')
@files(gseaJobs)

def runGSEA(infiles, outfile):

	# Resources
	W, GB = ('150:00', 150) if 'all_guides' in outfile else ('06:00', 150) if 'active_guides' in outfile else ('06:00', 30)

	# Run
	run_r_job('run_gsea', infiles, outfile, W=W, GB=GB, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S3. Gene set scores
#######################################################
#######################################################

#############################################
########## 1. ARCHS4 signatures
#############################################
# Genes x comparisons matrix of DESeq2 shrunken log2 fold changes, scored below alongside the perturb-seq coefficients

@merge([archs4_comparison_file] + archs4_deseq_files,
	   'data/lineage-scores/s03-geneset_scores.dir/signatures/ARCHS4-signatures-primed_lof.qs')

def getArchs4Signatures(infiles, outfile):

	# Run
	run_r_job('get_archs4_signatures', infiles, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. SOX4/SOX11 knockout signatures
#############################################
# Genes x contrasts matrix of DESeq2 shrunken log2 fold changes per stage (dKO, SOX4 KO and SOX11 KO vs control), scored with GSEA only

def soxKoSignatureJobs():
	for stage, infiles in sox_ko_deseq_files.items():
		yield [infiles, f'data/lineage-scores/s03-geneset_scores.dir/signatures/SOX4_SOX11-signatures-ko_{stage}.qs']

@files(soxKoSignatureJobs)

def getSoxKoSignatures(infiles, outfile):

	# Run
	run_r_job('get_sox_ko_signatures', infiles, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Rank-biserial correlation
#############################################

def rankBiserialJobs():
	for coefficient_file in signature_files:
		cell_type = os.path.basename(coefficient_file).split('-')[0]
		guide_universe = os.path.basename(coefficient_file).split('-')[-1].replace('.qs', '')
		# The SOX4/SOX11 knockouts are three signatures per stage, too few to summarize; GSEA only
		if cell_type == 'SOX4_SOX11':
			continue
		for geneset_file in glob.glob('data/lineage-scores/s02-gsea.dir/01-gene_sets/*/*.tsv'):
			method = os.path.basename(os.path.dirname(geneset_file))
			# lineage_C sets mostly fall below minSize among the genes in the ES coefficients
			if method == 'lineage_C':
				continue
			geneset_type = os.path.basename(geneset_file).replace('.tsv', '')
			outfile = f'data/lineage-scores/s03-geneset_scores.dir/{method}/{cell_type}-rank_biserial-{geneset_type}-{guide_universe}.tsv'
			yield [(coefficient_file, geneset_file), outfile]

@follows(formatGenesets, formatStageGenesets, 'getArchs4Signatures')
@files(rankBiserialJobs)

def runRankBiserial(infiles, outfile):

	# Resources
	W, GB = ('00:30', 10) if 'active_guides' in outfile else ('02:00', 50)

	# Run
	run_r_job('run_rank_biserial', infiles, outfile, W=W, GB=GB, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S4. Plots
#######################################################
#######################################################

#############################################
########## 1. Forest plots
#############################################
# One figure per gene set method, with perturb-seq active guides, all guides and ARCHS4 side by side, and the reference methods as rows in every figure

def forestJobs():
	reference_files = [x for x in glob.glob('data/lineage-scores/s03-geneset_scores.dir/*/*.tsv') if x.split('/')[-2] in reference_methods]
	for method_dir in glob.glob('data/lineage-scores/s02-gsea.dir/01-gene_sets/*'):
		method = os.path.basename(method_dir)
		method_files = glob.glob(f'data/lineage-scores/s03-geneset_scores.dir/{method}/*.tsv')
		if method in reference_methods or not method_files:
			continue
		infiles = method_files + reference_files
		outfile = f'data/lineage-scores/s04-plots.dir/forest_plots/{method}-forest_plot.pdf'
		yield [infiles, outfile]

@follows(runRankBiserial)
@files(forestJobs)

def plotForest(infiles, outfile):

	# Run
	run_r_job('plot_forest', infiles, outfile, additional_params=reference_methods, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. GSEA signed padj plots
#############################################
# One figure per gene set method: per-guide GSEA signed -log10 padj (sign of NES), active and all guides side by side, and the reference methods as rows in every figure

def gseaPlotJobs():
	reference_files = [x for x in glob.glob('data/lineage-scores/s02-gsea.dir/02-results/*/*.tsv') if x.split('/')[-2] in reference_methods]
	for method_dir in glob.glob('data/lineage-scores/s02-gsea.dir/01-gene_sets/*'):
		method = os.path.basename(method_dir)
		# Matched null sets are left out: hundreds of sets, one row each
		method_files = [x for x in glob.glob(f'data/lineage-scores/s02-gsea.dir/02-results/{method}/*.tsv') if '-null_sets-' not in x]
		if method in reference_methods or not method_files:
			continue
		infiles = method_files + reference_files
		outfile = f'data/lineage-scores/s04-plots.dir/gsea_signed_padj/{method}-gsea_signed_padj.pdf'
		yield [infiles, outfile]

@follows(runGSEA)
@files(gseaPlotJobs)

def plotGseaSignedPadj(infiles, outfile):

	# Run
	run_r_job('plot_gsea_signed_padj', infiles, outfile, additional_params=reference_methods, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S6. Mesendoderm network
#######################################################
#######################################################

#############################################
########## 1. Network genes
#############################################
# Genes whose loss upregulates the Mesendoderm-N50 or Definitive_endoderm-N50 sets, in perturb-seq or ARCHS4, plus network_manual_genes;
# one row per gene with its provenance. Selection rules and thresholds are documented at the top of get_network_genes

@merge(network_gene_files,
	   'data/lineage-scores/s06-mesendoderm_network.dir/01-genes/mesendoderm_network-genes.tsv')

def getNetworkGenes(infiles, outfile):

	# Run
	run_r_job('get_network_genes', infiles, outfile, additional_params=network_manual_genes, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 2. Edge downloads
#############################################
# One file per URL in edge_downloads; run locally, since compute nodes may not have internet access
# Written to a .part file first, so an interrupted download never leaves a complete-looking outfile

@originate(list(edge_download_urls.keys()))

def downloadEdgeFiles(outfile):

	# Command
	cmd_str = f'wget -q --tries=3 -O {outfile}.part "{edge_download_urls[outfile]}" && mv {outfile}.part {outfile}'

	# Run
	run_job(cmd_str, outfile, W='00:30', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 3. Unified edges
#############################################
# Each source becomes one undirected edge table over the whole human proteome, in current HGNC symbols, with columns
# gene_a, gene_b, score (0-1), n_evidence, source, evidence_type; no score threshold here, so later steps can choose one.
# Source-specific parsing, filters and score definitions are documented above each format_* function

# STRING variants: 'string' uses STRING's combined physical score (experimental, database and textmining channels);
# 'string_expdb' recombines the experimental and database channels only, so no edge rests on text mining alone
string_edge_variants = {
	'string': ['experimental', 'database', 'textmining'],
	'string_expdb': ['experimental', 'database'],
}

def stringEdgeJobs():
	infiles = [f'{edge_download_dir}/string/9606.protein.physical.links.detailed.v12.0.txt.gz', f'{edge_download_dir}/string/9606.protein.info.v12.0.txt.gz', hgnc_file]
	for variant, channels in string_edge_variants.items():
		yield [infiles, f'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/02-unified/{variant}-edges.tsv.gz', variant, channels]

@follows(downloadEdgeFiles)
@files(stringEdgeJobs)

def formatStringEdges(infiles, outfile, variant, channels):

	# Run
	run_r_job('format_string_edges', infiles, outfile, additional_params=[variant] + channels, W='00:30', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False)

@follows(downloadEdgeFiles)
@merge([f'{edge_download_dir}/bioplex/BioPlex_293T_Network_10K_Dec_2019.tsv', f'{edge_download_dir}/bioplex/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv', hgnc_file],
	   'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/02-unified/bioplex-edges.tsv.gz')

def formatBioplexEdges(infiles, outfile):

	# Run
	run_r_job('format_bioplex_edges', infiles, outfile, W='00:30', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False)

@follows(downloadEdgeFiles)
@merge([f'{edge_download_dir}/biogrid/BIOGRID-ORGANISM-LATEST.tab3.zip', hgnc_file],
	   'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/02-unified/biogrid-edges.tsv.gz')

def formatBiogridEdges(infiles, outfile):

	# Run
	run_r_job('format_biogrid_edges', infiles, outfile, W='00:30', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Network plots
#############################################
# One network diagram per edge source x score threshold x layout, over the network genes; edges kept if score >= threshold
# Each job writes a PDF, a PNG and a Cytoscape XGMML file (same layout, node colours and edge widths, plus gene table columns as node attributes)
# Thresholds are on the unified 0-1 score: STRING (both variants) medium/high/highest confidence; BioPlex pInt; BioGRID 1/2/3 publications (score = publications / 5)
network_score_thresholds = {
	'string': [0.4, 0.5, 0.7, 0.9],
	'string_expdb': [0.15, 0.3, 0.4, 0.5, 0.6, 0.7, 0.9],
	'bioplex': [0.75, 0.9, 0.99],
	'biogrid': [0.2, 0.4, 0.6],
}

# sna layouts, as named by ggnetwork
network_layouts = ['fruchtermanreingold', 'kamadakawai', 'circle']

def networkPlotJobs():
	genes_file = 'data/lineage-scores/s06-mesendoderm_network.dir/01-genes/mesendoderm_network-genes.tsv'
	for source, thresholds in network_score_thresholds.items():
		edges_file = f'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/02-unified/{source}-edges.tsv.gz'
		for threshold in thresholds:
			for layout in network_layouts:
				outfile = f'data/lineage-scores/s06-mesendoderm_network.dir/03-plots/{source}/{source}-score_ge_{threshold}-{layout}.pdf'
				yield [[genes_file, edges_file], outfile, threshold, layout]

@follows(getNetworkGenes, formatStringEdges, formatBioplexEdges, formatBiogridEdges)
@files(networkPlotJobs)

def plotNetwork(infiles, outfile, threshold, layout):

	# Run
	run_r_job('plot_network', infiles, outfile, additional_params=[threshold, layout], W='00:15', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Mesendoderm network figure
#############################################
# Network genes grouped into hand-curated categories (boxes around a central 'Mesendoderm genes' node), each gene with a repression
# edge to the centre and the interaction edges of one source above one threshold drawn between genes
# Categories are in rawdata/network/mesendoderm_network-gene_categories.tsv (gene, category, reason); edit that file to regroup genes
mesendoderm_figure_edges = ('string_expdb', 0.5)

# Repression edges to the centre: 'gene' (one per gene) or 'category' (one per category box)
mesendoderm_figure_repression = 'category'

@follows(getNetworkGenes, formatStringEdges)
@merge(['data/lineage-scores/s06-mesendoderm_network.dir/01-genes/mesendoderm_network-genes.tsv',
		f'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/02-unified/{mesendoderm_figure_edges[0]}-edges.tsv.gz',
		'data/lineage-scores/rawdata/network/mesendoderm_network-gene_categories.tsv'],
	   f'data/lineage-scores/s06-mesendoderm_network.dir/04-figure/mesendoderm_network-{mesendoderm_figure_edges[0]}-score_ge_{mesendoderm_figure_edges[1]}.pdf')

def plotMesendodermNetwork(infiles, outfile):

	# Run
	run_r_job('plot_mesendoderm_network', infiles, outfile, additional_params=[mesendoderm_figure_edges[1], mesendoderm_figure_repression], W='00:15', GB=8, n=1, run_locally=True, print_outfile=False, print_cmd=False)


#######################################################
#######################################################
########## S7. Null-normalized gene scores
#######################################################
#######################################################
# Per-guide GSEA enrichment scores of DE-4.1 and Mesendoderm-N85 on the ES all-guides coefficients, as z-scores against matched null sets,
# summarized per gene as the second-best guide and tested against guide-to-gene label permutations

#############################################
########## 1. Gene sets with matched nulls
#############################################
# DE-4.1 with 100 same-size null sets from the genes in the coefficients, matched on hESC TPM; Mesendoderm-N85 with its lineage_stage_v18 nulls

@follows(formatGenesets)
@merge(['data/lineage-scores/s02-gsea.dir/01-gene_sets/hotspot/hotspot-gene_sets.tsv', null_score_coefficient_file, stage_contrast_input_files[0]],
	   'data/lineage-scores/s07-null_scores.dir/01-gene_sets/DE_4.1-gene_sets.tsv')

def getHotspotNullGenesets(infiles, outfile):

	# Run
	run_r_job('get_hotspot_null_genesets', infiles, outfile, additional_params=['DE-4.1'], W='00:30', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

@follows(formatStageGenesets)
@merge(['data/lineage-scores/s02-gsea.dir/01-gene_sets/lineage_stage_v18_default/lineage_stage_v18_default-gene_sets.tsv',
		'data/lineage-scores/s02-gsea.dir/01-gene_sets/lineage_stage_v18_default/lineage_stage_v18_default-null_sets.tsv'],
	   'data/lineage-scores/s07-null_scores.dir/01-gene_sets/Mesendoderm_N85-gene_sets.tsv')

def getStageNullGenesets(infiles, outfile):

	# Run
	run_r_job('get_stage_null_genesets', infiles, outfile, additional_params=['Mesendoderm-N85'], W='00:05', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Per-guide enrichment scores
#############################################
# Raw GSEA enrichment score of the real and null sets for every guide, in chunks of guides

def guideEsJobs():
	for geneset_file in ['data/lineage-scores/s07-null_scores.dir/01-gene_sets/DE_4.1-gene_sets.tsv', 'data/lineage-scores/s07-null_scores.dir/01-gene_sets/Mesendoderm_N85-gene_sets.tsv']:
		set_label = os.path.basename(geneset_file).replace('-gene_sets.tsv', '')
		for chunk in range(1, null_score_nr_chunks + 1):
			yield [(null_score_coefficient_file, geneset_file), f'data/lineage-scores/s07-null_scores.dir/02-guide_es/{set_label}/{set_label}-guide_es-chunk{chunk:02d}.tsv', chunk]

@follows(getHotspotNullGenesets, getStageNullGenesets)
@files(guideEsJobs)

def runGuideEs(infiles, outfile, chunk):

	# Run
	run_r_job('run_guide_es', infiles, outfile, additional_params=[chunk, null_score_nr_chunks], W='02:00', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Guide scores
#############################################
# z-score of each guide's real-set enrichment score against its null-set enrichment scores

@collate(runGuideEs,
		 regex(r'(.*)/02-guide_es/(.*)/.*-chunk\d+.tsv'),
		 r'\1/03-guide_scores/\2-guide_scores.tsv')

def getGuideScores(infiles, outfile):

	# Run
	run_r_job('get_guide_scores', infiles, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Gene scores
#############################################
# Second-best guide z per gene, for target genes at >= null_score_min_tpm in both ESC samples, with an empirical p from guide-to-gene label
# permutations that keep each gene's number of guides

@transform(getGuideScores,
		   regex(r'(.*)/03-guide_scores/(.*)-guide_scores.tsv'),
		   add_inputs(stage_contrast_input_files[0]),
		   r'\1/04-gene_scores/\2-gene_scores.tsv')

def getGeneScores(infiles, outfile):

	# Run
	run_r_job('get_gene_scores', infiles, outfile, additional_params=[null_score_min_tpm, null_score_nr_permutations], W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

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