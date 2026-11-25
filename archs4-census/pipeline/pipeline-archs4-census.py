#################################################################
#################################################################
############### ARCHS4 census ################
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
import gzip
import pandas as pd
import numpy as np
# from rpy2.robjects import r, pandas2ri
# pandas2ri.activate()

##### 2. LSF #####
# 2.1 Import
sys.path.append('/home/torred1/pipelines/support')
import job_scheduler as lsf

# 2.2 Default parameters
r_source = 'pipeline/scripts/archs4-census.R'
py_source = 'pipeline/scripts/Archs4Census.py'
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
import Archs4Census as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
# ARCHS4 human expression H5 (v2.7, 67,186 genes x 1,098,771 samples). All access
# to this file is Python: the expression matrix is chunked as (2000 genes, 1
# sample), so a fancy-indexed read across scattered sample columns forces HDF5 to
# decompress a chunk per sample and blows up memory, and the looped single-column
# workaround lives on the Python side only. R stages consume TSVs, never the H5.
archs4_h5_file = 'data/archs4-census/s01-archs.dir/01-h5/human_gene_v2.latest.h5'

# The review of every series and the comparisons picked from it: one JSON per series key under
# pipeline/GEO/review (see the README there), the source of truth, edited in place. A job
# takes its own series' file as an input, so a change to one series touches only its jobs.
series_review_dir = P.series_review_dir
review_cache = {}

def approvedSeries():

	# Yield (series key, review file, review doc) of every approved series, re-reading a
	# file only when it has changed
	for filename in sorted(os.listdir(series_review_dir)):
		review_file = f'{series_review_dir}/{filename}'
		if not P.isSeriesReviewFile(review_file):
			continue
		mtime = os.path.getmtime(review_file)
		if review_cache.get(review_file, (None, None))[0] != mtime:
			review_cache[review_file] = (mtime, P.readSeriesReview(review_file))
		doc = review_cache[review_file][1]
		if doc['status'] == 'approved':
			yield P.seriesReviewKey(review_file), review_file, doc

approved_review_files = [review_file for series_key, review_file, doc in approvedSeries()]

# Samples admitted by hand that the pluripotent filter would veto: undifferentiated
# arms whose day code is treatment time or a clone name, not a differentiation day
# (see applyPluripotentFilter in Archs4Census.py)
manual_sample_inclusion_file = 'pipeline/GEO/archs4-manual_sample_inclusions.tsv'

# Samples forced into FASTQ reprocessing although classifySeriesReprocessing would not flag them,
# e.g. an ARCHS4 sample with corrupted counts (see classifySeriesReprocessing in Archs4Census.py)
manual_reprocess_file = 'pipeline/GEO/archs4-manual_reprocess.tsv'

# Gene tables from tf-database, used to resolve colloquial gene aliases in GEO free text
# (see buildSynonymLookup in Archs4Census.py)
synonym_file   = 'data/tf-database/s01-gene_tables.dir/gene_synonym_table.tsv'
gene_name_file = 'data/tf-database/s01-gene_tables.dir/ESC_DE-gene_table.tsv'

# kallisto 0.46.1, its Ensembl 107 index and reference FASTAs, and fasterq-dump, matched
# to the build ARCHS4 itself used (validated in sandbox049-archs4_sample_rescue). Reused
# in place rather than duplicating the 3.4GB index.
xalign_data_dir = '/data1/huangfud/torred1/sandbox/sandbox049-archs4_sample_rescue/xalign_data'
xalign_files = [
	f'{xalign_data_dir}/kallisto/kallisto',
	f'{xalign_data_dir}/index/107/kallisto_homo_sapiens.idx',
	f'{xalign_data_dir}/homo_sapiens.107.fastq.gz',
	f'{xalign_data_dir}/homo_sapiens.107.nc.fastq.gz',
	f'{xalign_data_dir}/fasterq/fasterq-dump-ubuntu',
]

# GSEA gene-set collections from the perturbseq-regression pipeline: GO Biological
# Process, WikiPathways and KEGG (Enrichr-style), the DE-hotspot modules, and the ESC/DE
# (k=6) and neuroectoderm (k=7) mfuzz clusterings. Passed as inputs to runGsea,
# runGseaRankBiserial and the bridge plots; the R functions pick each one out by name
# (GSEA_GENESET_PATTERNS in archs4-census.R).
geneset_dir = 'data/perturbseq-regression/s03-gsea.dir/02-gene_sets'
gsea_geneset_files = [
	f'{geneset_dir}/gmt/GO_Biological_Process_2026.tsv',
	f'{geneset_dir}/gmt/WikiPathways_2024_Human.tsv',
	f'{geneset_dir}/gmt/KEGG_2026.tsv',
	f'{geneset_dir}/hotspot_perturbseq/DE-hotspot_modules_20260624.tsv',
	f'{geneset_dir}/mfuzz/ESC_DE-gene_clustering_data_var0.3_k6_top300_unfiltered.tsv',
	f'{geneset_dir}/mfuzz/NE_differentiation-gene_clustering_data_var0.3_k7_top300_unfiltered.tsv',
]

# Lineage gene sets built from the DE/NE differentiation timecourses (sandbox053
# de-vs-ne-timecourse): version A (our DE vs our NE), ext (NE_mature, from the Xu NE
# timecourse), version B (our DE vs Xu NE) and version C (derepression sets for primed
# hPSCs, with matched null sets), plus the lineage-scores lineage_stage_v18 default sets
# (primary sets only; its matched null sets are left out). Passed as inputs, so a change to
# any of them reruns runLineageGsea.
lineage_geneset_dir = '/data1/huangfud/torred1/sandbox/sandbox053-de_vs_ne_timecourse/de-vs-ne-timecourse/data/de-vs-ne-timecourse'
lineage_geneset_files = [
	f'{lineage_geneset_dir}/lineage_genesets_20260928/gene_sets_long.tsv',
	f'{lineage_geneset_dir}/lineage_genesets_ext_20260929/gene_sets_ext_long.tsv',
	f'{lineage_geneset_dir}/lineage_genesets_xu_20260929/gene_sets_long_xu.tsv',
	f'{lineage_geneset_dir}/lineage_genesets_c_20260929/gene_sets_c_long.tsv',
	'data/lineage-scores/s01-genesets.dir/lineage_stage_v18/default/lineage_stage_v18-gene_sets.tsv',
	'data/archs4-census/s04-gsea.dir/03-naive_primed_genesets/naive_primed_4cl-gene_sets.tsv',
]

# In-house bulk RNA-seq of KLF17+ naive hPSCs in 4CL vs primed hPSCs in E8 (naive-esc pipeline,
# reverse-stranded DESeq2, 4CL vs E8), from which buildNaivePrimedGenesets takes the naive and
# primed gene sets scored in runLineageGsea. The primed loss-of-function comparison list and its
# DESeq2 tables are passed too, to keep only genes ranked in most comparisons, and the
# lineage_stage_v18 sets, whose genes are left out so naive/primed and lineage scores do not overlap
naive_primed_deseq_file = '/home/torred1/pipelines/naive-esc/data/s02-expression.dir/reverse/naive_esc-reverse-deseq.tsv'
primed_lof_comparison_file = 'data/archs4-census/s07-comparison_lists.dir/archs4-primed_lof_comparisons.tsv'


#######################################################
#######################################################
########## S1. ARCHS4 data
#######################################################
#######################################################

#############################################
########## 1. Sample metadata
#############################################

@transform(archs4_h5_file,
		   regex(r'(.*)/01-h5/human_gene_v2.latest.h5'),
		   r'\1/02-metadata/archs4-sample_metadata.tsv.gz')

def extractSampleMetadata(infile, outfile):

	# Run
	run_py_job('extractSampleMetadata', infile, outfile, conda_env='env', W='00:20', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Gene annotations
#############################################

@transform(archs4_h5_file,
		   regex(r'(.*)/01-h5/human_gene_v2.latest.h5'),
		   r'\1/02-metadata/archs4-gene_annotations.tsv')

def extractGeneAnnotations(infile, outfile):

	# Run
	run_py_job('extractGeneAnnotations', infile, outfile, conda_env='env', W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2b. Canonical gene map
#############################################
# Alternate-haplotype and patch copies of a locus (e.g. the six alt-MHC POU5F1
# genes) split its reads in the kallisto quantification, so the series count
# matrices sum them back onto the primary gene_id (see buildCanonicalGeneMap in
# Archs4Census.py). Fed to extractSeriesCounts and mergeReprocessedSeriesCounts
# only -- not reprocessSampleFastq, whose per-sample files stay on the full
# ARCHS4 gene axis and are collapsed at the series merge instead.

@transform(extractGeneAnnotations,
		   regex(r'(.*)/archs4-gene_annotations.tsv'),
		   add_inputs(*xalign_files[2:4]),
		   r'\1/archs4-canonical_gene_map.tsv')

def buildCanonicalGeneMap(infiles, outfile):

	# Run
	run_py_job('buildCanonicalGeneMap', infiles, outfile, conda_env='env', W='00:10', GB=4, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Pluripotent samples
#############################################
# Subdivides straight into one sample TSV per GEO series, rather than one
# combined file -- the classification stage this used to feed is being rebuilt,
# so there is no downstream split step to do this fan-out later. job_scheduler's
# skip-if-exists check runs against the manifest sentinel below, since a glob
# with a literal '*' never matches an existing path and would resubmit forever.

@subdivide(extractSampleMetadata,
		   regex(r'(.*)/s01-archs.dir/02-metadata/archs4-sample_metadata.tsv.gz'),
		   add_inputs(manual_sample_inclusion_file),
		   r'\1/s01-archs.dir/03-metadata_pluripotent/archs4-*-pluripotent_samples.tsv')

def filterPluripotentSamples(infiles, outfiles):

	# Run
	manifest_file = 'data/archs4-census/s01-archs.dir/03-metadata_pluripotent/archs4-series_manifest.tsv'
	run_py_job('filterPluripotentSamples', infiles, manifest_file, conda_env='env', W='00:20', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Missing samples
#############################################
# Per series: checks GEO directly for any GSM confirmed as a member but absent
# from ARCHS4 anywhere at all (not just absent from this series_id), and adds
# it back if it passes the same pluripotent filter every ARCHS4 sample already
# had to pass, manual inclusions included. See addMissingGeoSamples for the full design.

@transform(filterPluripotentSamples,
		   regex(r'(.*)/03-metadata_pluripotent/archs4-(.*)-pluripotent_samples.tsv'),
		   add_inputs(extractSampleMetadata, manual_sample_inclusion_file),
		   r'\1/04-metadata_pluripotent_geo/archs4-\2-geo_samples.tsv')

def addMissingGeoSamples(infiles, outfile):

	# Run
	run_py_job('addMissingGeoSamples', infiles, outfile, conda_env='env', W='00:15', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Perturbation classification
#############################################
# Per series: classify each sample as a perturbation or control, then keep the
# series only if it has >= min_series_samples samples and >= 1 identifiable
# perturbation. A dropped series still gets its declared (empty) output file,
# with the reason in a sidecar -skip_reason.txt. See classifyPerturbationSamples
# for the full design.

@transform(addMissingGeoSamples,
		   regex(r'(.*)/04-metadata_pluripotent_geo/archs4-(.*)-geo_samples.tsv'),
		   add_inputs(extractGeneAnnotations, synonym_file, gene_name_file),
		   r'\1/05-metadata_pluripotent_annotated/archs4-\2-annotated.tsv')

def classifyPerturbationSamples(infiles, outfile):

	# Run
	run_py_job('classifyPerturbationSamples', infiles, outfile, conda_env='env', W='00:10', GB=4, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 6. Reprocessing classification
#############################################
# Per series: flags the whole series for FASTQ-based reprocessing (rather than
# H5-based counts extraction) if any one of its samples is absent from ARCHS4 or
# has a low reported mapping rate -- one bad sample is treated as reason to
# distrust the series as a whole, not just that sample. Runs for every series
# regardless of review status, and is fully decoupled from the review files. Reads the
# 04 filtered metadata rather than the 05 classifier output, which is empty for a series the
# classifier skipped, so any such series can still be promoted by editing its review file.
# See classifySeriesReprocessing for the full design.

@transform(addMissingGeoSamples,
		   regex(r'(.*)/04-metadata_pluripotent_geo/archs4-(.*)-geo_samples.tsv'),
		   add_inputs(manual_reprocess_file),
		   r'\1/06-reprocessing_classification/archs4-\2-classification.json')

def classifySeriesReprocessing(infiles, outfile):

	# Run
	run_py_job('classifySeriesReprocessing', infiles, outfile, conda_env='env', W='00:05', GB=4, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. Counts extraction
#######################################################
#######################################################

#############################################
########## 1. Series counts
#############################################
# One job per series, generated from the review rather than a manifest: only
# approved series get a job, and each series' own GSM set is review['groups']
# -- the same source a later DESeq2 stage will treat as authoritative. Whether
# a series is clean enough for the H5 comes from classifySeriesReprocessing's
# own output rather than the review JSON -- that JSON is a snapshot the review
# artifact writes and does not carry this flag, so a series still missing its
# classification file (or flagged needs_reprocessing) gets no job here; once
# reprocessSeriesFromFastq exists, a flagged series is meant to pick up a job
# on that arm instead. Re-read on every invocation, so a series moving from
# flagged to clean picks up a job on the next run with nothing else changing.

def countsJobs():
	for series_key, review_file, doc in approvedSeries():
		classified_file = f'data/archs4-census/s01-archs.dir/04-metadata_pluripotent_geo/archs4-{series_key}-geo_samples.tsv'
		if not os.path.exists(classified_file):
			continue
		classification_file = f'data/archs4-census/s01-archs.dir/06-reprocessing_classification/archs4-{series_key}-classification.json'
		if not os.path.exists(classification_file):
			continue
		with open(classification_file) as openfile:
			classification = json.load(openfile)
		if classification['needs_reprocessing']:
			continue
		outfile = f'data/archs4-census/s02-counts.dir/01-direct/{series_key}/archs4-{series_key}-counts.tsv.gz'
		yield [classified_file, 'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv', 'data/archs4-census/s01-archs.dir/02-metadata/archs4-canonical_gene_map.tsv', archs4_h5_file, review_file], outfile, series_key

@follows(classifySeriesReprocessing, buildCanonicalGeneMap)
@files(countsJobs)

def extractSeriesCounts(infiles, outfile, series_key):

	# Run
	run_py_job('extractSeriesCounts', infiles, outfile, additional_params=series_key, conda_env='env', W='00:10', GB=4, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. GSM to SRR resolution
#############################################
# One job per flagged series, first step of the FASTQ reprocessing arm: only
# series approved AND flagged needs_reprocessing get a job. The GSM-level
# scoping (usedGsms -- comparison-referenced GSMs only, a strict subset of
# review['groups']) lives inside resolveSeriesSraAccessions itself, not here,
# so no SRA lookups are spent on a GSM no comparison actually selects. A GSM
# that cannot be resolved does not fail the job; it is recorded unresolved
# instead, so one stubborn GSM cannot block reprocessing the rest of an
# already-flagged series. See resolveSeriesSraAccessions for the full design.

def srrResolutionJobs():
	for series_key, review_file, doc in approvedSeries():
		classification_file = f'data/archs4-census/s01-archs.dir/06-reprocessing_classification/archs4-{series_key}-classification.json'
		if not os.path.exists(classification_file):
			continue
		with open(classification_file) as openfile:
			classification = json.load(openfile)
		if not classification['needs_reprocessing']:
			continue
		outfile = f'data/archs4-census/s02-counts.dir/02-reprocessed/{series_key}/archs4-{series_key}-gsm_to_srr.json'
		yield [review_file, classification_file], outfile, series_key

@follows(classifySeriesReprocessing)
@files(srrResolutionJobs)

def resolveSeriesSraAccessions(infiles, outfile, series_key):

	# Run
	run_py_job('resolveSeriesSraAccessions', infiles, outfile, additional_params=series_key, conda_env='env', W='00:05', GB=2, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. FASTQ quantification
#############################################
# One job per resolved sample (not per series): every GSM in a flagged
# series' own gsm_to_srr.json gets its own SLURM job downloading, quantifying,
# and cleaning up after itself independently -- kallisto quantification is
# embarrassingly parallel per sample, so job granularity follows the sample
# rather than the series, even though series-level eligibility is what
# classifySeriesReprocessing decided. A GSM resolveSeriesSraAccessions could
# not resolve gets no job; nothing to download for it yet. Runs in
# archs4rescue_env, the only env with kallisto/xalign/archs4py installed --
# see the KALLISTO_THREADS comment in Archs4Census.py for why kallisto is
# called directly rather than through that package's own wrapper.

def fastqReprocessJobs():
	for series_key, review_file, doc in approvedSeries():
		resolution_file = f'data/archs4-census/s02-counts.dir/02-reprocessed/{series_key}/archs4-{series_key}-gsm_to_srr.json'
		if not os.path.exists(resolution_file):
			continue
		with open(resolution_file) as openfile:
			resolution = json.load(openfile)
		for sample in resolution['samples']:
			gsm = sample['geo_accession']
			outfile = f'data/archs4-census/s02-counts.dir/02-reprocessed/{series_key}/samples/{gsm}/archs4-{gsm}-counts.tsv.gz'
			yield [resolution_file, 'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv'] + xalign_files, outfile, gsm

@follows(resolveSeriesSraAccessions)
@files(fastqReprocessJobs)

def reprocessSampleFastq(infiles, outfile, gsm):

	# Run. wait=True blocks each ruffus task on its own SLURM job, so pairing
	# this with -j N at the command line caps real concurrent SLURM jobs at N
	# -- otherwise every job lands on the queue at once regardless of -j, since
	# each call would return as soon as sbatch submits it.
	run_py_job('reprocessSampleFastq', infiles, outfile, additional_params=gsm, conda_env='archs4rescue_env', W='02:00', GB=16, n=8, run_locally=False, print_outfile=False, print_cmd=False, wait=True)

#############################################
########## 4. FASTQ arm series merge
#############################################
# One job per flagged series, combining every sample reprocessSampleFastq
# produced for it into a single gene x sample matrix in the same schema
# extractSeriesCounts produces on the H5 side -- gated on every GSM in
# usedGsms(doc) (comparison-referenced GSMs only) already having its own
# per-sample file, so this never fires on a series still waiting on one more
# sample (e.g. one that hit its
# SLURM time limit and needs a rerun). See mergeReprocessedSeriesCounts for
# the full design.

def mergeReprocessedJobs():
	for series_key, review_file, doc in approvedSeries():
		classification_file = f'data/archs4-census/s01-archs.dir/06-reprocessing_classification/archs4-{series_key}-classification.json'
		if not os.path.exists(classification_file):
			continue
		with open(classification_file) as openfile:
			classification = json.load(openfile)
		if not classification['needs_reprocessing']:
			continue
		gsms = P.usedGsms(doc)
		sample_files = [f'data/archs4-census/s02-counts.dir/02-reprocessed/{series_key}/samples/{gsm}/archs4-{gsm}-counts.tsv.gz' for gsm in gsms]
		if not all(os.path.exists(x) for x in sample_files):
			continue
		# Tentative: where the collapsed series-level file lands is still
		# being decided, this just places it alongside the gsm_to_srr.json
		outfile = f'data/archs4-census/s02-counts.dir/02-reprocessed/{series_key}/archs4-{series_key}-counts.tsv.gz'
		yield [review_file, 'data/archs4-census/s01-archs.dir/02-metadata/archs4-canonical_gene_map.tsv'] + sample_files, outfile, series_key

@follows(reprocessSampleFastq, buildCanonicalGeneMap)
@files(mergeReprocessedJobs)

def mergeReprocessedSeriesCounts(infiles, outfile, series_key):

	# Run
	run_py_job('mergeReprocessedSeriesCounts', infiles, outfile, additional_params=series_key, conda_env='env', W='00:05', GB=4, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S3. Differential expression
#######################################################
#######################################################

#############################################
########## 1. DESeq2
#############################################
# One job per comparison, generated the same way as S2's countsJobs: only
# comparisons belonging to a series with a counts file (either arm) get a
# job -- gated implicitly through counts_file existing, so this does not need
# its own reprocessing-classification check. A series is one arm or the
# other, never both, so whichever of 01-direct/02-reprocessed exists is
# authoritative. No manifest or per-comparison sample table -- run_deseq2
# resolves the perturbation/control GSM split itself, straight from the
# review JSON.

def deseqJobs():
	for series_key, review_file, doc in approvedSeries():
		direct_counts_file = f'data/archs4-census/s02-counts.dir/01-direct/{series_key}/archs4-{series_key}-counts.tsv.gz'
		reprocessed_counts_file = f'data/archs4-census/s02-counts.dir/02-reprocessed/{series_key}/archs4-{series_key}-counts.tsv.gz'
		if os.path.exists(direct_counts_file):
			counts_file = direct_counts_file
		elif os.path.exists(reprocessed_counts_file):
			counts_file = reprocessed_counts_file
		else:
			continue
		for comparison in doc['comparisons']:
			comparison_id = comparison['id']
			outfile = f'data/archs4-census/s03-deseq.dir/{comparison_id}/archs4-{comparison_id}-deseq2.tsv'
			yield [counts_file, 'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv', review_file], outfile, series_key, comparison_id, P.deseqStamp(doc, comparison)

# @follows(extractSeriesCounts, mergeReprocessedSeriesCounts)
@files(deseqJobs)

def runDeseq2(infiles, outfile, series_key, comparison_id, stamp):

	# Run. The stamp (this comparison's perturbation/control GSMs) is written next to the
	# table by the job, for archiveStaleOutputs to compare against later
	if os.path.exists(outfile):
		return
	run_r_job('run_deseq2', infiles, outfile, additional_params=[series_key, comparison_id, stamp], conda_env='env', W='00:20', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. GSEA
#############################################
# One table per comparison, under s04-gsea.dir/01-split -- the other two GSEA outputs
# (2. bridge plots, 4. the merged summary) sit in their own numbered subdirectories of
# the same s04-gsea.dir, not their own top-level stage. Full collections (GO Biological
# Process, WikiPathways, KEGG, the DE-hotspot submodules, and an MSigDB pluripotency
# collection -- Bhattacharya ESC, Wong ESC core, Mueller PluriNet), straight off
# runDeseq2's own output. The file-backed collections are gsea_geneset_files, passed as
# inputs, so a change to any of them reruns these jobs; only the pluripotency collection
# is pulled live via msigdbr, so a msigdbr version bump does not. Heavier than plot_gsea_bridge -- every term in each collection gets
# tested, not just a handful of fixed pathways -- hence the wider time/memory budget below.

@transform(runDeseq2,
		   regex(r'(.*)/s03-deseq.dir/(.*)/archs4-(.*)-deseq2.tsv'),
		   add_inputs(*gsea_geneset_files),
		   r'\1/s04-gsea.dir/01-split/\2/archs4-\3-gsea.tsv')

def runGsea(infiles, outfile):

	# Run
	run_r_job('run_gsea', infiles, outfile, conda_env='env', W='00:30', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. GSEA bridge plot
#############################################
# Two 6-way bridge plots per comparison (germ layer/lineage, and the neural cascade),
# straight off runDeseq2's own output -- no GSEA table of its own needs to exist
# first, plot_gsea_bridge runs fgsea itself on the fly for each panel's pathways: the
# recommended set per lineage role from the Lineage Gene Set Guide (see PLAN.md under
# sandbox048's data/archive/20260926/s04-gsea.dir1/05-gene_set_selection). One task
# per panel, both calling the same R function with a different `additional_params`
# panel name -- same pattern run_deseq2 uses for series_key/comparison_id -- rather
# than one task with two outputs, since ruffus/run_r_job here are wired for one
# outfile per task. See
# BRIDGE_PATHWAYS_GERM_LAYER / BRIDGE_PATHWAYS_NEURAL / BRIDGE_PANELS in
# archs4-census.R.

@transform(runDeseq2,
		   regex(r'(.*)/s03-deseq.dir/(.*)/archs4-(.*)-deseq2.tsv'),
		   add_inputs(*gsea_geneset_files),
		   r'\1/s04-gsea.dir/03-bridge_plots/\2/archs4-\3-gsea_bridge_germ_layer.png')

def plotGseaBridgeGermLayer(infiles, outfile):

	# Run
	run_r_job('plot_gsea_bridge', infiles, outfile, additional_params='germ_layer', conda_env='env', W='00:10', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

@transform(runDeseq2,
		   regex(r'(.*)/s03-deseq.dir/(.*)/archs4-(.*)-deseq2.tsv'),
		   add_inputs(*gsea_geneset_files),
		   r'\1/s04-gsea.dir/03-bridge_plots/\2/archs4-\3-gsea_bridge_neural_cascade.png')

def plotGseaBridgeNeuralCascade(infiles, outfile):

	# Run
	run_r_job('plot_gsea_bridge', infiles, outfile, additional_params='neural_cascade', conda_env='env', W='00:10', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. GSEA merged summary
#############################################
# One long table across every comparison, filtered down to a fixed shortlist of gene sets
# -- the MSigDB pluripotency collection, the ecto-/meso-/mesendo-/endoderm formation and
# development terms from GO:BP, and DE-4.1 -- straight off runGsea's own output. @merge
# rather than one file per comparison, since these are meant to be compared side by side
# across the whole corpus, the same reason calculateComparisonCorrelations/calculatePca
# below are also @merge. See GSEA_MERGE_SETS in Archs4Census.py for the exact list.

@merge(runGsea, 'data/archs4-census/s04-gsea.dir/02-merged/archs4-gsea_merged.tsv')

def mergeGseaResults(infiles, outfile):

	# Run
	run_py_job('mergeGseaResults', infiles, outfile, conda_env='env', W='00:10', GB=4, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 5. Lineage GSEA
#############################################
# The timecourse lineage gene sets (lineage_geneset_files), one collection per version,
# on the same ranking and settings as runGsea, plus a rank-biserial effect size per set.
# Its own task and output directory, so the existing GSEA tables are left as they are.
# The naive and primed gene sets are built first, from the in-house 4CL vs E8 comparison.

@follows('exportPrimedLofComparisons')
@files([naive_primed_deseq_file, primed_lof_comparison_file, 'data/lineage-scores/s01-genesets.dir/lineage_stage_v18/default/lineage_stage_v18-gene_sets.tsv'] + glob.glob('data/archs4-census/s03-deseq.dir/*/archs4-*-deseq2.tsv'),
	   'data/archs4-census/s04-gsea.dir/03-naive_primed_genesets/naive_primed_4cl-gene_sets.tsv')

def buildNaivePrimedGenesets(infiles, outfile):

	# Run
	run_py_job('buildNaivePrimedGenesets', infiles, outfile, conda_env='env', W='00:10', GB=4, n=1, run_locally=True, print_outfile=False, print_cmd=False)

@follows(buildNaivePrimedGenesets)
@transform(runDeseq2,
		   regex(r'(.*)/s03-deseq.dir/(.*)/archs4-(.*)-deseq2.tsv'),
		   add_inputs(*lineage_geneset_files),
		   r'\1/s04-gsea.dir/04-lineage/\2/archs4-\3-lineage_gsea.tsv')

def runLineageGsea(infiles, outfile):

	# Run
	run_r_job('run_lineage_gsea', infiles, outfile, conda_env='env', W='00:20', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 6. Lineage GSEA merged summary
#############################################
# Every comparison's lineage GSEA in one long table, plus a comparison x gene set NES
# table beside it (see mergeLineageGseaResults in Archs4Census.py).

@merge(runLineageGsea, 'data/archs4-census/s04-gsea.dir/06-lineage_merged/archs4-lineage_gsea_merged.tsv')

def mergeLineageGseaResults(infiles, outfile):

	# Run
	run_py_job('mergeLineageGseaResults', infiles, outfile, conda_env='env', W='00:10', GB=4, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 7. GSEA rank-biserial
#############################################
# A rank-biserial effect size for every set runGsea tests, on the same ranking, collections
# and size filter, straight off runDeseq2's own output. Its own task beside runGsea rather
# than extra columns in its tables, so adding it does not rerun GSEA. Nothing is tested per
# set, it is rank sums over one ranking, hence the smaller budget than runGsea. See
# run_gsea_rank_biserial in archs4-census.R.

@transform(runDeseq2,
		   regex(r'(.*)/s03-deseq.dir/(.*)/archs4-(.*)-deseq2.tsv'),
		   add_inputs(*gsea_geneset_files),
		   r'\1/s04-gsea.dir/07-rank_biserial/\2/archs4-\3-gsea_rank_biserial.tsv')

def runGseaRankBiserial(infiles, outfile):

	# Run
	run_r_job('run_gsea_rank_biserial', infiles, outfile, conda_env='env', W='00:10', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 8. GSEA rank-biserial merged summary
#############################################
# Same GSEA_MERGE_SETS shortlist as mergeGseaResults, off runGseaRankBiserial's own output,
# plus a comparison x gene set rank-biserial table beside it (see
# mergeGseaRankBiserialResults in Archs4Census.py).

@merge(runGseaRankBiserial, 'data/archs4-census/s04-gsea.dir/08-rank_biserial_merged/archs4-gsea_rank_biserial_merged.tsv')

def mergeGseaRankBiserialResults(infiles, outfile):

	# Run
	run_py_job('mergeGseaRankBiserialResults', infiles, outfile, conda_env='env', W='00:10', GB=4, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S4. Cross-comparison structure
#######################################################
#######################################################

#############################################
########## 1. Pairwise correlations
#############################################
# One run over every comparison at once -- @merge rather than one job per
# comparison, since a comparison's correlation to every other comparison is
# only meaningful computed together, not incrementally. The long-format
# table is written first, beside outfile, so outfile's own presence means
# both were written -- same convention summariseGsea uses for its long/wide
# pair. See buildLfcMatrix/calculateComparisonCorrelations for the full design.

@merge(runDeseq2, 'data/archs4-census/s05-correlations.dir/archs4-comparison_correlations-wide.tsv.gz')

def calculateComparisonCorrelations(infiles, outfile):

	# Run
	run_py_job('calculateComparisonCorrelations', infiles, outfile, conda_env='env', W='00:15', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Dimensionality reduction
#############################################
# Same @merge-over-everything shape as calculateComparisonCorrelations, for
# the same reason -- PCA needs every comparison in one matrix, not one at a
# time. Loadings and variance-explained are written beside outfile first,
# see calculatePca for the full design.

@merge(runDeseq2, 'data/archs4-census/s06-dimensionality_reduction.dir/archs4-pca_coordinates.tsv.gz')

def calculatePca(infiles, outfile):

	# Run
	run_py_job('calculatePca', infiles, outfile, conda_env='env', W='00:15', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S5. Comparison lists
#######################################################
#######################################################

#############################################
########## 1. Primed loss-of-function comparisons
#############################################
# The comparisons of approved series flagged primed_lof in the review files, with their
# target_genes, perturbation_type and cell_context, as one TSV for downstream pipelines
# (lineage-scores reads it). The review files are the single source of truth: edit a
# comparison's primed_lof / target_genes there, not in the exported file.

@merge(approved_review_files,
	   'data/archs4-census/s07-comparison_lists.dir/archs4-primed_lof_comparisons.tsv')

def exportPrimedLofComparisons(infiles, outfile):

	# Run. ow=True: the table takes a second, and a skipped rerun once left a stale copy
	# (318 comparisons instead of 335)
	run_py_job('exportPrimedLofComparisons', infiles, outfile, ow=True, conda_env='env', W='00:05', GB=2, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S6. Sample PCA
#######################################################
#######################################################
# vst PCA of the samples themselves, once per series (every counted sample, coloured by
# group) and once per comparison (its two arms only), so a grouping can be checked
# against the data and not only the metadata. Counts lookup as in deseqJobs. Each
# output is stamped with the grouping it was computed from (P.seriesPcaStamp,
# P.comparisonPcaStamp), for archiveStaleOutputs. A PCA needs at least
# min_pca_samples samples; with 3 it has only PC1 and PC2.

min_pca_samples = 3

def seriesCountsFile(series_key):

	# Whichever arm's counts exist, direct first, as in deseqJobs
	for arm in ['01-direct', '02-reprocessed']:
		counts_file = f'data/archs4-census/s02-counts.dir/{arm}/{series_key}/archs4-{series_key}-counts.tsv.gz'
		if os.path.exists(counts_file):
			return counts_file

def countedSamples(counts_file):

	# The GSM columns of a counts matrix, from its header line only
	with gzip.open(counts_file, 'rt') as openfile:
		return openfile.readline().rstrip('\n').split('\t')[1:]

#############################################
########## 1. Series PCA
#############################################

def seriesPcaJobs():
	for series_key, review_file, doc in approvedSeries():
		counts_file = seriesCountsFile(series_key)
		if counts_file is None:
			continue
		if len(set(countedSamples(counts_file)) & set(doc['groups'])) < min_pca_samples:
			continue
		outfile = f'data/archs4-census/s08-sample_pca.dir/01-series/{series_key}/archs4-{series_key}-pca_coordinates.csv'
		yield [counts_file, 'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv', review_file], outfile, series_key, P.seriesPcaStamp(doc)

@files(seriesPcaJobs)

def runSeriesPca(infiles, outfile, series_key, stamp):

	# Run
	if os.path.exists(outfile):
		return
	run_r_job('run_sample_pca', infiles, outfile, additional_params=[series_key, 'series', stamp], conda_env='env', W='00:10', GB=6, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Series PCA plot
#############################################

@transform(runSeriesPca,
		   regex(r'(.*)-pca_coordinates.csv'),
		   add_inputs(r'\1-pca_variance.csv'),
		   r'\1-pca.png')

def plotSeriesPca(infiles, outfile):

	# Run
	run_r_job('plot_series_pca', infiles, outfile, conda_env='env', W='00:05', GB=4, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Comparison PCA
#############################################

def comparisonPcaJobs():
	for series_key, review_file, doc in approvedSeries():
		counts_file = seriesCountsFile(series_key)
		if counts_file is None:
			continue
		for comparison in doc['comparisons']:
			perturbation, controls = P.comparisonArms(doc, comparison)
			if len(set(perturbation + controls)) < min_pca_samples or not perturbation or not controls:
				continue
			comparison_id = comparison['id']
			outfile = f'data/archs4-census/s08-sample_pca.dir/02-comparison/{comparison_id}/archs4-{comparison_id}-pca_coordinates.csv'
			yield [counts_file, 'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv', review_file], outfile, series_key, comparison_id, P.comparisonPcaStamp(doc, comparison)

@files(comparisonPcaJobs)

def runComparisonPca(infiles, outfile, series_key, comparison_id, stamp):

	# Run
	if os.path.exists(outfile):
		return
	run_r_job('run_sample_pca', infiles, outfile, additional_params=[series_key, comparison_id, stamp], conda_env='env', W='00:10', GB=6, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Comparison PCA metrics
#############################################

@merge(runComparisonPca, 'data/archs4-census/s08-sample_pca.dir/03-metrics/archs4-sample_pca_metrics.tsv')

def calculateSamplePcaMetrics(infiles, outfile):

	# Run
	run_py_job('calculateSamplePcaMetrics', infiles, outfile, conda_env='env', W='00:10', GB=4, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S7. Publication metadata
#######################################################
#######################################################

#############################################
########## 1. Series publications
#############################################
# One text file per approved series with a primed loss-of-function comparison: its GEO series
# record (and its SuperSeries'), the linked papers' PubMed records and PMC open-access full
# text, to search for mentions of a naive state the sample fields do not carry. NCBI allows 3
# requests a second without an API key, so run with a low -j.

def publicationJobs():
	for series_key, review_file, doc in approvedSeries():
		if not any(x.get('primed_lof', False) for x in doc['comparisons']):
			continue
		outfile = f'data/archs4-census/s09-publications.dir/{series_key}/archs4-{series_key}-publications.txt'
		yield review_file, outfile, series_key

@files(publicationJobs)

def fetchSeriesPublications(infiles, outfile, series_key):

	# Run
	run_py_job('fetchSeriesPublications', infiles, outfile, additional_params=series_key, conda_env='env', W='00:05', GB=2, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S8. Mesendoderm network
#######################################################
#######################################################
# Perturbations (single genes, or the full target set of a multi-gene perturbation) that raise the lineage_stage_v18
# Mesendoderm set, from the primed loss-of-function comparisons
# and the ES perturb-seq active guides, joined by STRING v12 physical edges

# Mesendoderm-up call, also used for the pluripotency-down and neuroectoderm-up node annotations
network_nes_cutoff  = 1.5
network_padj_cutoff = 0.05

# ES perturb-seq per-guide lineage GSEA (padj = BH across the five v18 sets per guide), and the hESC expression
# used to keep guides whose target is at least network_min_tpm TPM in both ESC samples
network_perturbseq_file = 'data/lineage-scores/s02-gsea.dir/02-results/lineage_stage_v18_default/ES-gsea-lineage_stage_v18_default-gene_sets-active_guides.tsv'
network_expression_file = 'data/bulk-rnaseq/s04-expression.dir/ensembl112/DE_timecourse/DE_timecourse-merged_expression.tsv'
network_min_tpm = 1

# Comparisons left out of the network only; they stay in the comparison list
network_excluded_comparisons = {
	'GSE99202__YAP1_CTNNB1_dKO_0h': 'mismatched control, Wnt targets up despite CTNNB1 loss (v18 audit: re-group)',
	'GSE279072__ZMYND11_KO': 'clonal RPS4Y1 loss and WT vs edited batch effect (v18 audit: flag)',
	'GSE279072__ZMYND11_Het': 'ZMYND11 not reduced, clonal Y change and batch effect (v18 audit: flag)',
	'GSE141214__XACT_KO': 'lncRNA with no STRING edges, every lineage set up together',
}

# STRING v12 physical subnetwork, downloaded by lineage-scores S6
network_string_files = ['data/lineage-scores/s06-mesendoderm_network.dir/02-edges/01-downloads/string/9606.protein.physical.links.detailed.v12.0.txt.gz',
						'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/01-downloads/string/9606.protein.info.v12.0.txt.gz',
						'data/lineage-scores/s06-mesendoderm_network.dir/02-edges/01-downloads/hgnc/hgnc_complete_set.txt']

# Node groups for the grouped network layout (node, group, reason); edit to regroup nodes
network_node_group_file = 'data/archs4-census/rawdata/network/archs4-mesendoderm_network-node_groups.tsv'

# Edge variants: STRING channels recombined into one score, and the minimum score kept
network_edge_variants = {
	'experimental': (['experimental'], 0.4),
	'experimental_database': (['experimental', 'database'], 0.4),
}

#############################################
########## 1. Nodes
#############################################

@follows(exportPrimedLofComparisons, runLineageGsea)
@merge([primed_lof_comparison_file, network_perturbseq_file, network_expression_file] + glob.glob('data/archs4-census/s04-gsea.dir/04-lineage/*/archs4-*-lineage_gsea.tsv'),
	   'data/archs4-census/s10-mesendoderm_network.dir/01-nodes/archs4-mesendoderm_network-nodes.tsv')

def getNetworkNodes(infiles, outfile):

	# Run
	run_r_job('get_network_nodes', infiles, outfile, additional_params=[network_nes_cutoff, network_padj_cutoff, network_min_tpm] + list(network_excluded_comparisons.keys()), conda_env='env', W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Edges
#############################################
# Every STRING pair among the nodes, with its channel scores and no threshold

@transform(getNetworkNodes,
		   regex(r'(.*)/01-nodes/(.*)-nodes.tsv'),
		   add_inputs(*network_string_files),
		   r'\1/02-edges/\2-edges.tsv')

def getNetworkEdges(infiles, outfile):

	# Run
	run_r_job('get_network_edges', infiles, outfile, conda_env='env', W='00:20', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Network plots
#############################################
# One job per edge variant: a free layout (Fruchterman-Reingold, unconnected nodes in rows below) and a hub one (node groups around
# a central Mesendoderm node, one repression edge per group), each as a plot and a Cytoscape XGMML

def networkPlotJobs():
	infiles = ['data/archs4-census/s10-mesendoderm_network.dir/01-nodes/archs4-mesendoderm_network-nodes.tsv',
			   'data/archs4-census/s10-mesendoderm_network.dir/02-edges/archs4-mesendoderm_network-edges.tsv',
			   network_node_group_file]
	for variant, (channels, threshold) in network_edge_variants.items():
		outfile = f'data/archs4-census/s10-mesendoderm_network.dir/03-plots/{variant}/archs4-mesendoderm_network-{variant}-score_ge_{threshold}.xgmml'
		yield [infiles, outfile, threshold, channels]

@follows(getNetworkEdges)
@files(networkPlotJobs)

def plotNetwork(infiles, outfile, threshold, channels):

	# Run
	run_r_job('plot_network', infiles, outfile, additional_params=[threshold] + channels, conda_env='env', W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S9. Lineage asymmetry
#######################################################
#######################################################
# Whether the primed loss-of-function comparisons raise the lineage_stage_v18 Mesendoderm set more than the Neuroectoderm set,
# with the tests fixed before their results were read (see test_lineage_asymmetry in archs4-census.R): signed-rank and McNemar,
# per series and with series as a random effect, against matched null sets, by study focus, and without SOX4/SOX11. ARCHS4
# comparisons only, without the comparisons left out of the S8 network; the calls use the network's cutoffs

asymmetry_excluded_comparisons = list(network_excluded_comparisons.keys())
asymmetry_geneset_file = 'data/lineage-scores/s01-genesets.dir/lineage_stage_v18/default/lineage_stage_v18-gene_sets.tsv'

#############################################
########## 1. Study focus
#############################################
# One label per series, lineage_polycomb or other, from its targets and its own GEO and PubMed titles (see get_study_focus)

@follows(exportPrimedLofComparisons, fetchSeriesPublications)
@merge([primed_lof_comparison_file] + glob.glob('data/archs4-census/s09-publications.dir/*/archs4-*-publications.txt'),
	   'data/archs4-census/s11-lineage_asymmetry.dir/01-study_focus/archs4-study_focus.tsv')

def getStudyFocus(infiles, outfile):

	# Run
	run_r_job('get_study_focus', infiles, outfile, conda_env='env', W='00:05', GB=2, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Matched null sets
#############################################
# 1,000 random sets per lineage set, matched gene by gene on hESC baseline expression and cross-comparison fold-change variance

@follows(exportPrimedLofComparisons)
@merge([primed_lof_comparison_file, network_expression_file, asymmetry_geneset_file] + glob.glob('data/archs4-census/s03-deseq.dir/*/archs4-*-deseq2.tsv'),
	   'data/archs4-census/s11-lineage_asymmetry.dir/02-null_sets/archs4-lineage-null_sets.tsv')

def buildMatchedNullSets(infiles, outfile):

	# Run
	run_r_job('build_matched_null_sets', infiles, outfile, additional_params=asymmetry_excluded_comparisons, conda_env='env', W='00:20', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Null set scoring
#############################################
# NES of the lineage sets and their nulls, one job per comparison

def nullScoringJobs():
	null_set_file = 'data/archs4-census/s11-lineage_asymmetry.dir/02-null_sets/archs4-lineage-null_sets.tsv'
	for comparison_id in pd.read_csv(primed_lof_comparison_file, sep='\t')['comparison_id']:
		if comparison_id in asymmetry_excluded_comparisons:
			continue
		deseq_file = f'data/archs4-census/s03-deseq.dir/{comparison_id}/archs4-{comparison_id}-deseq2.tsv'
		outfile = f'data/archs4-census/s11-lineage_asymmetry.dir/03-null_scores/{comparison_id}/archs4-{comparison_id}-null_scores.tsv'
		yield [deseq_file, null_set_file, asymmetry_geneset_file], outfile

@follows(buildMatchedNullSets)
@files(nullScoringJobs)

def scoreMatchedNullSets(infiles, outfile):

	# Run
	run_r_job('score_matched_null_sets', infiles, outfile, conda_env='env', W='00:30', GB=6, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Tests
#############################################
# One table of every test (effect size, 95% CI, p, n), plus a per-comparison table and the leave-one-series-out results

@follows(getStudyFocus, runLineageGsea)
@merge([scoreMatchedNullSets, primed_lof_comparison_file, 'data/archs4-census/s11-lineage_asymmetry.dir/01-study_focus/archs4-study_focus.tsv'] + glob.glob('data/archs4-census/s04-gsea.dir/04-lineage/*/archs4-*-lineage_gsea.tsv'),
	   'data/archs4-census/s11-lineage_asymmetry.dir/04-tests/archs4-lineage_asymmetry-tests.tsv')

def testLineageAsymmetry(infiles, outfile):

	# Run
	run_r_job('test_lineage_asymmetry', infiles, outfile, additional_params=[network_nes_cutoff, network_padj_cutoff] + asymmetry_excluded_comparisons, conda_env='env', W='00:30', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')