#################################################################
#################################################################
############### TF-PerturbSeq - bulk RNA-Seq ################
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
import re
import time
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
r_source = 'pipeline/scripts/bulk-rnaseq.R'
py_source = 'pipeline/scripts/BulkRnaseq.py'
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
#import BulkRnaseq as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
# Salmon index. salmon_index_tx2gene is a repo-local copy of this index's own GENCODE v49
# transcript->gene mapping (parsed from the same gencode.v49.transcripts.fa.gz that built
# salmon_index_v49_decoy) - not zhangn2's genome/ dir (not writable by us), and not an
# independently-versioned Ensembl EnsDb (AH109606), which covers a narrower transcript set than
# the actual index every sample here was quantified against and silently undercounts genes with
# GENCODE-only isoforms (e.g. NANOG: 4 EnsDb transcripts vs 6 real GENCODE transcripts)
salmon_index = '/data1/huangfud/zhangn2/genome/salmon_hg38/salmon_index_v49_decoy'
salmon_index_tx2gene = 'data/bulk-rnaseq/rawdata/salmon/tx2gene.tsv'

# ARCHS4 build: kallisto 0.46.1 and its Ensembl 107 cDNA+ncRNA index, built by xalign exactly as ARCHS4 does (see archs4-census), the FASTA it
# was built from (xalign appends the ncRNA records into it, so it covers every indexed transcript), and ARCHS4's own gene list
archs4_kallisto_bin = '/data1/huangfud/torred1/sandbox/sandbox049-archs4_sample_rescue/xalign_data/kallisto/kallisto'
archs4_kallisto_index = '/data1/huangfud/torred1/sandbox/sandbox049-archs4_sample_rescue/xalign_data/index/107/kallisto_homo_sapiens.idx'
archs4_kallisto_fasta = '/data1/huangfud/torred1/sandbox/sandbox049-archs4_sample_rescue/xalign_data/homo_sapiens.107.fastq.gz'
archs4_gene_annotations = 'data/archs4-census/s01-archs.dir/02-metadata/archs4-gene_annotations.tsv'

# Ensembl 112 build: kallisto 0.52.0 index and transcript-to-gene table built by kb ref (genome-indices) from the Ensembl GRCh38.112 GTF and
# primary assembly, the same annotation as the TSS work, plus the GTF itself for gene names and biotypes. Quantified with the kallisto binary
# bundled in kb-python, the one kb ref built the index with: the conda kallisto 0.52.0 is a different build and segfaults on this index
ensembl_kallisto_bin = '/home/torred1/.conda/envs/kallisto_env/lib/python3.12/site-packages/kb_python/bins/linux/kallisto/kallisto'
ensembl_kallisto_index = '/data1/huangfud/torred1/genome-indices/human/hg38/kallisto_index/Homo_sapiens.GRCh38.112-kallisto_index.idx'
ensembl_kallisto_t2g = '/data1/huangfud/torred1/genome-indices/human/hg38/kallisto_index/Homo_sapiens.GRCh38.112-kallisto_t2g.txt'
ensembl_gtf = '/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112.gtf'

#######################################################
#######################################################
########## S1. Prepare FASTQ files
#######################################################
#######################################################

#############################################
########## 1. Link timecourse FASTQ
#############################################
# Our DE and NE timecourse FASTQs as delivered by IGO (copied from the lab server into rawdata/timecourse_fastq), linked into
# s01-fastq.dir/<series>_timecourse/<sample>/<sample>_R1/R2.fastq.gz, with the IGO sample name's hyphens turned into underscores
# (e.g. DE-12h-1 -> DE_12h_1, ESC-1 -> ESC_1, E8-0h-1 -> E8_0h_1)

def linkTimecourseFastqJobs():
	for infile in glob.glob('data/bulk-rnaseq/rawdata/timecourse_fastq/*/Sample_*/*_R[12]_001.fastq.gz'):
		series, sample, read = re.match(r'.*/timecourse_fastq/(DE|NE)/Sample_(.*)_IGO_\d+_\d+/.*_(R[12])_001.fastq.gz', infile).groups()
		sample = sample.replace('-', '_')
		yield [infile, f'data/bulk-rnaseq/s01-fastq.dir/{series}_timecourse/{sample}/{sample}_{read}.fastq.gz']

@files(linkTimecourseFastqJobs)

def linkTimecourseFastq(infile, outfile):

	# Make the sample directory
	os.makedirs(os.path.dirname(outfile), exist_ok=True)

	# Link to the resolved path, so the link doesn't depend on the data/ symlink it was made through
	os.symlink(os.path.realpath(infile), outfile)

#############################################
########## 2. Link Xu NE timecourse FASTQ
#############################################
# Xu et al. NE timecourse FASTQs (GSE279036 NT set1, d0-d10, downloaded from SRA into rawdata/fastq/NE_differentiation_Xu), linked into
# s01-fastq.dir/NE_Xu_timecourse/<sample>/<sample>_R1/R2.fastq.gz with short sample names (e.g. NT_d0_set1_RNA-seq_rep1_GSM8559833 -> NE_Xu_d0_1)

def linkXuFastqJobs():
	for infile in glob.glob('data/bulk-rnaseq/rawdata/fastq/NE_differentiation_Xu/Sample_*/*_R[12].fastq.gz'):
		day, rep, read = re.match(r'.*/NT_d(\d+)_set1_RNA-seq_rep(\d+)_GSM\d+_(R[12]).fastq.gz', infile).groups()
		sample = f'NE_Xu_d{day}_{rep}'
		yield [infile, f'data/bulk-rnaseq/s01-fastq.dir/NE_Xu_timecourse/{sample}/{sample}_{read}.fastq.gz']

@files(linkXuFastqJobs)

def linkXuFastq(infile, outfile):

	# Make the sample directory
	os.makedirs(os.path.dirname(outfile), exist_ok=True)

	# Link to the resolved path, so the link doesn't depend on the data/ symlink it was made through
	os.symlink(os.path.realpath(infile), outfile)

#############################################
########## 3. Merge SOX4/SOX11 lanes
#############################################
# SOX4/SOX11 KO FASTQs as delivered by IGO, one file per lane and read, concatenated per sample into
# s01-fastq.dir/SOX4_SOX11_KO/<sample>/<sample>_R1/R2.fastq.gz, with hyphens turned into underscores (e.g. Ctrl-ES-rep1 -> Ctrl_ES_rep1)

def mergeSoxFastqJobs():
	lane_files = {}
	for infile in glob.glob('/data1/huangfud/0shared/sox_ko_rnaseq/Sample_*/*_R[12]_001.fastq.gz'):
		sample, read = re.match(r'.*/Sample_(.*)_IGO_\d+_\d+/.*_(R[12])_001.fastq.gz', infile).groups()
		sample = sample.replace('-', '_')
		lane_files.setdefault(f'data/bulk-rnaseq/s01-fastq.dir/SOX4_SOX11_KO/{sample}/{sample}_{read}.fastq.gz', []).append(infile)
	for outfile, infiles in lane_files.items():
		yield [sorted(infiles), outfile]

@files(mergeSoxFastqJobs)

def mergeSoxFastq(infiles, outfile):

	# Infiles
	infiles_str = ' '.join(infiles)

	# Command
	cmd_str = '''cat {infiles_str} > {outfile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='00:15', GB=10, n=1, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S2. QC
#######################################################
#######################################################

#############################################
########## 1. FASTQC
#############################################

@transform('data/bulk-rnaseq/s01-fastq.dir/*/*/*.fastq.gz',
		   regex(r'.*/s01-fastq.dir/(.*)/(.*)/(.*).fastq.gz'),
		   r'data/bulk-rnaseq/s02-qc.dir/\1/\2/\3_fastqc.html')

def runFastQC(infile, outfile):

	# Command
	cmd_str = '''fastqc --outdir=$(dirname {outfile}) {infile}'''.format(**locals())
	
	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='01:00', GB=12, n=1, print_cmd=False)

# #############################################
# ########## 2. Trim reads
# #############################################

# @subdivide('data/bulk-rnaseq/rawdata/fastq/*/renamed/*.fastq.gz',
# 		   regex(r'(.*)/(renamed)/(.*)_R1.fastq.gz'),
# 		   add_inputs(r'\1/\2/\3_R2.fastq.gz'),
# 		   r'\1/trimmed/\3_trimmed.fastq.gz')

# def trimAdapters(infiles, outfile):

# 	# Get directory
# 	outdir = os.path.dirname(outfile)

# 	# Command
# 	cmd_str = '''trim_galore --paired --output_dir {outdir} {infiles[0]} {infiles[1]}'''.format(**locals())

# 	# Run
# 	# if len(outfiles) == 0:
# 	run_job(cmd_str, outfile, conda_env='qc_env', W='06:00', GB=25, n=2, print_cmd=False)

# #############################################
# ########## 3. MultiQC
# #############################################

# def qcJobs():
# 	qc_files = (
# 		('/home/torred1/pipelines/chipseq-analysis/data/s02-qc.dir/fastqc/raw', 'data/s02-qc.dir/multiqc/01-raw_fastq/multiqc_report.html'),
# 		('/home/torred1/pipelines/chipseq-analysis/data/s02-qc.dir/fastqc/trimmed', 'data/s02-qc.dir/multiqc/02-trimmed_fastq/multiqc_report.html'),
# 		('/home/torred1/pipelines/chipseq-analysis/data/s01-fastq.dir/trimmed', 'data/s02-qc.dir/multiqc/03-trimming_results/multiqc_report.html'),
# 		('/home/torred1/pipelines/chipseq-analysis/data/s03-alignment.dir', 'data/s02-qc.dir/multiqc/04-alignment_results/multiqc_report.html')
# 		# filtered BAM?
# 	)
# 	for infile, outfile in qc_files:
# 		yield (infile, outfile)

# @files(qcJobs)

# def runMultiQC(infile, outfile):

# 	# Command
# 	cmd_str = 'multiqc --ignore logs --outdir $(dirname {outfile}) {infile}'.format(**locals())

# 	# Run
# 	run_job(cmd_str, outfile, conda_env='qc_env', W="00:20", GB=5, n=1, print_cmd=False, run_locally=False)


#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################


#######################################################
#######################################################
########## S3. Kallisto
#######################################################
#######################################################
# Every dataset in s01-fastq.dir quantified twice: once exactly as ARCHS4 does (archs4), for comparison with ARCHS4 and archs4-census,
# and once against the Ensembl GRCh38.112 annotation used by the TSS work (ensembl112), which is the primary quantification

#############################################
########## 1. Run kallisto, ARCHS4 build
#############################################
# kallisto 0.46.1 on the Ensembl 107 cDNA+ncRNA index built by xalign, with ARCHS4's own call (unstranded, no bootstraps)

@collate('data/bulk-rnaseq/s01-fastq.dir/*/*/*.fastq.gz',
		 regex(r'.*/s01-fastq.dir/(.*)/(.*)/.*_R[12].fastq.gz'),
		 add_inputs(archs4_kallisto_bin, archs4_kallisto_index),
		 r'data/bulk-rnaseq/s03-kallisto.dir/archs4/\1/\2/abundance.tsv')

def runKallistoArchs4(infiles, outfile):

	# Split infiles: one (fastq, kallisto binary, index) tuple per read
	r1 = [x[0] for x in infiles if '_R1' in x[0]][0]
	r2 = [x[0] for x in infiles if '_R2' in x[0]][0]
	kallisto_bin, kallisto_index = infiles[0][1:]

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = '''{kallisto_bin} quant -i {kallisto_index} -t 8 -o {outdir} {r1} {r2}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='01:00', GB=16, n=8, print_cmd=False)

#############################################
########## 2. Run kallisto, Ensembl 112
#############################################
# kallisto 0.52.0 on the kb ref index of the Ensembl GRCh38.112 primary assembly, reverse-stranded (all four datasets are ISR), 30 bootstraps

@collate('data/bulk-rnaseq/s01-fastq.dir/*/*/*.fastq.gz',
		 regex(r'.*/s01-fastq.dir/(.*)/(.*)/.*_R[12].fastq.gz'),
		 add_inputs(ensembl_kallisto_bin, ensembl_kallisto_index),
		 r'data/bulk-rnaseq/s03-kallisto.dir/ensembl112/\1/\2/abundance.tsv')

def runKallistoEnsembl(infiles, outfile):

	# Split infiles: one (fastq, kallisto binary, index) tuple per read
	r1 = [x[0] for x in infiles if '_R1' in x[0]][0]
	r2 = [x[0] for x in infiles if '_R2' in x[0]][0]
	kallisto_bin, kallisto_index = infiles[0][1:]

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = '''{kallisto_bin} quant -i {kallisto_index} --rf-stranded -b 30 -t 8 -o {outdir} {r1} {r2}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='02:00', GB=16, n=8, print_cmd=False)

#############################################
########## 3. Gene counts, ARCHS4 build
#############################################
# Transcript counts summed per Ensembl 107 gene and reindexed to ARCHS4's gene list, as in archs4-census reprocessSampleFastq,
# plus a copy with alternate-haplotype and patch genes collapsed onto the primary-assembly gene of the same symbol

@collate(runKallistoArchs4,
		 regex(r'(.*)/s03-kallisto.dir/archs4/(.*)/.*/abundance.tsv'),
		 add_inputs(archs4_kallisto_fasta, archs4_gene_annotations),
		 r'\1/s04-expression.dir/archs4/\2/\2-counts.tsv')

def aggregateKallistoArchs4(infiles, outfile):

	# Flatten infiles: the per-sample abundance.tsv files, then the FASTA and gene annotations once
	infiles = [x[0] for x in infiles] + list(infiles[0][1:])

	# Run
	run_py_job('aggregateKallistoArchs4', infiles, outfile, conda_env='archs4rescue_env', W='00:30', GB=20, n=1, print_cmd=False)

#############################################
########## 4. Merge expression, Ensembl 112
#############################################
# tximport of the kallisto quantifications per dataset, with genes and annotations from the Ensembl GRCh38.112 GTF;
# same outputs as the old Salmon merge (long table of counts and TPM, and the DESeq2 object)

@collate(runKallistoEnsembl,
		 regex(r'(.*)/s03-kallisto.dir/ensembl112/(.*)/.*/abundance.tsv'),
		 add_inputs(ensembl_kallisto_t2g, ensembl_gtf),
		 r'\1/s04-expression.dir/ensembl112/\2/\2-merged_expression.tsv')

def mergeKallistoEnsembl(infiles, outfile):

	# Flatten infiles: the per-sample abundance.tsv files, then the t2g and GTF once
	infiles = [x[0] for x in infiles] + list(infiles[0][1:])

	# Run
	run_r_job('merge_expression_kallisto', infiles, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S4. Differential expression
#######################################################
#######################################################

#############################################
########## 1. Fit DESeq2 (one joint model per dataset)
#############################################
# One DESeq2 model per dataset across all of its samples, from the Ensembl 112 kallisto merge, plus a VST PCA colored by timepoint
# (timecourses) or genotype and stage (SOX4/SOX11 KO). SOX4/SOX11 KO is also fit separately within each stage (ES, DE)

def fitDeseq2Jobs():
	for infile in glob.glob('data/bulk-rnaseq/s04-expression.dir/ensembl112/*/*-merged_expression_dds.rds'):
		dataset = os.path.basename(os.path.dirname(infile))
		stages = ['all', 'ES', 'DE'] if dataset == 'SOX4_SOX11_KO' else ['all']
		for stage in stages:
			name = dataset if stage == 'all' else f'{dataset}_{stage}'
			yield [infile, f'data/bulk-rnaseq/s05-deseq2.dir/{name}/{name}-fitted_dds.rds', stage]

@files(fitDeseq2Jobs)

def fitDeseq2(infile, outfile, stage):

	# Run
	run_r_job('fit_deseq2_dataset', infile, outfile, additional_params=[stage], W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Extract differential expression (per comparison, from the joint fit)
#############################################
# Shrunken (ashr) and unshrunken contrasts pulled from each dataset's joint fit: consecutive timepoints plus baseline vs last timepoint
# for the timecourses, and each KO vs Ctrl within a stage for SOX4/SOX11 KO; gene names and biotypes from the Ensembl GRCh38.112 GTF

def timecourseComparisons(timepoints):
	return [(timepoints[i], timepoints[i+1]) for i in range(len(timepoints)-1)] + [(timepoints[0], timepoints[-1])]

sox_comparisons = {stage: [(f'Ctrl_{stage}', f'{genotype}_{stage}') for genotype in ['SOX4_KO', 'SOX11_KO', 'SOX11_SOX4_dKO']] for stage in ['ES', 'DE']}
deseq2_comparisons = {
	'DE_timecourse': timecourseComparisons(['ESC'] + [f'DE_{h}h' for h in range(12, 73, 12)]),
	'NE_timecourse': timecourseComparisons(['E8_0h'] + [f'NE_{h}h' for h in range(12, 73, 12)]),
	'NE_Xu_timecourse': timecourseComparisons([f'NE_Xu_d{d}' for d in range(11)]),
	'SOX4_SOX11_KO': sox_comparisons['ES'] + sox_comparisons['DE'],
	'SOX4_SOX11_KO_ES': sox_comparisons['ES'],
	'SOX4_SOX11_KO_DE': sox_comparisons['DE'],
}

def differentialExpressionJobs():
	for name, comparisons in deseq2_comparisons.items():
		for cond_a, cond_b in comparisons:
			yield [(f'data/bulk-rnaseq/s05-deseq2.dir/{name}/{name}-fitted_dds.rds', ensembl_gtf), f'data/bulk-rnaseq/s06-differential_expression.dir/{name}/{cond_a}-vs-{cond_b}.tsv']

@follows(fitDeseq2)

@files(differentialExpressionJobs)

def runDifferentialExpression(infiles, outfile):

	# Run
	run_r_job('run_differential_expression_kallisto', infiles, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. GSEA (fgsea)
#############################################

# fgsea on every contrast's shrunken LFC against the perturbseq-regression gene sets: the 5 GMT collections, the DE and ES hotspot
# submodules, and the DE timecourse mfuzz k=6 clusters (top 100-300, DE/ES-filtered). One job per contrast and gene-set file
gsea_genesets = sorted(glob.glob('data/perturbseq-regression/s03-gsea.dir/02-gene_sets/gmt/*.tsv')) + \
	sorted(glob.glob('data/perturbseq-regression/s03-gsea.dir/02-gene_sets/hotspot_perturbseq/*-hotspot_modules.tsv')) + \
	sorted(glob.glob('data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/DE_timecourse-gene_clustering_data_var0.3_k6_top*.tsv'))

def gseaJobs():
	for _, de_file in differentialExpressionJobs():
		name = os.path.basename(os.path.dirname(de_file))
		comparison = os.path.basename(de_file).replace('.tsv', '')
		for geneset_file in gsea_genesets:
			geneset_type = os.path.basename(geneset_file).replace('.tsv', '')
			yield [(de_file, geneset_file), f'data/bulk-rnaseq/s08-gsea.dir/{name}/{comparison}-{geneset_type}.tsv']

@follows(runDifferentialExpression)

@files(gseaJobs)

def runGSEA(infiles, outfile):

	# Run
	run_r_job('run_gsea', infiles, outfile, W='00:15', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S5. Gene clustering
#######################################################
#######################################################

#############################################
########## 1. Prepare data
#############################################
# Per timecourse (DE, NE, Xu NE) from the Ensembl 112 kallisto merge: VST, top 50% or 30% most variable genes, mean per timepoint, z-scored

@subdivide('data/bulk-rnaseq/s04-expression.dir/ensembl112/*_timecourse/*-merged_expression_dds.rds',
		   regex(r'.*/ensembl112/(.*)/.*-merged_expression_dds.rds'),
		   r'data/bulk-rnaseq/s07-gene_clustering.dir/\1/1-data/*.rds',
		   r'data/bulk-rnaseq/s07-gene_clustering.dir/\1/1-data/\1-gene_clustering_data_var{var_percentile}.rds')

def prepareClusteringData(infile, outfiles, outfileRoot):

	# Variance percentile cutoffs to test (top X% most variable genes)
	var_percentiles = [0.5, 0.3]

	for var_percentile in var_percentiles:

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('prepare_clustering_data', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True, additional_params=[var_percentile])

#############################################
########## 2. Run MFuzz
#############################################

@transform(prepareClusteringData,
		   regex(r'(.*)/1-data/(.*)_(var.*).rds'),
		   r'\1/2-mfuzz/\3/\2_\3_mfuzz.rda')

def runMfuzz(infile, outfile):

	# Run
	run_r_job('run_mfuzz', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

#############################################
########## 3. Extract cluster membership
#############################################
# Cluster membership at k = 6-20 for the top 30% most variable genes, with gene names from the Ensembl 112 merge

@subdivide(runMfuzz,
		   regex(r'(.*)/s07-gene_clustering.dir/(.*)/2-mfuzz/var0.3/(.*)_mfuzz.rda'),
		   add_inputs(r'\1/s04-expression.dir/ensembl112/\2/\2-merged_expression.tsv'),
		   r'\1/s07-gene_clustering.dir/\2/3-cluster_membership/var0.3/\3_*.tsv',
		   r'\1/s07-gene_clustering.dir/\2/3-cluster_membership/var0.3/\3_k{selected_k}.tsv')

def getClusterMembership(infiles, outfiles, outfileRoot):

	# Selected k
	for selected_k in range(6, 21):

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('get_cluster_membership', infiles, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

#############################################
########## 4. gProfiler
#############################################

@transform('data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/var0.3/ESC_DE-gene_clustering_data_var0.3_k6.tsv',
		   regex(r'(.*)/3-cluster_membership/(.*).tsv'),
		   r'\1/4-gprofiler/\2_gprofiler.tsv')

def runGProfiler(infile, outfile):

	# Run
	run_r_job('run_gprofiler', infile, outfile, W='00:10', GB=15, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

# @subdivide('data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/var0.3/ESC_DE-gene_clustering_data_var0.3_k*.tsv',
# 		   regex(r'(.*)/3-cluster_membership/(.*).tsv'),
# 		   r'\1/4-gprofiler/\2_*.tsv',
# 		   r'\1/4-gprofiler/\2_membership{membership_threshold}.tsv')

# def runGProfiler(infile, outfiles, outfileRoot):

# 	# Membership thresholds to test
# 	membership_thresholds = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]

# 	# Loop through thresholds
# 	for membership_threshold in membership_thresholds:

# 		# Get outfile
# 		outfile = outfileRoot.format(**locals())

# 		# Run
# 		run_r_job('run_gprofiler', infile, outfile, W='00:10', GB=15, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

#############################################
########## 5. Export gene sets - moved to pipeline-perturbseq-regression.py to be used for GSEA in that pipeline
#############################################

# # @subdivide('data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/*.tsv',
# # 		   regex(r'(.*)/3-cluster_membership/(.*).tsv'),
# # 		   r'\1/5-gene_sets/\2_membership*.tsv',
# # 		   r'\1/5-gene_sets/\2_membership{membership_threshold}.tsv')

# @subdivide('data/bulk-rnaseq/s05-gene_clustering.dir/3-cluster_membership/var0.3/ESC_DE-gene_clustering_data_var0.3_k7.tsv',
# 		   regex(r'(.*)/3-cluster_membership/.*?/(.*).tsv'),
# 		   r'/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/\2_top*.tsv',
# 		   r'/home/torred1/pipelines/tf-perturbseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/mfuzz/\2_top{top_n}.tsv')

# def extractGeneSets(infile, outfiles, outfileRoot):

# 	# Top N genes per cluster to export
# 	top_n_values = [100, 200, 300, 400, 500, 1000, 2000]

# 	# Loop through top N values
# 	for top_n in top_n_values:

# 		# Get outfile
# 		outfile = outfileRoot.format(**locals())

# 		# Run
# 		run_r_job('extract_gene_sets', infile, outfile, W='00:05', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=False)

#############################################
########## 6. Calculate enrichment
#############################################

# @transform('/home/torred1/pipelines/tf-perturbseq2/data/s05-gsea.dir/1-gene_sets/mfuzz_v5/ESC_DE-gene_clustering_data_var0.3_k7_top*.tsv',
# 		   regex(r'.*/(.*).tsv'),
# 		   add_inputs('/home/torred1/pipelines/tf-perturbseq-model/data/s02-overlaps.dir/level4/chipseq_gene_overlap-level4.qs'),
# 		   r'data/bulk-rnaseq/s05-gene_clustering.dir/5-tf_enrichment/\1-tf_enrichment.tsv')

# def getTfEnrichment(infiles, outfile):

# 	# Run
# 	run_r_job('get_tf_enrichment', infiles, outfile, W='00:15', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=False)

#######################################################
#######################################################
########## S6. TF Expression
#######################################################
#######################################################

#############################################
########## 1. Map TF names
#############################################

@files(('data/bulk-rnaseq/s03-expression.dir/ESC_DE-merged_expression.tsv',
		'data/perturbseq-regression/rawdata/regression_v2/DE_coefs.hdf',
		'data/tf-database/rawdata/hgnc/hgnc_complete_set.txt'),
	   'data/bulk-rnaseq/s06-tf_expression.dir/01-gene_name_matching/ESC_DE-merged_expression-tf_mapping.tsv')

def mapTfNames(infiles, outfile):

	# Run
	run_r_job('map_tf_names', infiles, outfile, W='00:05', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Get TF expression
#############################################

@transform('data/bulk-rnaseq/s06-tf_expression.dir/01-gene_name_matching/ESC_DE-merged_expression-tf_mapping.tsv',
		   regex(r'(.*)/01-gene_name_matching/(.*)-tf_mapping.tsv'),
		   add_inputs('data/bulk-rnaseq/s03-expression.dir/ESC_DE-merged_expression.tsv'),
		   r'\1/02-tf_expression/\2-tf_expression.tsv')

def getTfExpression(infiles, outfile):

	# Run
	run_r_job('get_tf_expression', infiles, outfile, W='00:05', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)


#######################################################
#######################################################
########## S7. Process extra datasets
#######################################################
#######################################################

#############################################
########## 0a. Resolve sample metadata (GEO/SRA)
#############################################

def resolveSampleMetadataJobs():
	# sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/ANP32B_KD/*_samples.tsv')
	# sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/EXOSC3_KD/*_samples.tsv')
	# sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/TADA2B_KO/*_samples.tsv')
	# sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/TCF7L1_KD/*_samples.tsv')
	# sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/TET1_KO_Hsu/*_samples.tsv')
	# sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/ZIC_KO/*_samples.tsv')
	# sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/EZH2i/*_samples.tsv')
	sample_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/NE_differentiation_Xu/*-hESC_samples.tsv')
	for sample_table in sorted(sample_tables):
		outfile = os.path.join(os.path.dirname(sample_table), 'resolved_samples.tsv')
		yield (sample_table, outfile)

@files(resolveSampleMetadataJobs)

def resolveSampleMetadataExtra(infile, outfile):

	# Run 
	run_r_job('resolve_sample_metadata', infile, outfile, W='00:30', GB=5, n=1, run_locally=True, print_outfile=False, print_cmd=False)

'''
ls -1 /home/torred1/pipelines/tf-perturbseq/data/bulk-rnaseq/rawdata/fastq/*/resolved_samples.tsv
'''

#############################################
########## 0b. Download FASTQ (GEO/SRA, parallel per-sample)
#############################################

# One Slurm job per GSM/sample, across every dataset with a resolved_samples.tsv on disk -
# this turns the old fully-serial, hours-long download into N independent parallel Slurm
# jobs. Globs at ruffus build time: a dataset whose 0a job hasn't finished yet simply
# doesn't appear in this invocation's job list, and is picked up on the next one.
def downloadFastqJobs():
	# resolved_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/ANP32B_KD/resolved_samples.tsv')
	# resolved_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/EXOSC3_KD/resolved_samples.tsv')
	# resolved_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/TADA2B_KO/resolved_samples.tsv')
	# resolved_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/TCF7L1_KD/resolved_samples.tsv')
	# resolved_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/TET1_KO_Hsu/resolved_samples.tsv')
	# resolved_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/ZIC_KO/resolved_samples.tsv')
	resolved_tables = glob.glob('data/bulk-rnaseq/rawdata/fastq/NE_differentiation_Xu/resolved_samples.tsv')
	for resolved_table in sorted(resolved_tables):
		dataset_dir = os.path.dirname(resolved_table)
		resolved_dataframe = pd.read_csv(resolved_table, sep='\t', dtype=str)
		for (gsm_id, sample_name), group in resolved_dataframe.groupby(['gsm_id', 'sample_name'], sort=False):
			layout = group['library_layout'].iloc[0]
			sample_dir = f'{dataset_dir}/Sample_{sample_name}_{gsm_id}'
			# R2 (or the single-end file) is written last by the generated job script - the
			# natural completion sentinel for ruffus's skip-if-exists check
			if layout == 'PAIRED':
				outfile = f'{sample_dir}/{sample_name}_{gsm_id}_R2.fastq.gz'
			else:
				outfile = f'{sample_dir}/{sample_name}_{gsm_id}.fastq.gz'
			yield (resolved_table, outfile)

@files(downloadFastqJobs)

def downloadFastqExtra(infile, outfile):

	resolved_table = infile
	sample_dir = os.path.dirname(outfile)

	# Recover gsm_id/sample_name from the Sample_<sample_name>_<gsm_id> directory name
	# (the same layout runSalmonExtra/runSalmonExtraSingleend already require)
	dir_match = re.match(r'Sample_(.+)_(GSM\d+)$', os.path.basename(sample_dir))
	sample_name, gsm_id = dir_match.group(1), dir_match.group(2)

	resolved_dataframe = pd.read_csv(resolved_table, sep='\t', dtype=str)
	rows = resolved_dataframe[
		(resolved_dataframe['gsm_id'] == gsm_id) & (resolved_dataframe['sample_name'] == sample_name)
	].copy()
	rows['run_index'] = rows['run_index'].astype(int)
	rows = rows.sort_values('run_index')
	layout = rows['library_layout'].iloc[0]

	tmp_dir = os.path.join(sample_dir, 'tmp_download')

	# One wget-and-verify block per SRA run (backgrounded together, one `wait`), then one
	# `cat` merge per mate - mirrors submit_GEO_fastq_slurm.sh's &/wait pattern generalized
	# to N runs (TET_TKO-style multi-run GSMs)
	download_lines, checksum_lines, r1_parts, r2_parts = [], [], [], []
	for _, row in rows.iterrows():
		run = row['run_accession']
		r1_part = f'{tmp_dir}/{run}_1.fastq.gz'
		download_lines.append(f'wget -q --tries=3 -O {r1_part} "{row["r1_url"]}" &')
		checksum_lines.append(f'{row["r1_md5"]}  {os.path.basename(r1_part)}')
		r1_parts.append(r1_part)
		if layout == 'PAIRED':
			r2_part = f'{tmp_dir}/{run}_2.fastq.gz'
			download_lines.append(f'wget -q --tries=3 -O {r2_part} "{row["r2_url"]}" &')
			checksum_lines.append(f'{row["r2_md5"]}  {os.path.basename(r2_part)}')
			r2_parts.append(r2_part)

	download_block = '\n'.join(download_lines)
	checksum_block = '\n'.join(checksum_lines)

	if layout == 'PAIRED':
		r1_final = outfile.replace('_R2.fastq.gz', '_R1.fastq.gz')
		merge_block = 'cat {0} > {1}\ncat {2} > {3}'.format(' '.join(r1_parts), r1_final, ' '.join(r2_parts), outfile)
	else:
		merge_block = 'cat {0} > {1}'.format(' '.join(r1_parts), outfile)

	# Heredoc delimiter is plain 'EOF' - script_str is written directly to a file below, not
	# passed through an extra shell-quoting layer, so no escaping is needed here
	script_str = '''#!/bin/bash
set -euo pipefail
mkdir -p {tmp_dir}
{download_block}
wait
cat > {tmp_dir}/checksums.txt <<'EOF'
{checksum_block}
EOF
(cd {tmp_dir} && md5sum -c checksums.txt)
{merge_block}
rm -rf {tmp_dir}
'''.format(**locals())

	script_path = os.path.join(sample_dir, 'download_fastq.sh')
	os.makedirs(sample_dir, exist_ok=True)
	with open(script_path, 'w') as f:
		f.write(script_str)

	# Run - one Slurm job downloads/verifies/merges every run for this one sample. cmd_str
	# is kept as a single atomic "bash <script>" invocation (rather than inlining the
	# multi-statement script text as cmd_str) both so job_scheduler.run_job's `perf stat`
	# prefix wraps one clean subprocess call, and so a persistent, rerunnable, debuggable
	# script is left on disk per sample - mirroring today's per-dataset scripts.
	cmd_str = '''bash {script_path}'''.format(**locals())

	# Wait - stagger submissions one minute apart. ZIC_KO's first real run submitted all 26
	# sample jobs within a ~2 second window, backgrounding up to 52 simultaneous wget
	# connections to ENA at once; 21 of 26 samples came back with one (or both) mates at
	# 0 bytes next to a fully-downloaded sibling mate - an instant-failure pattern
	# consistent with ENA throttling/rejecting excess concurrent connections from one
	# source, not a slow/generic network blip. Spacing submissions out avoids that spike.
	time.sleep(60)

	run_job(cmd_str, outfile, W='02:00', GB=8, n=2, print_cmd=False)

#############################################
########## 0c. De-interleave EZH2i FASTQ (seqkit)
#############################################

# EZH2i's 6 samples are hosted by ENA as single interleaved paired-end files (confirmed via
# read headers alternating "@SRR..N 1/2" / "@SRR..N 2/2"). `seqkit split2 -1 <file> -p 2`
# (no -2 given) round-robins the interleaved stream into two parts, which for strictly-
# alternating mate1/mate2 input is an exact de-interleave.
#
# SAFETY: output goes to a separate paired/ subfolder, never alongside or in place of the
# original. The original interleaved file is NEVER referenced in a destructive operation
# anywhere in this task - not via rm, not via mv, not via -f overwrite of itself.
# Duplication (original + split copy both on disk) is intentional and accepted - a prior
# version of this task deleted the interleaved originals via an unverified rm chained with
# &&, before confirming the split had actually succeeded; that version is not recoverable
# from logs (the Slurm jobs it submitted failed within seconds with no log files ever
# written, root cause undetermined) and must not be reintroduced.
#
# Regex requires the filename to end directly in _GSM\d+.fastq.gz (no further suffix), and
# the paired/ subfolder is a level deeper than the input glob reaches anyway - both are
# belt-and-suspenders against this task ever matching its own output as a future input.
@transform('data/bulk-rnaseq/rawdata/fastq/EZH2i/*/*.fastq.gz',
		   regex(r'(.*)/(.*_GSM\d+)\.fastq\.gz$'),
		   r'\1/paired/\2_R2.fastq.gz')

def deinterleaveEzh2i(infile, outfile):

	outdir = os.path.dirname(outfile)  # .../Sample_<label>_<gsm>/paired
	label_gsm = os.path.basename(infile).replace('.fastq.gz', '')
	part1 = '{0}/{1}.part_001.fastq.gz'.format(outdir, label_gsm)
	part2 = '{0}/{1}.part_002.fastq.gz'.format(outdir, label_gsm)
	r1 = '{0}/{1}_R1.fastq.gz'.format(outdir, label_gsm)

	# Written as a standalone script (not an inline && chain) so it's a persistent,
	# inspectable artifact - same convention as downloadFastqExtra's download_fastq.sh. No
	# rm of infile anywhere. set -euo pipefail means the read-count check below must pass,
	# or the script exits nonzero and outfile is never created - run_job's own ow=False
	# check then correctly retries the whole thing next invocation.
	script_str = '''#!/bin/bash
set -euo pipefail
mkdir -p {outdir}
seqkit split2 -1 {infile} -p 2 -O {outdir} -f
mv {part1} {r1}
mv {part2} {outfile}
r1_lines=$(zcat {r1} | wc -l)
r2_lines=$(zcat {outfile} | wc -l)
if [ "$r1_lines" -eq 0 ] || [ "$r1_lines" -ne "$r2_lines" ]; then
    echo "ERROR: read count mismatch or empty output (R1=$r1_lines lines, R2=$r2_lines lines)" >&2
    exit 1
fi
echo "OK: R1 and R2 each have $((r1_lines / 4)) reads"
'''.format(**locals())

	script_path = '{0}/deinterleave.sh'.format(outdir)
	os.makedirs(outdir, exist_ok=True)
	with open(script_path, 'w') as f:
		f.write(script_str)

	# Run
	cmd_str = '''bash {script_path}'''.format(**locals())
	run_job(cmd_str, outfile, W='01:00', GB=10, n=2, print_cmd=False)

#############################################
########## 1. Salmon
#############################################

# SOX17 KD
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/SOX17_KD/*/*/*.fastq.gz',
# 		 regex(r'.*/fastq/(.*)/(.*)/(.*)_IGO.*/.*.fastq.gz'),
# 		 r'data/bulk-rnaseq/s07-extra_datasets.dir/01-salmon/\1_\2/\3/quant.sf')

# # NE differentiation
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/NE_differentiation/*/*.fastq.gz',
# 		 regex(r'.*/fastq/(.*)/(.*)/.*.fastq.gz'),
# 		 r'data/bulk-rnaseq/s07-extra_datasets.dir/01-salmon/\1/\2/quant.sf')

# Other
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/QSER1_TET1_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/BACH1_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/HDAC2_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/TET_TKO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/PRC2_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/PCGF6_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/CBX4_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/ANP32B_KD/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/TADA2B_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/TET1_KO_Hsu/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/SOX4_SOX11_KO/*/*.fastq.gz',
@collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/NE_differentiation_Xu/*/*.fastq.gz',
		 regex(r'.*/fastq/(.*)/(.*)/.*.fastq.gz'),
		 r'data/bulk-rnaseq/s07-extra_datasets.dir/01-salmon/\1/\2/quant.sf')

def runSalmonExtra(infiles, outfile, salmon_index=salmon_index):

	# Get R1/R2
	r1 = [f for f in infiles if '_R1' in f][0]
	r2 = [f for f in infiles if '_R2' in f][0]

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = '''salmon quant \
		-i {salmon_index} \
		-l A \
		-1 {r1} \
		-2 {r2} \
		-p 16 \
		-o {outdir} \
		--validateMappings \
		--gcBias \
		--seqBias \
		--numBootstraps 30'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='salmon_env', W='04:00', GB=32, n=16, print_outfile=False)

#############################################
########## 1b. Salmon (single-end)
#############################################

# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/EZH2_KO/*/*.fastq.gz',
# @collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/PRC1_KD/*/*.fastq.gz',
@collate('/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/bulk-rnaseq/rawdata/fastq/EXOSC3_KD/*/*.fastq.gz',
		 regex(r'.*/fastq/(.*)/(.*)/.*.fastq.gz'),
		 r'data/bulk-rnaseq/s07-extra_datasets.dir/01-salmon/\1/\2/quant.sf')

def runSalmonExtraSingleend(infiles, outfile, salmon_index=salmon_index):

	# Get fastq (single-end: one file per sample, no _R1/_R2 mates)
	fastq = infiles[0]

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = '''salmon quant \
		-i {salmon_index} \
		-l A \
		-r {fastq} \
		-p 16 \
		-o {outdir} \
		--validateMappings \
		--gcBias \
		--seqBias \
		--numBootstraps 30'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='salmon_env', W='04:00', GB=32, n=16, print_cmd=False)

#############################################
########## 2. Merge expression
#############################################

@collate('data/bulk-rnaseq/s07-extra_datasets.dir/01-salmon/*/*/quant.sf',
		 regex(r'(.*)/01-salmon/([^/]+)/.*/quant.sf'),
		 add_inputs(salmon_index_tx2gene),
		 r'\1/02-expression/\2/\2-merged_expression.tsv')

def mergeExpressionExtra(infiles, outfile):

	# infiles is a list of (quant.sf, tx2gene) tuples (one per matched sample) - flatten to the
	# quant.sf files plus a single trailing tx2gene path, read on the R side via read_tx2gene()
	quant_files = [x[0] for x in infiles]
	tx2gene_file = infiles[0][1]

	# Run
	run_r_job('merge_expression_extra', quant_files + [tx2gene_file], outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. PCA
#############################################

@transform('data/bulk-rnaseq/s07-extra_datasets.dir/02-expression/*/*_dds.rds',
		   regex(r'(.*)/02-expression/(.*?)/.*_dds.rds'),
		   r'\1/03-pca/\2/\2-pca.png')

def runPcaExtra(infile, outfile):

	# Run
	run_r_job('run_pca_extra', infile, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Filter samples
#############################################

@transform('data/bulk-rnaseq/s07-extra_datasets.dir/02-expression/*/*_dds.rds',
		   regex(r'(.*)/02-expression/(.*?)/.*_dds.rds'),
		   r'\1/04-filtered/\2/\2-filtered_dds.rds')

def filterSamplesExtra(infile, outfile):

	# Run
	run_r_job('filter_samples_extra', infile, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4b. Filter samples (SOX4/SOX11/RCOR2 KO)
#############################################

@subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/02-expression/SOX4_SOX11_KO/SOX4_SOX11_KO-merged_expression_dds.rds',
		   regex(r'(.*)/02-expression/(.*?)/.*_dds.rds'),
		   r'\1/04-filtered/\2_*/\2_*-filtered_dds.rds',
		   r'\1/04-filtered/\2_{cell_type}_{group}/\2_{cell_type}_{group}-filtered_dds.rds')

def filterSamplesSoxRcor(infile, outfiles, outfileRoot):

	# Two cell stages (ES/DE) x two sample groups (Ctrl+RCOR2-KO, or Ctrl+SOX4-KO+SOX11-KO+dKO),
	# each written to its own directory (SOX4_SOX11_KO_ES_ctrl_rcor2, etc.) so it slots into
	# the rest of the extra-dataset pipeline's one-dataset-per-directory convention (see
	# filterSamplesExtra/runDifferentialExpressionExtra) rather than sharing one directory
	# across 4 unrelated dds's
	cell_types = ['ES', 'DE']
	groups = ['ctrl_rcor2', 'sox_ko']

	for cell_type in cell_types:
		for group in groups:

			# Get outfile
			outfile = outfileRoot.format(**locals())

			# Run
			run_r_job('filter_samples_sox_rcor', infile, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[cell_type, group])

#############################################
########## 5. Fit DESeq2 (one joint model per dataset, all conditions)
#############################################

@transform('data/bulk-rnaseq/s07-extra_datasets.dir/04-filtered/*/*_dds.rds',
		   regex(r'(.*)/04-filtered/(.*?)/.*_dds.rds'),
		   r'\1/05-fitted/\2/\2-fitted_dds.rds')

def fitDeseq2Extra(infile, outfile):

	# Run
	run_r_job('fit_deseq2', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5b. Extract differential expression (per comparison, from the joint fit)
#############################################

# @subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/05-fitted/*/*-fitted_dds.rds',
# 		   regex(r'(.*)/05-fitted/(.*?)/.*-fitted_dds.rds'),
# 		   r'\1/06-differential_expression/\2/*.tsv',
# 		   r'\1/06-differential_expression/\2/{cond_a}-vs-{cond_b}.tsv')

# def runDifferentialExpressionExtra(infile, outfiles, outfileRoot):

# 	# Conditions present in each filtered dataset (after filterSamplesExtra), in order
# 	dataset_conditions = {
# 		'NE_differentiation': ['Sample_E8-0h_IGO', 'Sample_NE-12h_IGO', 'Sample_NE-24h_IGO', 'Sample_NE-36h_IGO', 'Sample_NE-48h_IGO', 'Sample_NE-60h_IGO', 'Sample_NE-72h_IGO'],
# 		'SOX17_KD_Batch_I': ['Sample_DED2-NC', 'Sample_DED2-S-10', 'Sample_DED2-S-4', 'Sample_DED2-S-pro'],
# 		'SOX17_KD_Batch_II': ['Sample_24h-NT-RNA', 'Sample_24h-S-10-RNA', 'Sample_24h-S-4-RNA', 'Sample_24h-S-pro-RNA'],
# 		'QSER1_TET1_KO': ['WT', 'DKO'],
# 		'BACH1_KO': ['WTD0', 'KOD0'],
# 		'HDAC2_KO': ['WT', 'HDAC2_KO1', 'HDAC2_KO2'],
# 		'PCGF6_KO': ['WT', 'PCGF6KO1', 'PCGF6KO2'],
# 		'EZH2_KO': ['WT', 'Het', 'Null', 'Null_plus_EZH2'],
# 		'PRC2_KO': ['WT', 'E1K', 'E2K', 'E1E2_DKO', 'EED', 'SUZ12'],
# 		'TET_TKO': ['Sample_WT_GEO', 'Sample_TKO_GEO'],
# 		'CBX4_KO': ['WT', 'KO'],
# 		# KDM2B_KO/WT_H1_Cells omitted - not yet quantified by Salmon, so absent from the
# 		# (unfiltered) dds this dataset actually has right now
# 		'PRC1_KD': ['Control_shRNA', 'BCOR_shRNA', 'Control2_shRNA', 'Ring1_RNF2_shRNA'],
# 		'KDM6_KO': ['WT', 'KO1', 'KO2'],
# 		'ANP32B_KD': ['shCTR', 'shA32B'],
# 		'TADA2B_KO': ['WT', 'TADA2BKO'],
# 		'TET1_KO_Hsu': ['CTRL', 'CDKO'],
# 		'NE_differentiation_Xu': [f'NT_d{day}' for day in range(11)],
# 	}

# 	# SOX4/SOX11/RCOR2 KO (filter_samples_sox_rcor): 2 cell stages x 2 sample groups, each its
# 	# own directory (SOX4_SOX11_KO_ES_ctrl_rcor2, etc.) - conditions are "<genotype>_<cell_type>"
# 	# (see merge_expression_extra), Ctrl always first so it lands as the comparison reference
# 	# below, same as WT for HDAC2_KO/PCGF6_KO/PRC2_KO
# 	sox_rcor_genotypes = {
# 		'ctrl_rcor2': ['Ctrl', 'RCOR2'],
# 		'sox_ko':     ['Ctrl', 'SOX4', 'SOX11', 'dKO'],
# 	}
# 	for cell_type in ('ES', 'DE'):
# 		for group, genotypes in sox_rcor_genotypes.items():
# 			dataset_conditions[f'SOX4_SOX11_KO_{cell_type}_{group}'] = [f'{genotype}_{cell_type}' for genotype in genotypes]

# 	# Get dataset name and its conditions
# 	dataset_name = os.path.basename(os.path.dirname(infile))
# 	conditions = dataset_conditions.get(dataset_name)

# 	if conditions is None:
# 		# No comparisons configured for this filtered dataset yet - skip gracefully rather
# 		# than crashing the whole subdivide
# 		print(f'No dataset_conditions entry for {dataset_name!r} ({infile}) - skipping')
# 		return

# 	if dataset_name in ('NE_differentiation', 'NE_differentiation_Xu'):
# 		# Consecutive timepoints, plus first vs last
# 		comparisons = [(conditions[i], conditions[i+1]) for i in range(len(conditions)-1)]
# 		comparisons += [(conditions[0], conditions[-1])]
# 	elif dataset_name in ('QSER1_TET1_KO', 'BACH1_KO', 'TET_TKO', 'CBX4_KO', 'ANP32B_KD', 'TADA2B_KO', 'TET1_KO_Hsu'):
# 		# Single pairwise comparison: WT/WTD0 (reference) vs the knockout
# 		comparisons = [(conditions[0], conditions[1])]
# 	elif dataset_name in ('HDAC2_KO', 'PCGF6_KO', 'PRC2_KO', 'KDM6_KO') or dataset_name.startswith('SOX4_SOX11_KO_'):
# 		# WT/Ctrl (reference) vs each of the independent KO clones/genes/genotypes
# 		comparisons = [(conditions[0], c) for c in conditions[1:]]
# 	elif dataset_name == 'EZH2_KO':
# 		# WT (reference) vs Het/Null/Null+EZH2 rescue, plus Null vs the rescue directly
# 		# (does re-expressing EZH2 actually reverse the Null phenotype)
# 		comparisons = [(conditions[0], c) for c in conditions[1:]]
# 		comparisons += [('Null', 'Null_plus_EZH2')]
# 	elif dataset_name == 'PRC1_KD':
# 		# Two independent shRNA arms, each vs its own matched control (not a shared control
# 		# across both - Control_shRNA and Control2_shRNA are separate experiments)
# 		comparisons = [('Control_shRNA', 'BCOR_shRNA'), ('Control2_shRNA', 'Ring1_RNF2_shRNA'), ('Control2_shRNA', 'BCOR_shRNA'), ('Control_shRNA', 'Ring1_RNF2_shRNA')]
# 	else:
# 		# SOX17_KD batches: control (NC/NT) vs every other condition
# 		control = [c for c in conditions if 'NC' in c or 'NT' in c][0]
# 		comparisons = [(control, c) for c in conditions if c != control]

# 	# Get comparisons and generate outfiles
# 	for cond_a, cond_b in comparisons:

# 		# Get outfile
# 		outfile = outfileRoot.format(**locals())

# 		# Run
# 		run_r_job('run_differential_expression', infile, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 7. Mfuzz clustering (NE timecourse)
#############################################

@subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/04-filtered/NE_differentiation/NE_differentiation-filtered_dds.rds',
		   regex(r'.*/(NE_differentiation-filtered_dds).rds'),
		   r'data/bulk-rnaseq/s07-extra_datasets.dir/07-NE_timecourse_mfuzz/1-data/*.rds',
		   r'data/bulk-rnaseq/s07-extra_datasets.dir/07-NE_timecourse_mfuzz/1-data/NE_differentiation-gene_clustering_data_var{var_percentile}.rds')

def prepareClusteringDataNE(infile, outfiles, outfileRoot):

	# Variance percentile cutoffs to test (top X% most variable genes)
	var_percentiles = [0.5, 0.3]

	for var_percentile in var_percentiles:

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('prepare_clustering_data', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True, additional_params=[var_percentile])

@transform('data/bulk-rnaseq/s07-extra_datasets.dir/07-NE_timecourse_mfuzz/1-data/*.rds',
		   regex(r'(.*)/1-data/(.*)_(var.*).rds'),
		   r'\1/2-mfuzz/\3/\2_\3_mfuzz.rda')

def runMfuzzNE(infile, outfile):

	# Run
	run_r_job('run_mfuzz', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

@subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/07-NE_timecourse_mfuzz/2-mfuzz/var0.3/NE_differentiation-gene_clustering_data_var0.3_mfuzz.rda',
		   regex(r'(.*)/2-mfuzz/(.*)_mfuzz.rda'),
		   add_inputs('data/bulk-rnaseq/s07-extra_datasets.dir/02-expression/NE_differentiation/NE_differentiation-merged_expression.tsv'),
		   r'\1/3-cluster_membership/\2_*.tsv',
		   r'\1/3-cluster_membership/\2_k{selected_k}.tsv')

def getClusterMembershipNE(infiles, outfiles, outfileRoot):

	# Selected k
	for selected_k in range(6, 21):

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('get_cluster_membership', infiles, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

@transform('data/bulk-rnaseq/s07-extra_datasets.dir/07-NE_timecourse_mfuzz/3-cluster_membership/var0.3/NE_differentiation-gene_clustering_data_var0.3_k7.tsv',
		   regex(r'(.*)/3-cluster_membership/(.*).tsv'),
		   r'\1/4-gprofiler/\2_gprofiler.tsv')

def runGProfilerNE(infile, outfile):

	# Run
	run_r_job('run_gprofiler', infile, outfile, W='00:10', GB=15, n=1, run_locally=True, print_outfile=False, print_cmd=False, ow=True)

#############################################
########## 7b. Mfuzz clustering (Xu NE timecourse)
#############################################
# Same recipe as section 7 (NE timecourse), on the Xu NE series (NT set1, d0-d10), in its own
# directory so the in-house NE outputs (ow=True above) are never touched

@subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/04-filtered/NE_differentiation_Xu/NE_differentiation_Xu-filtered_dds.rds',
		   regex(r'.*/(NE_differentiation_Xu-filtered_dds).rds'),
		   r'data/bulk-rnaseq/s07-extra_datasets.dir/12-NE_Xu_timecourse_mfuzz/1-data/*.rds',
		   r'data/bulk-rnaseq/s07-extra_datasets.dir/12-NE_Xu_timecourse_mfuzz/1-data/NE_differentiation_Xu-gene_clustering_data_var{var_percentile}.rds')

def prepareClusteringDataNEXu(infile, outfiles, outfileRoot):

	# Variance percentile cutoffs to test (top X% most variable genes)
	var_percentiles = [0.5, 0.3]

	for var_percentile in var_percentiles:

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('prepare_clustering_data', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True, additional_params=[var_percentile])

@transform('data/bulk-rnaseq/s07-extra_datasets.dir/12-NE_Xu_timecourse_mfuzz/1-data/*.rds',
		   regex(r'(.*)/1-data/(.*)_(var.*).rds'),
		   r'\1/2-mfuzz/\3/\2_\3_mfuzz.rda')

def runMfuzzNEXu(infile, outfile):

	# Run
	run_r_job('run_mfuzz', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

@subdivide('data/bulk-rnaseq/s07-extra_datasets.dir/12-NE_Xu_timecourse_mfuzz/2-mfuzz/var0.3/NE_differentiation_Xu-gene_clustering_data_var0.3_mfuzz.rda',
		   regex(r'(.*)/2-mfuzz/(.*)_mfuzz.rda'),
		   add_inputs('data/bulk-rnaseq/s07-extra_datasets.dir/02-expression/NE_differentiation_Xu/NE_differentiation_Xu-merged_expression.tsv'),
		   r'\1/3-cluster_membership/\2_*.tsv',
		   r'\1/3-cluster_membership/\2_k{selected_k}.tsv')

def getClusterMembershipNEXu(infiles, outfiles, outfileRoot):

	# Selected k
	for selected_k in range(6, 21):

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('get_cluster_membership', infiles, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

# k = 8 is the smallest k separating the neural plate (SOX1/LHX5/SIX3/OTX2), PAX6-wave (PAX6/RAX/EMX2/FEZF2/POU3F2) and late progenitor
# (LHX2/HES5/NR2F1/FOXG1/FABP7) clusters, stable through k = 11; k = 9 only adds a blend of the first two (Dmin drops 1.44 -> 1.23)
@transform('data/bulk-rnaseq/s07-extra_datasets.dir/12-NE_Xu_timecourse_mfuzz/3-cluster_membership/var0.3/NE_differentiation_Xu-gene_clustering_data_var0.3_k8.tsv',
		   regex(r'(.*)/3-cluster_membership/(.*).tsv'),
		   r'\1/4-gprofiler/\2_gprofiler.tsv')

def runGProfilerNEXu(infile, outfile):

	# Run
	run_r_job('run_gprofiler', infile, outfile, W='00:10', GB=15, n=1, run_locally=True, print_outfile=False, print_cmd=False, ow=True)

#############################################
########## 8. Volcano plot
#############################################

# @transform('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/*/*.tsv',
# 		   regex(r'(.*)/06-differential_expression/(.*?)/(.*).tsv'),
# 		   r'\1/08-volcano/\2/\3-volcano.png')

# def plotVolcanoExtra(infile, outfile):

# 	# Mesendoderm/definitive endoderm marker genes to highlight, if present in the results
# 	mesendoderm_markers = ['T', 'MIXL1', 'EOMES', 'GSC', 'FOXA2', 'SOX17', 'GATA4', 'GATA6', 'CER1', 'NODAL', 'LHX1', 'CXCR4']

# 	# Run
# 	run_r_job('plot_volcano_extra', infile, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=mesendoderm_markers)

#############################################
########## 9. GSEA bridge plot
#############################################

# @transform('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/*/*.tsv',
# 		   regex(r'(.*)/06-differential_expression/(.*?)/(.*).tsv'),
# 		   r'\1/09-gsea_bridge/\2/\3-gsea_bridge.png')

# def plotGseaBridgeExtra(infile, outfile):

# 	# Run
# 	run_r_job('plot_gsea_bridge_extra', infile, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 10. GSEA (clusterProfiler)
#############################################

# # Gene-set collection files for run_gsea_clusterprofiler_extra: the 5 GMT-derived collections
# # (GO BP/CC/MF, KEGG, WikiPathways) plus the Hotspot DE-4.1-family submodule definitions.
# # Resolved here at the decorator level via add_inputs() - not hardcoded inside the R function -
# # so every job gets these same reference files attached alongside its own DE comparison table.
# # Bhattacharya ESC (MSigDB C2) is intentionally NOT here: it has no on-disk gene-set file of its
# # own, and is instead pulled live via msigdbr() inside bulk-rnaseq.R (see BRIDGE_PATHWAYS_EXTRA
# # for the identical existing pattern).
# GENESET_DIR_EXTRA = 'data/perturbseq-regression/s03-gsea.dir/02-gene_sets'
# GENESET_FILES_EXTRA = sorted(glob.glob(os.path.join(GENESET_DIR_EXTRA, 'gmt', '*.tsv'))) + [
#     os.path.join(GENESET_DIR_EXTRA, 'hotspot_perturbseq', 'DE-hotspot_modules_20260624.tsv')
# ]

# @transform('data/bulk-rnaseq/s07-extra_datasets.dir/06-differential_expression/*/*.tsv',
# 		   regex(r'(.*)/06-differential_expression/(.*?)/(.*).tsv'),
# 		   add_inputs(*GENESET_FILES_EXTRA),
# 		   r'\1/10-gsea_clusterprofiler/\2/\3-gsea_clusterprofiler.tsv')

# def runGseaClusterProfilerExtra(infiles, outfile):

# 	# Run
# 	run_r_job('run_gsea_clusterprofiler_extra', infiles, outfile, W='00:30', GB=15, n=1, run_locally=False, print_outfile=False, print_cmd=False)

# #############################################
########## 11. Microarray track (LSD1_KD, TCF7L1_KD)
#############################################

# Registry-driven limma/oligo track parallel to the Salmon->DESeq2 S7 track. Each dataset
# contributes a hand-curated data/bulk-rnaseq/rawdata/microarray/<dataset>/<dataset>-hESC_samples.tsv
# (gsm_id, sample_name only - Denis's naming convention, not GEO's title wording). Every derived
# file lands under s07-extra_datasets.dir/11-microarray/<dataset>/; the final DE tables land in
# the shared 06-differential_expression/<dataset>/ and are picked up automatically by
# plotVolcanoExtra / plotGseaBridgeExtra / runGseaClusterProfilerExtra above (which glob
# 06-differential_expression/*/*.tsv and need only gene_name / log2FoldChange / padj).

# limma contrasts per dataset. Each: (output-file label, baseline "genotype|treatment", perturbed
# "genotype|treatment"). log2FoldChange = perturbed - baseline (limma coef groupperturbed),
# matching the pipeline's cond_a-vs-cond_b => cond_b - cond_a convention.
MICROARRAY_DATASETS = {
	'LSD1_KD': {
		'geo_id': 'GSE24844', 'platform': 'agilent',
		'contrasts': [
			('Ctrl-vs-LSD1KD',           'control|none', 'LSD1_KD|none'),
			('Ctrl_DMSO-vs-LSD1KD_DMSO', 'control|DMSO', 'LSD1_KD|DMSO'),
		],
	},
	'TCF7L1_KD': {
		'geo_id': 'GSE69911', 'platform': 'affymetrix',
		# Both plausible baselines against the knockdown - Non_Silencing (scrambled siRNA) is the
		# cleaner control; No_siRNA (no transfection at all) is included too per Denis's call.
		'contrasts': [
			('NonSilencing-vs-TCF7L1KD', 'non_silencing|none', 'TCF7L1_KD|none'),
			('NoSiRNA-vs-TCF7L1KD',      'no_siRNA|none',      'TCF7L1_KD|none'),
		],
	},
}

#############################################
########## 11a. Download raw microarray data
#############################################

# One job per dataset with a <dataset>-hESC_samples.tsv on disk. Fetches the series-level GEO
# supplementary tarball - both GSE24844 and GSE69911 bundle raw files this way (confirmed on
# GEO's FTP listing for GSE69911) - and keeps only the GSMs listed in the sheet, matching each
# to its raw file. No GEO title fetch and no genotype/treatment parsing here: sample_name
# already encodes that per-dataset, and gets parsed in a later step.
def downloadMicroarrayRawJobs():
	sample_tables = glob.glob('data/bulk-rnaseq/rawdata/microarray/*/*-hESC_samples.tsv')
	for sample_table in sorted(sample_tables):
		dataset = os.path.basename(os.path.dirname(sample_table))
		outfile = f'data/bulk-rnaseq/s07-extra_datasets.dir/11-microarray/{dataset}/01-raw/{dataset}-raw_manifest.tsv'
		yield (sample_table, outfile)

@files(downloadMicroarrayRawJobs)

def downloadMicroarrayRaw(infile, outfile):

	dataset = os.path.basename(os.path.dirname(infile))
	geo_id  = MICROARRAY_DATASETS[dataset]['geo_id']

	# getGEOSuppFiles - normal sbatch job; compute nodes have outbound network access to NCBI/EBI
	run_r_job('download_microarray_raw', infile, outfile, W='00:30', GB=8, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[geo_id])

#############################################
########## 11b. Parse sample metadata
#############################################

# sample_name (Denis's own naming, not GEO's) encodes genotype/treatment/replicate, but the
# convention differs per dataset - so this dispatches on dataset name to a small per-dataset
# regex parser in R, same pattern filter_samples_extra already uses. Output keeps the
# genotype|treatment|replicate|label schema the DE/PCA steps already expect.
@transform(downloadMicroarrayRaw,
		   regex(r'(.*)/01-raw/(.+)-raw_manifest\.tsv'),
		   r'\1/02-sample_metadata/\2-sample_metadata.tsv')

def parseMicroarraySampleMetadata(infile, outfile):

	# Run
	run_r_job('parse_microarray_sample_metadata', infile, outfile, W='00:10', GB=5, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 11c. Normalize (platform-dispatched)
#############################################

# Agilent (LSD1_KD) uses limma (read.maimages/backgroundCorrect/normalizeBetweenArrays) in the
# default env. Affymetrix (TCF7L1_KD) uses oligo::rma() in the microarray_env conda env - the
# oligo + pd.hugene.1.0.st.v1 + hugene10sttranscriptcluster.db stack couldn't be solved into the
# default env (bioconda's dependency graph for that combo is broken across every R version), so
# it lives isolated. Both converge on the same log2 gene x sample matrix.
@transform(parseMicroarraySampleMetadata,
		   regex(r'(.*)/02-sample_metadata/(.+)-sample_metadata\.tsv'),
		   r'\1/03-normalized/\2-normalized_expr.tsv')

def normalizeMicroarray(infile, outfile):

	dataset  = os.path.basename(os.path.dirname(os.path.dirname(infile)))
	platform = MICROARRAY_DATASETS[dataset]['platform']

	# Run
	run_r_job('normalize_microarray', infile, outfile, W='00:20', GB=16, n=1, run_locally=False, print_outfile=False, print_cmd=False, conda_env='microarray_env' if platform == 'affymetrix' else False, additional_params=[platform])

#############################################
########## 11d. PCA (QC)
#############################################

# Dataset-agnostic (genotype/treatment/label columns are already uniform from
# parseMicroarraySampleMetadata) - no manual per-dataset color/shape palette; ggplot's automatic
# discrete scales cover whatever genotype/treatment values a given dataset has.
@transform(normalizeMicroarray,
		   regex(r'(.*)/03-normalized/(.+)-normalized_expr\.tsv'),
		   add_inputs(r'\1/02-sample_metadata/\2-sample_metadata.tsv'),
		   r'\1/04-pca/\2-pca.png')

def plotPcaMicroarray(infiles, outfile):

	# Run
	run_r_job('plot_pca_microarray', infiles, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 11e. Differential expression (limma, per contrast)
#############################################

# Dataset-agnostic - contrasts come from MICROARRAY_DATASETS' registry (11.), not hardcoded here.
# Outputs land in the shared 06-differential_expression/<dataset>/, a sibling of 11-microarray/,
# not nested under it - same directory plotVolcanoExtra/runGseaClusterProfilerExtra already glob.
@subdivide(normalizeMicroarray,
		   regex(r'(.*)/11-microarray/(.+)/03-normalized/.+-normalized_expr\.tsv'),
		   add_inputs(r'\1/11-microarray/\2/02-sample_metadata/\2-sample_metadata.tsv'),
		   r'\1/06-differential_expression/\2/*.tsv',
		   r'\1/06-differential_expression/\2/{label}.tsv')

def runMicroarrayDe(infiles, outfiles, outfileRoot):

	dataset = os.path.basename(os.path.dirname(os.path.dirname(infiles[0])))

	# One job per limma contrast (see MICROARRAY_DATASETS[dataset]['contrasts'])
	for label, baseline_spec, perturbed_spec in MICROARRAY_DATASETS[dataset]['contrasts']:

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('run_microarray_de', infiles, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[baseline_spec, perturbed_spec])

# #######################################################
# #######################################################
# ########## S6. WGCNA
# #######################################################
# #######################################################

# #############################################
# ########## 1. Scale-free topology
# #############################################

# @transform('data/bulk-rnaseq/s03-expression.dir/ESC_DE-merged_expression_dds.rds',
# 		   regex(r'(.*)/s03-expression.dir/(ESC_DE-merged_expression_dds).rds'),
# 		   r'data/bulk-rnaseq/s06-wgcna.dir/1-soft_threshold_v3/\2_soft_threshold.png')

# def runWgcnaSoftThreshold(infile, outfile):

# 	# Run
# 	run_r_job('run_wgcna_soft_threshold', infile, outfile, W='01:00', GB=20, n=1, conda_env='wgcna_env', run_locally=False, print_outfile=False, print_cmd=False, ow=True)

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')