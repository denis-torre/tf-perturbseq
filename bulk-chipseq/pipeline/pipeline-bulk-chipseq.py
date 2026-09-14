#################################################################
#################################################################
############### TF-PerturbSeq ChIP-Seq ################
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
r_source = 'pipeline/scripts/bulk-chipseq.R'
py_source = 'pipeline/scripts/BulkChipseq.py'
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
#import BulkChipseq as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####
blacklist = '/data1/huangfud/torred1/genome-indices/human/hg38/hg38-blacklist.v2.nochr.bed'
# FASTQ handling is in esc-differentiation pipeline

# dm6 spike-in bowtie2 index - reused from zhangn2 (world-readable). Provenance:
# /data1/huangfud/zhangn2/genome/dm6_bowtie2/ ; used only for CUT&RUN spike-in fragment counting.
dm6_index = '/data1/huangfud/zhangn2/genome/dm6_bowtie2/dm6'

# CUT&RUN samplesheet - one row per lane. Columns:
# sample_name,replicate,target,antibody,genotype,control,fastq_r1,fastq_r2
# sample_name is the short house id (no replicate); the sample directory used throughout the
# CUT&RUN branch is '{sample_name}_{replicate}'. control names the matched IgG sample (same
# format) or 'none' for the IgG rows themselves. The os.path.exists guard is required - an
# unconditional read_csv at import time would break every target when the sheet is absent.
cutrun_samplesheet_file = 'data/bulk-chipseq/rawdata/cutrun/samplesheet.csv'
cutrun_samplesheet = pd.read_csv(cutrun_samplesheet_file) if os.path.exists(cutrun_samplesheet_file) else pd.DataFrame()

'''
rm /home/torred1/pipelines/tf-perturbseq/0data/bulk-chipseq/s02-alignment.dir/*/*/*_markdup_filtered.bam
rm /home/torred1/pipelines/tf-perturbseq/0data/bulk-chipseq/s02-alignment.dir/*/*/*_library_complexity.txt
'''

#######################################################
#######################################################
########## S1. 
#######################################################
#######################################################

#############################################
########## 1. Bowtie2 - single-end (qing, kihyun)
#############################################

@transform(('/home/torred1/pipelines/esc-differentiation/data/s08-chipseq.dir/04-trimmed/kihyun/*/*.fq.gz', '/home/torred1/pipelines/esc-differentiation/data/s08-chipseq.dir/04-trimmed/qing/*/*.fq.gz'),
		   regex(r'.*/04-trimmed/(.*)/(.*)/.*.fq.gz'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/bowtie2/Homo_sapiens.GRCh38.dna_sm.primary_assembly.1.bt2'),
		   r'data/bulk-chipseq/s02-alignment.dir/\1/\2/\2.bam')

def runBowtie(infiles, outfile):

	# Infiles
	fastq = infiles[0]
	bt2_index = infiles[1].replace('.1.bt2', '')
	outname = outfile.replace('.bam', '')
	sample_name = os.path.basename(os.path.dirname(outfile))

	# Command
	cmd_str = '''bowtie2 -x {bt2_index} -U {fastq} -q --very-sensitive --no-unal -p 40 \
		--rg-id {sample_name} --rg SM:{sample_name} --rg LB:{sample_name} --rg PL:ILLUMINA --rg PU:{sample_name} \
		| samtools view -bS --threads 40 \
		| samtools sort --threads 40 -o {outfile} && \
		samtools index -b {outfile} && \
		samtools flagstat {outfile} > {outname}.flagstat && \
		samtools idxstats {outfile} > {outname}.idxstats && \
		samtools stats {outfile} > {outname}.stats && \
		samtools view {outfile} | cut -f5 | sort | uniq -c | sort -b -k2,2n > {outname}.mapq'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='10:00', n=5, GB=50, conda_env='bowtie2_env', print_cmd=False)

#############################################
########## 2. Bowtie2 - paired-end (renhe)
#############################################

@collate('/home/torred1/pipelines/esc-differentiation/data/s08-chipseq.dir/04-trimmed/renhe/*/*.fq.gz',
		 regex(r'.*/04-trimmed/(.*)/(.*)/.*.fq.gz'),
		 add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/bowtie2/Homo_sapiens.GRCh38.dna_sm.primary_assembly.1.bt2'),
		 r'data/bulk-chipseq/s02-alignment.dir/\1/\2/\2.bam')

def runBowtiePaired(infiles, outfile):

	# Infiles
	fastq = [x[0] for x in infiles]
	bt2_index = infiles[0][1].replace('.1.bt2', '')
	outname = outfile.replace('.bam', '')
	sample_name = os.path.basename(os.path.dirname(outfile))

	# Command
	cmd_str = '''bowtie2 -x {bt2_index} -1 {fastq[0]} -2 {fastq[1]} \
		-q --very-sensitive -X 1000 --no-mixed --no-discordant --no-unal -p 40 \
		--rg-id {sample_name} --rg SM:{sample_name} --rg LB:{sample_name} --rg PL:ILLUMINA --rg PU:{sample_name} \
		| samtools view -bS --threads 40 \
		| samtools sort --threads 40 -o {outfile} && \
		samtools index -b {outfile} && \
		samtools flagstat {outfile} > {outname}.flagstat && \
		samtools idxstats {outfile} > {outname}.idxstats && \
		samtools stats {outfile} > {outname}.stats && \
		samtools view {outfile} | cut -f5 | sort | uniq -c | sort -b -k2,2n > {outname}.mapq'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='10:00', n=5, GB=50, conda_env='bowtie2_env', print_outfile=False)

# All steps from optimized_chipseq_pipeline/pipeline-chipseq-analysis.py (lines 225-328)
# Key improvements over ESC pipeline: Picard markdup, blacklist filtering,
# proper_pair filter (PE), RPGC normalization (vs CPM in ESC pipeline)

#############################################
########## . Mark Duplicates
#############################################

@transform('data/bulk-chipseq/s02-alignment.dir/*/*/*.bam',
		   suffix('.bam'),
		   '_markdup.bam')

def markDuplicates(infile, outfile):

	# Files
	metrics_file = outfile.replace('.bam', '_metrics.txt')

	# Command
	cmd_str = '''picard MarkDuplicates \
		INPUT={infile} \
		OUTPUT={outfile} \
		METRICS_FILE={metrics_file} \
		REMOVE_DUPLICATES=false \
		ASSUME_SORT_ORDER=coordinate \
		VALIDATION_STRINGENCY=LENIENT && \
		samtools index -b {outfile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=1, GB=30, conda_env='picard_env', print_cmd=False, print_outfile=False)

#############################################
########## 2. Estimate Library Complexity
#############################################

@transform('data/bulk-chipseq/s02-alignment.dir/*/*/*_markdup.bam',
		   suffix('.bam'),
		   '_library_complexity.txt')

def estimateLibraryComplexity(infile, outfile):

	# Command
	cmd_str = '''picard EstimateLibraryComplexity \
		INPUT={infile} \
		OUTPUT={outfile} \
		VALIDATION_STRINGENCY=LENIENT'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=1, GB=30, conda_env='picard_env', print_cmd=False, print_outfile=False)

#############################################
########## 3. Filter BAM - paired-end (renhe)
#############################################
# Removes unmapped, duplicate, non-properly-paired, secondary/supplementary,
# MAPQ < 30, non-canonical chromosomes, and blacklist regions.

@transform('data/bulk-chipseq/s02-alignment.dir/renhe/*/*_markdup.bam',
		   suffix('.bam'),
		   add_inputs(blacklist),
		   '_filtered.bam')

def filterBamPE(infiles, outfile):

	# Files
	outname = outfile.replace('.bam', '')

	# Command
	cmd_str = ''' sambamba view --with-header --nthreads 30 --format bam \
		--filter "not unmapped and not duplicate and proper_pair and \
		not secondary_alignment and not supplementary and \
		mapping_quality >= 30 and \
		(ref_name == '1' or ref_name == '2' or ref_name == '3' or ref_name == '4' or \
		ref_name == '5' or ref_name == '6' or ref_name == '7' or ref_name == '8' or \
		ref_name == '9' or ref_name == '10' or ref_name == '11' or ref_name == '12' or \
		ref_name == '13' or ref_name == '14' or ref_name == '15' or ref_name == '16' or \
		ref_name == '17' or ref_name == '18' or ref_name == '19' or ref_name == '20' or \
		ref_name == '21' or ref_name == '22' or ref_name == 'X' or ref_name == 'Y')" \
		{infiles[0]} | bedtools intersect -abam stdin -b {infiles[1]} -v > {outfile} && \
		samtools index -b {outfile} && \
		samtools flagstat {outfile} > {outname}.flagstat && \
		samtools idxstats {outfile} > {outname}.idxstats && \
		samtools stats {outfile} > {outname}.stats && \
		samtools view {outfile} | awk '$9>0' | cut -f9 | sort | uniq -c | sort -b -k2,2n > {outname}.fragment_lengths.txt'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=5, GB=5, conda_env='qc_env', print_outfile=False, ow=False, print_cmd=False)

#############################################
########## 4. Filter BAM - single-end (qing, kihyun)
#############################################
# Same as filterBamPE but without proper_pair (not applicable for SE reads).

@transform(('data/bulk-chipseq/s02-alignment.dir/kihyun/*/*_markdup.bam', 'data/bulk-chipseq/s02-alignment.dir/qing/*/*_markdup.bam'),
		   suffix('.bam'),
		   add_inputs(blacklist),
		   '_filtered.bam')

def filterBamSE(infiles, outfile):

	# Files
	outname = outfile.replace('.bam', '')

	# Command
	cmd_str = ''' sambamba view --with-header --nthreads 30 --format bam \
		--filter "not unmapped and not duplicate and \
		not secondary_alignment and not supplementary and \
		mapping_quality >= 30 and \
		(ref_name == '1' or ref_name == '2' or ref_name == '3' or ref_name == '4' or \
		ref_name == '5' or ref_name == '6' or ref_name == '7' or ref_name == '8' or \
		ref_name == '9' or ref_name == '10' or ref_name == '11' or ref_name == '12' or \
		ref_name == '13' or ref_name == '14' or ref_name == '15' or ref_name == '16' or \
		ref_name == '17' or ref_name == '18' or ref_name == '19' or ref_name == '20' or \
		ref_name == '21' or ref_name == '22' or ref_name == 'X' or ref_name == 'Y')" \
		{infiles[0]} | bedtools intersect -abam stdin -b {infiles[1]} -v > {outfile} && \
		samtools index -b {outfile} && \
		samtools flagstat {outfile} > {outname}.flagstat && \
		samtools idxstats {outfile} > {outname}.idxstats && \
		samtools stats {outfile} > {outname}.stats'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=5, GB=5, conda_env='qc_env', print_outfile=False, ow=False, print_cmd=False)

#############################################
########## 5. Create BigWig
#############################################

@transform('data/bulk-chipseq/s02-alignment.dir/*/*/*_markdup_filtered.bam',
		   regex(r'.*.dir/(.*?)/(.*?)/.*.bam'),
		   r'data/bulk-chipseq/s05-bigwig.dir/\1/\2.bw')

def createBigWig(infile, outfile):

	# Command
	cmd_str = """ bamCoverage --outFileFormat=bigwig --binSize=10 --skipNonCoveredRegions \
		--numberOfProcessors=48 --normalizeUsing RPGC \
		--effectiveGenomeSize 2913022398 \
		-b {infile} -o {outfile} """.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='06:00', n=8, GB=4, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S6. Peak calling
#######################################################
#######################################################
# Treatment/control comparisons from ESC pipeline (lines 2679-2803).
# MACS3 parameters from optimized pipeline (lines 381-400).

#############################################
########## 1. MACS3 - single-end (kihyun, qing)
#############################################

chip_comparisons = {
	'kihyun': [
		{'control': 'DE-Input-1', 'treatment': 'DE-FOXA2-1'},
		{'control': 'DE-Input-2', 'treatment': 'DE-FOXA2-2'},
		{'control': 'DE-Input-1', 'treatment': 'DE-GATA4-1'},
		{'control': 'DE-Input-2', 'treatment': 'DE-GATA4-2'},
		{'control': 'DE-Input-1', 'treatment': 'DE-GATA6-1'},
		{'control': 'DE-Input-2', 'treatment': 'DE-GATA6-2'},
		{'control': 'DE-Input-1', 'treatment': 'DE-H3K4me1-1'},
		{'control': 'DE-Input-2', 'treatment': 'DE-H3K4me1-2'},
		{'control': 'DE-Input-1', 'treatment': 'DE-H3K27ac-1'},
		{'control': 'DE-Input-2', 'treatment': 'DE-H3K27ac-2'}
	],
	'qing': [
		{'control': 'S31-ESC-d0-INPUT-exp1', 'treatment': 'S23-ESC-d0-SMAD2_3-exp1'},
		{'control': 'S31-ESC-d0-INPUT-exp1', 'treatment': 'S24-ESC-d0-JUN-exp1'},
		{'control': 'S31-ESC-d0-INPUT-exp1', 'treatment': 'S25-ESC-d0-BAF155-exp1'},
		{'control': 'S31-ESC-d0-INPUT-exp1', 'treatment': 'S26-ESC-d0-TEAD4-exp1'},
		{'control': 'S37-ESC-d0-INPUT-exp2', 'treatment': 'S33-ESC-d0-SMAD2_3-exp2'},
		{'control': 'S37-ESC-d0-INPUT-exp2', 'treatment': 'S34-ESC-d0-JUN-exp2'},
		{'control': 'S11-DE-d1-INPUT-exp1', 'treatment': 'S07-DE-d1-SMAD2_3-exp1'},
		{'control': 'S11-DE-d1-INPUT-exp1', 'treatment': 'S08-DE-d1-JUN-exp1'},
		{'control': 'S11-DE-d1-INPUT-exp1', 'treatment': 'S09-DE-d1-GATA6-exp1'},
		{'control': 'S11-DE-d1-INPUT-exp1', 'treatment': 'S10-DE-d1-BAF155-exp1'},
		{'control': 'S16-DE-d1-INPUT-exp1', 'treatment': 'S12-DE-d1-SMAD2_3-exp1'},
		{'control': 'S16-DE-d1-INPUT-exp1', 'treatment': 'S13-DE-d1-JUN-exp1'},
		{'control': 'S16-DE-d1-INPUT-exp1', 'treatment': 'S14-DE-d1-GATA6-exp1'},
		{'control': 'S16-DE-d1-INPUT-exp1', 'treatment': 'S15-DE-d1-BAF155-exp1'},
		{'control': 'S45-DE-d1-INPUT-exp2', 'treatment': 'S39-DE-d1-SMAD2_3-exp2'},
		{'control': 'S45-DE-d1-INPUT-exp2', 'treatment': 'S40-DE-d1-JUN-exp2'},
		{'control': 'S45-DE-d1-INPUT-exp2', 'treatment': 'S41-DE-d1-GATA6-exp2'},
		{'control': 'S05-DE-d2-input-exp1', 'treatment': 'S01-DE-d2-SMAD2_3-exp1'},
		{'control': 'S05-DE-d2-input-exp1', 'treatment': 'S02-DE-d2-JUN-exp1'},
		{'control': 'S59-DE-d2-INPUT-exp2', 'treatment': 'S53-DE-d2-SMAD2_3-exp2'},
		{'control': 'S59-DE-d2-INPUT-exp2', 'treatment': 'S54-DE-d2-JUN-exp2'},
		{'control': 'S59-DE-d2-INPUT-exp2', 'treatment': 'S55-DE-d2-GATA6-exp2'}
	]
}

def chipPeakJobs():
	for dataset, comparisons in chip_comparisons.items():
		for comparison in comparisons:
			sample_file = 'data/bulk-chipseq/s02-alignment.dir/{dataset}/{comparison[treatment]}/{comparison[treatment]}_markdup_filtered.bam'.format(**locals())
			input_file = 'data/bulk-chipseq/s02-alignment.dir/{dataset}/{comparison[control]}/{comparison[control]}_markdup_filtered.bam'.format(**locals())
			for peak_type in ['narrow', 'broad']:
				for qvalue_threshold in [0.05]:
					outfile = 'data/bulk-chipseq/s03-peaks.dir/{dataset}/{comparison[treatment]}/{comparison[treatment]}_q{qvalue_threshold}_{peak_type}/{comparison[treatment]}_q{qvalue_threshold}_{peak_type}_peaks.xls'.format(**locals())
					yield [(sample_file, input_file), outfile, qvalue_threshold, peak_type]

@files(chipPeakJobs)

def getChipPeaks(infiles, outfile, qvalue_threshold, peak_type):

	# Split
	basename = outfile[:-len('_peaks.xls')]
	peak_type_flag = ' --broad' if peak_type == 'broad' else ''

	# Command
	cmd_str = '''macs3 callpeak \
		--format BAM \
		--treatment {infiles[0]} \
		--control {infiles[1]} \
		--gsize hs \
		--qvalue {qvalue_threshold}{peak_type_flag} \
		--name {basename}
	'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='06:00', n=5, GB=50, conda_env='macs3_env', print_cmd=False, print_outfile=False)

#############################################
########## 2. MACS3 - paired-end (renhe)
#############################################

chip_comparisons_paired = {
	'renhe': [
		{'control': 'DED1-input_Batch_II', 'treatment': 'DED1-OCT4_Batch_II'},
		{'control': 'DED1-input-M_Batch_II', 'treatment': 'DED1-OCT4-M_Batch_II'},
		{'control': 'DED1-input_Batch_II', 'treatment': 'DED2-SOX17_Batch_II'},
		{'control': 'DED1-input-M_Batch_II', 'treatment': 'DED2-SOX17-M_Batch_II'}
	]
}

def chipPeakPairedJobs():
	for dataset, comparisons in chip_comparisons_paired.items():
		for comparison in comparisons:
			sample_file = 'data/bulk-chipseq/s02-alignment.dir/{dataset}/{comparison[treatment]}/{comparison[treatment]}_markdup_filtered.bam'.format(**locals())
			input_file = 'data/bulk-chipseq/s02-alignment.dir/{dataset}/{comparison[control]}/{comparison[control]}_markdup_filtered.bam'.format(**locals())
			for peak_type in ['narrow', 'broad']:
				for qvalue_threshold in [0.05]:
					outfile = 'data/bulk-chipseq/s03-peaks.dir/{dataset}/{comparison[treatment]}/{comparison[treatment]}_q{qvalue_threshold}_{peak_type}/{comparison[treatment]}_q{qvalue_threshold}_{peak_type}_peaks.xls'.format(**locals())
					yield [(sample_file, input_file), outfile, qvalue_threshold, peak_type]

@files(chipPeakPairedJobs)

def getChipPeaksPaired(infiles, outfile, qvalue_threshold, peak_type):

	# Split
	basename = outfile[:-len('_peaks.xls')]
	peak_type_flag = ' --broad' if peak_type == 'broad' else ''

	# Command
	cmd_str = '''macs3 callpeak \
		--format BAMPE \
		--treatment {infiles[0]} \
		--control {infiles[1]} \
		--gsize hs \
		--qvalue {qvalue_threshold}{peak_type_flag} \
		--name {basename}
	'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='06:00', n=5, GB=50, conda_env='macs3_env', print_cmd=False, print_outfile=False)

#######################################################
#######################################################
########## S7. FRiP
#######################################################
#######################################################

#############################################
########## 1. Calculate FRiP
#############################################

@transform(('data/bulk-chipseq/s03-peaks.dir/*/*/*/*.narrowPeak', 'data/bulk-chipseq/s03-peaks.dir/*/*/*/*.broadPeak'),
		   regex(r'(.*)/(.*)_q.*_peaks\.(narrow|broad)Peak'),
		   r'\1/\2_frip.tsv')

def calculateFRiP(infile, outfile):

	# Get BAM file from peak filename
	sample_name = os.path.basename(os.path.dirname(infile)).split('_q')[0]
	dataset = infile.split('/bulk-chipseq/s03-peaks.dir/')[1].split('/')[0]
	bam_file = glob.glob(f'data/bulk-chipseq/s02-alignment.dir/{dataset}/{sample_name}/{sample_name}_markdup_filtered.bam')[0]

	# Command
	cmd_str = '''bash -c 'TOTAL=$(samtools view -c -F 4 {bam_file}) && \
		IN_PEAKS=$(bedtools intersect -a {bam_file} -b {infile} -u -ubam | samtools view -c) && \
		echo -e "sample\\ttotal_reads\\treads_in_peaks\\tfrip" > {outfile} && \
		echo -e "{sample_name}\\t$TOTAL\\t$IN_PEAKS\\t$(echo "scale=6; $IN_PEAKS / $TOTAL" | bc)" >> {outfile}' '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='01:00', GB=10, n=1, conda_env='qc_env', print_cmd=False)

#######################################################
#######################################################
########## S8. CUT&RUN
#######################################################
#######################################################
# Port of the in-house SOX4/SOX11 CUT&RUN recipe (zhangn2 run_cutrun.sh + run_spikein.sh):
# trim_galore -> bowtie2 --local paired-end (hg38 + dm6 spike-in) -> Picard markdup ->
# sambamba/blacklist filter -> per-million-fragment + spike-in-scaled bigWigs ->
# MACS3 vs the batch IgG -> FRiP -> one R QC summary. Samplesheet-driven
# (data/bulk-chipseq/rawdata/cutrun/samplesheet.csv), one row per lane. All outputs land
# under data/bulk-chipseq/s06-cutrun.dir/ with numbered sub-stages. Sample dir = '{sample_name}_{replicate}'.

#############################################
########## 1. Link raw lane FASTQs
#############################################

def cutrunFastqJobs():
	for k, row in cutrun_samplesheet.iterrows():
		sample = '{}_{}'.format(row['sample_name'], row['replicate'])
		for read, col in (('R1', 'fastq_r1'), ('R2', 'fastq_r2')):
			src = row[col]
			lane = re.search(r'_(L\d{3})_R[12]_001\.fastq\.gz$', os.path.basename(src)).group(1)
			dst = 'data/bulk-chipseq/s06-cutrun.dir/01-fastq/{sample}/lanes/{sample}_{lane}_{read}.fastq.gz'.format(**locals())
			yield [src, dst]

@files(cutrunFastqJobs)

def linkCutrunFastq(infile, outfile):

	# Files
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = ''' mkdir -p {outdir} && ln -sf {infile} {outfile} '''.format(**locals())

	# Run
	os.system(cmd_str)

#############################################
########## 2. Merge lanes per sample
#############################################

@collate('data/bulk-chipseq/s06-cutrun.dir/01-fastq/*/lanes/*.fastq.gz',
		 regex(r'(.*)/01-fastq/(.*)/lanes/.*_(R[12])\.fastq\.gz'),
		 r'\1/01-fastq/\2/\2_\3.fastq.gz')

def mergeCutrunLanes(infiles, outfile):

	# Infiles
	infiles_str = ' '.join(sorted(infiles))

	# Command
	cmd_str = ''' cat {infiles_str} > {outfile} '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='00:30', GB=4, n=1, conda_env='qc_env', print_cmd=False, print_outfile=False)

#############################################
########## 3. Trim adapters
#############################################

@transform('data/bulk-chipseq/s06-cutrun.dir/01-fastq/*/*_R1.fastq.gz',
		   regex(r'(.*)/01-fastq/(.*)/(.*)_R1\.fastq\.gz'),
		   add_inputs(r'\1/01-fastq/\2/\3_R2.fastq.gz'),
		   r'\1/02-trimmed/\2/\3_R1_val_1.fq.gz')

def trimCutrun(infiles, outfile):

	# Files
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = '''trim_galore --paired --cores 4 --output_dir {outdir} {infiles[0]} {infiles[1]}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='12:00', GB=25, n=4, print_cmd=False, print_outfile=False)

#############################################
########## 4. Bowtie2 - hg38
#############################################
# In-house CUT&RUN flags: --local soft-clips adapters/dovetail, --maxins 700 for the longer
# CUT&RUN fragments, concordant proper pairs only.

@collate('data/bulk-chipseq/s06-cutrun.dir/02-trimmed/*/*_val_[12].fq.gz',
		 regex(r'(.*)/02-trimmed/(.*)/.*_val_[12]\.fq\.gz'),
		 add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/bowtie2/Homo_sapiens.GRCh38.dna_sm.primary_assembly.1.bt2'),
		 r'\1/03-alignment/\2/\2.raw.bam')

def alignCutrun(infiles, outfile):

	# Infiles
	fastq = sorted([x[0] for x in infiles])
	bt2_index = infiles[0][1].replace('.1.bt2', '')
	outname = outfile.replace('.bam', '')
	sample_name = os.path.basename(os.path.dirname(outfile))

	# Command
	cmd_str = '''bowtie2 -x {bt2_index} -1 {fastq[0]} -2 {fastq[1]} \
		--local --no-mixed --no-discordant --no-unal --maxins 700 -p 40 \
		--rg-id {sample_name} --rg SM:{sample_name} --rg LB:{sample_name} --rg PL:ILLUMINA --rg PU:{sample_name} \
		2> {outname}.bowtie2.log \
		| samtools view -bS --threads 40 \
		| samtools sort --threads 40 -o {outfile} && \
		samtools index -b {outfile} && \
		samtools flagstat {outfile} > {outname}.flagstat && \
		samtools idxstats {outfile} > {outname}.idxstats && \
		samtools stats {outfile} > {outname}.stats'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='10:00', n=5, GB=50, conda_env='bowtie2_env', print_cmd=False, print_outfile=False)

#############################################
########## 5. Bowtie2 - dm6 spike-in
#############################################

@collate('data/bulk-chipseq/s06-cutrun.dir/02-trimmed/*/*_val_[12].fq.gz',
		 regex(r'(.*)/02-trimmed/(.*)/.*_val_[12]\.fq\.gz'),
		 add_inputs(dm6_index),
		 r'\1/04-spikein/\2/\2.dm6.raw.bam')

def alignCutrunSpikein(infiles, outfile):

	# Infiles
	fastq = sorted([x[0] for x in infiles])
	bt2_index = infiles[0][1]
	outname = outfile.replace('.bam', '')
	sample_name = os.path.basename(os.path.dirname(outfile))

	# Command
	cmd_str = '''bowtie2 -x {bt2_index} -1 {fastq[0]} -2 {fastq[1]} \
		--local --no-mixed --no-discordant --no-unal --maxins 700 -p 40 \
		--rg-id {sample_name} --rg SM:{sample_name} --rg LB:{sample_name} --rg PL:ILLUMINA --rg PU:{sample_name} \
		2> {outname}.bowtie2.log \
		| samtools view -bS --threads 40 \
		| samtools sort --threads 40 -o {outfile} && \
		samtools index -b {outfile} && \
		samtools flagstat {outfile} > {outname}.flagstat'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='08:00', n=5, GB=40, conda_env='bowtie2_env', print_cmd=False, print_outfile=False)

#############################################
########## 6. Mark Duplicates
#############################################

@transform('data/bulk-chipseq/s06-cutrun.dir/03-alignment/*/*.raw.bam',
		   suffix('.raw.bam'),
		   '.markdup.bam')

def markCutrunDuplicates(infile, outfile):

	# Files
	metrics_file = outfile.replace('.bam', '_metrics.txt')

	# Command
	cmd_str = '''picard MarkDuplicates \
		INPUT={infile} \
		OUTPUT={outfile} \
		METRICS_FILE={metrics_file} \
		REMOVE_DUPLICATES=false \
		ASSUME_SORT_ORDER=coordinate \
		VALIDATION_STRINGENCY=LENIENT && \
		samtools index -b {outfile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=1, GB=30, conda_env='picard_env', print_cmd=False, print_outfile=False)

#############################################
########## 7. Filter BAM - hg38
#############################################
# Reuses the filterBamPE predicate verbatim (canonical seqnames replace the in-house
# chrM/chrEBV/chrUn_ drop) and adds ENCODE blacklist removal. n_frag (one count per
# proper-pair fragment) is written to a sidecar the bigWig scale factor reads at runtime -
# taken here because -f 66 does not exclude duplicates and this BAM is dedup'd.

@transform('data/bulk-chipseq/s06-cutrun.dir/03-alignment/*/*.markdup.bam',
		   suffix('.markdup.bam'),
		   add_inputs(blacklist),
		   '.filtered.bam')

def filterCutrunBam(infiles, outfile):

	# Files
	outname = outfile.replace('.bam', '')
	sample_name = os.path.basename(os.path.dirname(outfile))
	frag_count = os.path.join(os.path.dirname(outfile), sample_name + '.frag_count.txt')

	# Command
	cmd_str = ''' sambamba view --with-header --nthreads 30 --format bam \
		--filter "not unmapped and not duplicate and proper_pair and \
		not secondary_alignment and not supplementary and \
		mapping_quality >= 30 and \
		(ref_name == '1' or ref_name == '2' or ref_name == '3' or ref_name == '4' or \
		ref_name == '5' or ref_name == '6' or ref_name == '7' or ref_name == '8' or \
		ref_name == '9' or ref_name == '10' or ref_name == '11' or ref_name == '12' or \
		ref_name == '13' or ref_name == '14' or ref_name == '15' or ref_name == '16' or \
		ref_name == '17' or ref_name == '18' or ref_name == '19' or ref_name == '20' or \
		ref_name == '21' or ref_name == '22' or ref_name == 'X' or ref_name == 'Y')" \
		{infiles[0]} | bedtools intersect -abam stdin -b {infiles[1]} -v > {outfile} && \
		samtools index -b {outfile} && \
		samtools flagstat {outfile} > {outname}.flagstat && \
		samtools idxstats {outfile} > {outname}.idxstats && \
		samtools stats {outfile} > {outname}.stats && \
		samtools view {outfile} | awk '$9>0' | cut -f9 | sort | uniq -c | sort -b -k2,2n > {outname}.fragment_lengths.txt && \
		samtools view -c -f 66 {outfile} > {frag_count}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=5, GB=5, conda_env='qc_env', print_outfile=False, ow=False, print_cmd=False)

#############################################
########## 8. Filter BAM - dm6 spike-in
#############################################
# No canonical-chromosome filter and no blacklist for dm6 - the dedup'd fragment count is
# the only thing needed (spike-in scale = 10000 / n_dm6, matching run_spikein.sh's NORM_CONST).

@transform('data/bulk-chipseq/s06-cutrun.dir/04-spikein/*/*.dm6.raw.bam',
		   suffix('.dm6.raw.bam'),
		   '.dm6.filtered.bam')

def filterCutrunSpikeinBam(infile, outfile):

	# Files
	sample_name = os.path.basename(os.path.dirname(outfile))
	frag_count = os.path.join(os.path.dirname(outfile), sample_name + '.dm6.frag_count.txt')
	tmp_bam = outfile.replace('.bam', '.mapq30.bam')

	# Command
	cmd_str = ''' sambamba view --with-header --nthreads 20 --format bam \
		--filter "not unmapped and proper_pair and mapping_quality >= 30" \
		-o {tmp_bam} {infile} && \
		sambamba markdup -r -t 20 {tmp_bam} {outfile} && \
		rm -f {tmp_bam} {tmp_bam}.bai && \
		samtools index -b {outfile} && \
		samtools view -c -f 66 {outfile} > {frag_count}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='02:00', n=5, GB=10, conda_env='qc_env', print_cmd=False, print_outfile=False)

#############################################
########## 9. BigWig - per-million-fragment
#############################################

@transform('data/bulk-chipseq/s06-cutrun.dir/03-alignment/*/*.filtered.bam',
		   regex(r'(.*)/03-alignment/(.*)/(.*)\.filtered\.bam'),
		   r'\1/05-bigwig/\2/\3.cpm.bw')

def makeCutrunBigwig(infile, outfile):

	# Files
	sample_name = os.path.basename(os.path.dirname(infile))
	frag_count = os.path.join(os.path.dirname(infile), sample_name + '.frag_count.txt')

	# Command
	cmd_str = ''' bash -c 'n=$(cat {frag_count}) && scale=$(awk "BEGIN {{ print 1000000 / $n }}") && \
		bamCoverage --outFileFormat=bigwig --binSize=10 --skipNonCoveredRegions \
		--numberOfProcessors=48 --scaleFactor $scale --extendReads \
		-b {infile} -o {outfile}' '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='06:00', n=8, GB=4, print_cmd=False, print_outfile=False)

#############################################
########## 10. BigWig - dm6 spike-in scaled
#############################################

@transform('data/bulk-chipseq/s06-cutrun.dir/03-alignment/*/*.filtered.bam',
		   regex(r'(.*)/03-alignment/(.*)/(.*)\.filtered\.bam'),
		   r'\1/05-bigwig/\2/\3.spikein.bw')

def makeCutrunSpikeinBigwig(infile, outfile):

	# Files
	sample_name = os.path.basename(os.path.dirname(infile))
	dm6_count = os.path.join(os.path.dirname(infile).replace('/03-alignment/', '/04-spikein/'), sample_name + '.dm6.frag_count.txt')

	# Command
	cmd_str = ''' bash -c 'n=$(cat {dm6_count}) && \
		if [ "$n" -eq 0 ]; then echo "0 dm6 spike-in fragments - spike-in track skipped" > {outfile}; \
		else scale=$(awk "BEGIN {{ print 10000 / $n }}") && \
		bamCoverage --outFileFormat=bigwig --binSize=10 --skipNonCoveredRegions \
		--numberOfProcessors=48 --scaleFactor $scale --extendReads \
		-b {infile} -o {outfile}; fi' '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='06:00', n=8, GB=4, print_cmd=False, print_outfile=False)

#############################################
########## 11. MACS3 peak calling
#############################################
# In-house flags: --format BAMPE --call-summits --keep-dup all -g hs vs the batch IgG.
# H3K4me3 (a broad promoter mark) is called with --broad instead of --call-summits.

def cutrunPeakJobs():
	if len(cutrun_samplesheet) == 0:
		return
	sample_cols = ['sample_name', 'replicate', 'target', 'control']
	for k, row in cutrun_samplesheet[sample_cols].drop_duplicates().iterrows():
		if str(row['control']).strip().lower() in ('none', 'nan', ''):
			continue
		sample = '{}_{}'.format(row['sample_name'], row['replicate'])
		control = row['control']
		target = row['target']
		peak_label = 'broad' if target == 'H3K4me3' else 'narrow'
		treatment_bam = 'data/bulk-chipseq/s06-cutrun.dir/03-alignment/{sample}/{sample}.filtered.bam'.format(**locals())
		control_bam = 'data/bulk-chipseq/s06-cutrun.dir/03-alignment/{control}/{control}.filtered.bam'.format(**locals())
		outfile = 'data/bulk-chipseq/s06-cutrun.dir/06-peaks/{sample}/{sample}_{peak_label}_peaks.xls'.format(**locals())
		yield [(treatment_bam, control_bam), outfile, target]

@files(cutrunPeakJobs)

def getCutrunPeaks(infiles, outfile, target):

	# Split
	basename = outfile[:-len('_peaks.xls')]
	peak_type_flag = ' --broad' if target == 'H3K4me3' else ' --call-summits'

	# Command
	cmd_str = '''macs3 callpeak \
		--format BAMPE \
		--treatment {infiles[0]} \
		--control {infiles[1]} \
		--gsize hs \
		--keep-dup all{peak_type_flag} \
		--name {basename}
	'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='06:00', n=5, GB=50, conda_env='macs3_env', print_cmd=False, print_outfile=False)

#############################################
########## 12. Calculate FRiP
#############################################

@transform(('data/bulk-chipseq/s06-cutrun.dir/06-peaks/*/*_peaks.narrowPeak', 'data/bulk-chipseq/s06-cutrun.dir/06-peaks/*/*_peaks.broadPeak'),
		   regex(r'(.*)/06-peaks/(.*)/(.*)_peaks\.(narrow|broad)Peak'),
		   r'\1/06-peaks/\2/\3_frip.tsv')

def calculateCutrunFrip(infile, outfile):

	# Files
	sample_name = os.path.basename(os.path.dirname(infile))
	bam_file = 'data/bulk-chipseq/s06-cutrun.dir/03-alignment/{sample_name}/{sample_name}.filtered.bam'.format(**locals())

	# Command
	cmd_str = '''bash -c 'TOTAL=$(samtools view -c -F 4 {bam_file}) && \
		IN_PEAKS=$(bedtools intersect -a {bam_file} -b {infile} -u -ubam | samtools view -c) && \
		echo -e "sample\\ttotal_reads\\treads_in_peaks\\tfrip" > {outfile} && \
		echo -e "{sample_name}\\t$TOTAL\\t$IN_PEAKS\\t$(echo "scale=6; $IN_PEAKS / $TOTAL" | bc)" >> {outfile}' '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='01:00', GB=10, n=1, conda_env='qc_env', print_cmd=False, print_outfile=False)

#############################################
########## 13. QC summary
#############################################

def cutrunQcJobs():
	root = 'data/bulk-chipseq/s06-cutrun.dir'
	sidecars = sorted(
		glob.glob(root + '/03-alignment/*/*.raw.flagstat') +
		glob.glob(root + '/03-alignment/*/*.filtered.flagstat') +
		glob.glob(root + '/03-alignment/*/*.markdup_metrics.txt') +
		glob.glob(root + '/03-alignment/*/*.frag_count.txt') +
		glob.glob(root + '/03-alignment/*/*.filtered.fragment_lengths.txt') +
		glob.glob(root + '/04-spikein/*/*.dm6.frag_count.txt') +
		glob.glob(root + '/06-peaks/*/*_peaks.narrowPeak') +
		glob.glob(root + '/06-peaks/*/*_peaks.broadPeak') +
		glob.glob(root + '/06-peaks/*/*_frip.tsv')
	)
	if len(sidecars) == 0:
		return
	yield [sidecars + [cutrun_samplesheet_file], root + '/07-qc/SOX_CutRun-qc_summary.tsv']

@files(cutrunQcJobs)

def summarizeCutrunQc(infiles, outfile):

	# Run
	run_r_job('summarize_cutrun_qc', infiles, outfile, W='00:30', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False, ow=True)

#############################################
########## 14. FastQC - raw (merged, pre-trim)
#############################################

@transform('data/bulk-chipseq/s06-cutrun.dir/01-fastq/*/*_R[12].fastq.gz',
		   regex(r'(.*)/01-fastq/(.*)/(.*)\.fastq\.gz'),
		   r'\1/08-fastqc/raw/\2/\3_fastqc.html')

def fastqcCutrunRaw(infile, outfile):

	# Command
	cmd_str = '''fastqc --outdir=$(dirname {outfile}) {infile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='02:00', GB=15, n=1, print_cmd=False, print_outfile=False)

#############################################
########## 15. FastQC - trimmed
#############################################

@transform('data/bulk-chipseq/s06-cutrun.dir/02-trimmed/*/*_val_[12].fq.gz',
		   regex(r'(.*)/02-trimmed/(.*)/(.*)\.fq\.gz'),
		   r'\1/08-fastqc/trimmed/\2/\3_fastqc.html')

def fastqcCutrunTrimmed(infile, outfile):

	# Command
	cmd_str = '''fastqc --outdir=$(dirname {outfile}) {infile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='02:00', GB=15, n=1, print_cmd=False, print_outfile=False)

#############################################
########## 16. MultiQC
#############################################
# One report over the whole branch. Explicit sub-stage list (not a recursive scan of
# s06-cutrun.dir) so the Slurm logs/ dirs and 09-multiqc's own output are never parsed.
# --force because ow=True re-runs and multiqc will not overwrite otherwise.

def cutrunMultiqcJobs():
	root = 'data/bulk-chipseq/s06-cutrun.dir'
	scan_dirs = [root + '/' + d for d in ('08-fastqc', '02-trimmed', '03-alignment', '04-spikein', '06-peaks')]
	yield [scan_dirs, root + '/09-multiqc/SOX_CutRun.html']

@files(cutrunMultiqcJobs)

def runMultiqcCutrun(infiles, outfile):

	# Command
	scan_str = ' '.join(infiles)
	cmd_str = '''multiqc --force -n SOX_CutRun --outdir $(dirname {outfile}) {scan_str}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='00:20', GB=5, n=1, ow=True, print_cmd=False, print_outfile=False)


##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')