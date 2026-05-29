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