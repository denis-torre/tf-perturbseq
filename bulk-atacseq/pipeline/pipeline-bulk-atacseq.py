#################################################################
#################################################################
############### TF-PerturbSeq - bulk ATAC-Seq analysis ################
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
r_source = 'pipeline/scripts/bulk-atacseq.R'
py_source = 'pipeline/scripts/BulkAtacseq.py'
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
#import BulkAtacseq as P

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
########## S1. 
#######################################################
#######################################################

#############################################
########## 1. SRA
#############################################

@subdivide('/home/torred1/pipelines/tf-perturbseq/bulk-atacseq/data/bulk-atacseq/rawdata/PRJNA880827-atacseq.csv',
		   regex(r'(.*)/(.*)-atacseq.csv'),
		   r'\1/\2/*/*.fastq.gz',
		   r'\1/\2/{run}/*.fastq.gz')

def downloadFASTQ(infile, outfiles, outfileRoot):

	# Read metadata file
	metadata_dataframe = pd.read_csv(infile, comment='#')

	# Loop
	for index, rowData in metadata_dataframe.iterrows():

		# Get platform
		run = rowData['Run']

		# Get outdir
		outfile_pattern = outfileRoot.format(**locals(), **rowData)
		outdir = os.path.dirname(outfile_pattern)

		# Run
		if len(glob.glob(outfile_pattern)) == 0:
			
			# Create directory
			if not os.path.exists(outdir):
				os.makedirs(outdir)

			# Download
			cmd_str = 'prefetch {run} && fasterq-dump --threads 6 --progress --split-files {run} && gzip {run}*.fastq'.format(**locals())

			# Run
			run_job(cmd_str, outfile_pattern, W='6:00', GB=10, n=1, print_outfile=False, workdir = outdir)

#############################################
########## 2. Rename
#############################################

@subdivide('/home/torred1/pipelines/tf-perturbseq/bulk-atacseq/data/bulk-atacseq/rawdata/PRJNA880827/*/*.fastq.gz',
		   regex(r'(.*)/rawdata/.*.fastq.gz'),
		   add_inputs(r'/home/torred1/pipelines/tf-perturbseq/bulk-atacseq/data/bulk-atacseq/rawdata/sample_names.csv'),
		   r'\1/s01-fastq.dir/raw/*.fastq.gz',
		   r'\1/s01-fastq.dir/raw/{sample_name}_{R_value}.fastq.gz')
		#    r'\1/\2/renamed/{sample_name}_{R_value}.fastq.gz')

def renameFastq(infiles, outfiles, outfileRoot):

	# Get sample string
	sample_string = os.path.basename(infiles[0]).replace('.fastq.gz', '').replace('_1', '').replace('_2', '')

	# Get R1/R2
	R_value = 'R'+os.path.basename(infiles[0]).replace('.fastq.gz', '')[-1]

	# Read sample names
	sample_names = pd.read_csv(infiles[1], index_col=0)['sample_name'].to_dict()

	# Get sample name
	sample_name = sample_names[sample_string]

	# Get outfile name
	outfile = outfileRoot.format(**locals())

	# If outdir doesn't exist, make it
	outdir = os.path.dirname(outfile)
	if not os.path.exists(outdir):
		os.makedirs(outdir)

	# Link
	cmd_str = '''ln -s {infiles[0]} {outfile}'''.format(**locals())

	# Run
	os.system(cmd_str)

# find /home/torred1/pipelines/tf-perturbseq/bulk-atacseq/data/bulk-atacseq/rawdata/PRJNA880827 -name "*.sra" | xargs rm

#############################################
########## 2. Trim reads
#############################################

@subdivide('data/bulk-atacseq/s01-fastq.dir/raw/*.fastq.gz',
		   regex(r'(.*)/raw/(.*)_R1.fastq.gz'),
		   add_inputs(r'\1/raw/\2_R2.fastq.gz'),
		   r'\1/trimmed/\2_trimmed.fastq.gz')

def trimAdapters(infiles, outfile):

	# Get directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = '''trim_galore --paired --output_dir {outdir} {infiles[0]} {infiles[1]}'''.format(**locals())

	# Run
	# if len(outfiles) == 0:
	run_job(cmd_str, outfile, conda_env='qc_env', W='06:00', GB=25, n=2, print_cmd=False)

#############################################
########## 3. FASTQC
#############################################

@transform('data/bulk-atacseq/s01-fastq.dir/*/*.gz',
		   regex(r'.*.dir/(.*?)/(.*).f.*q.gz'),
		   r'data/bulk-atacseq/s02-qc.dir/fastqc/\1/\2_fastqc.html')

def runFastQC(infile, outfile):

	# Command
	cmd_str = '''fastqc --outdir=$(dirname {outfile}) {infile}'''.format(**locals())
	
	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='00:10', GB=12, n=1, print_cmd=False)

#############################################
########## 4. MultiQC
#############################################

def qcJobs():
	qc_files = (
		('data/bulk-atacseq/s02-qc.dir/fastqc/raw', 'data/bulk-atacseq/s02-qc.dir/multiqc/01-raw_fastq/multiqc_report.html'),
		('data/bulk-atacseq/s02-qc.dir/fastqc/trimmed', 'data/bulk-atacseq/s02-qc.dir/multiqc/02-trimmed_fastq/multiqc_report.html'),
	)
	for infile, outfile in qc_files:
		yield (infile, outfile)

@files(qcJobs)

def runMultiQC(infile, outfile):

	# Command
	cmd_str = 'multiqc --ignore logs --outdir $(dirname {outfile}) {infile}'.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W="00:20", GB=5, n=1, print_cmd=False, run_locally=False)

#######################################################
#######################################################
########## S3. Alignment
#######################################################
#######################################################

#############################################
########## 1. Bowtie
#############################################

@collate('data/bulk-atacseq/s01-fastq.dir/trimmed/*.fq.gz',
 		 regex(r'(.*)/s01-fastq.dir/trimmed/(.*)_R.*.fq.gz'),
		 add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/bowtie2/Homo_sapiens.GRCh38.dna_sm.primary_assembly.1.bt2'),
		 r'\1/s03-alignment.dir/\2/\2.bam')

def runBowtie(infiles, outfile):

	# Infiles
	fastq = [x[0] for x in infiles]
	bowtie_index = infiles[0][1].replace('.1.bt2', '')
	outname = outfile.replace('.bam', '')

	# Get sample name for read group
	sample_name = os.path.basename(outfile).replace('.bam', '')

	# Command
	cmd_str = ''' bowtie2 -x {bowtie_index} -1 {fastq[0]} -2 {fastq[1]} -q --very-sensitive -X 1000 --no-mixed --no-discordant --no-unal -p 40 --rg-id {sample_name} --rg SM:{sample_name} --rg PL:ILLUMINA --rg LB:{sample_name} | samtools view -bS --threads 40 | samtools sort --threads 40 -o {outfile} '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='12:00', n=20, GB=50, conda_env='bowtie2_env', print_cmd=False)#, stdout=outfile.replace('.bam', '.log'), stderr=outfile.replace('.bam', '.err'), print_cmd=False, ow=False)

#############################################
########## 2. Mark duplicates
#############################################

@transform(runBowtie,
		   suffix('.bam'),
		   '_markdup.bam')

def markDuplicates(infile, outfile):

	# Get metrics file
	metrics_file = outfile.replace('.bam', '_metrics.txt')

	# Command
	cmd_str = ''' picard MarkDuplicates \
		INPUT={infile} \
		OUTPUT={outfile} \
		METRICS_FILE={metrics_file} \
		REMOVE_DUPLICATES=false \
		ASSUME_SORTED=true \
		VALIDATION_STRINGENCY=LENIENT \
		CREATE_INDEX=true '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=4, GB=30, conda_env='picard_env', print_cmd=False)

#############################################
########## 3. Estimate library complexity
#############################################

@transform(runBowtie,
		   suffix('.bam'),
		   '_library_complexity.txt')

def estimateLibraryComplexity(infile, outfile):

	# Command
	cmd_str = ''' picard EstimateLibraryComplexity \
		INPUT={infile} \
		OUTPUT={outfile} \
		VALIDATION_STRINGENCY=LENIENT '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='01:00', n=1, GB=20, conda_env='picard_env', print_cmd=False)

#############################################
########## 4. Mitochondrial read stats
#############################################

@transform(runBowtie,
		   suffix('.bam'),
		   '_mito_stats.txt')

def getMitochondrialStats(infile, outfile):

	# Command
	cmd_str = ''' samtools index {infile} && \
		samtools idxstats {infile} | awk 'BEGIN{{OFS="\t"}} {{total+=$3}} $1=="MT"{{mt=$3}} END{{print "total_reads",total; print "mt_reads",mt; print "mt_pct",mt/total*100}}' > {outfile} '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='00:30', n=1, GB=10, conda_env='qc_env', print_cmd=False)

#############################################
########## 5. Filter
#############################################

@transform(markDuplicates,
		   suffix('_markdup.bam'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/hg38-blacklist.v2.nochr.bed'),
		   '_filtered.bam')

def filterBam(infiles, outfile):

	# Files
	outname = outfile.replace('.bam', '')

	# Command
	cmd_str = ''' sambamba view --with-header --nthreads 30 --format bam --filter "not unmapped and not duplicate and proper_pair and not secondary_alignment and not supplementary and mapping_quality >= 30 and (ref_name == '1' or ref_name == '2' or ref_name == '3' or ref_name == '4' or ref_name == '5' or ref_name == '6' or ref_name == '7' or ref_name == '8' or ref_name == '9' or ref_name == '10' or ref_name == '11' or ref_name == '12' or ref_name == '13' or ref_name == '14' or ref_name == '15' or ref_name == '16' or ref_name == '17' or ref_name == '18' or ref_name == '19' or ref_name == '20' or ref_name == '21' or ref_name == '22' or ref_name == 'X' or ref_name == 'Y')" {infiles[0]} | bedtools intersect -abam stdin -b {infiles[1]} -v > {outfile} && \
		samtools index -b {outfile} && samtools flagstat {outfile} > {outname}.flagstat && samtools idxstats {outfile} > {outname}.idxstats && samtools stats {outfile} > {outname}.stats && samtools view {outfile} | awk '$9>0' | cut -f9 | sort | uniq -c | sort -b -k2,2n | sed -e 's/^[ \\t]*//' > {outname}.fragment_lengths.txt'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='03:00', n=5, GB=5, conda_env='qc_env', print_outfile=False, ow=False, print_cmd=False)#, stdout=outfile.replace('.bam', '.log'), stderr=outfile.replace('.bam', '.err'), print_outfile=False)

#############################################
########## 6. Create BigWig
#############################################

@transform(filterBam,
		   regex(r'(.*).bam'),
		   r'\1.bw')

def createBigWig(infile, outfile):

	# Command
	cmd_str = """ bamCoverage --outFileFormat=bigwig --binSize=10 --skipNonCoveredRegions --numberOfProcessors=48 --normalizeUsing RPGC --effectiveGenomeSize 2913022398 -b {infile} -o {outfile} """.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='06:00', n=8, GB=4, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S8. BigWig merging
#######################################################
#######################################################

#############################################
########## 1. Merge replicate BigWigs
#############################################

@collate(createBigWig,
		 regex(r'.*/(.*)_./.*.bw'),
		 r'data/bulk-atacseq/s08-bigwig.dir/\1/\1-merged.bw')

def mergeBigWig(infiles, outfile):

	# Get infiles string
	infiles_str = ' '.join(infiles)

	# Command
	cmd_str = """ bigwigAverage -b {infiles_str} -o {outfile} --numberOfProcessors 8 """.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='deeptools_env', W='01:00', n=4, GB=30, print_outfile=False, print_cmd=False)

#############################################
########## 7. Collect insert size metrics
#############################################

@transform(filterBam,
		   regex(r'(.*)_filtered.bam'),
		   r'\1_insert_size_metrics.txt')

def collectInsertSizeMetrics(infile, outfile):

	# Get histogram file
	histogram_file = outfile.replace('.txt', '_histogram.pdf')

	# Command
	cmd_str = ''' picard CollectInsertSizeMetrics \
		INPUT={infile} \
		OUTPUT={outfile} \
		HISTOGRAM_FILE={histogram_file} \
		VALIDATION_STRINGENCY=LENIENT '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='00:30', n=1, GB=10, conda_env='picard_env', print_cmd=False)

#############################################
########## 8. TSS enrichment
#############################################

@transform(filterBam,
		   regex(r'(.*)/s03-alignment.dir/(.*)/.*_filtered.bam'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112.gtf'),
		   r'\1/s03-alignment.dir/\2/\2_tss_enrichment.png')

def calculateTSSEnrichment(infiles, outfile):

	# Get intermediate matrix file
	matrix_file = outfile.replace('.png', '_matrix.gz')

	# Build TSS BED from GTF
	tss_bed = outfile.replace('.png', '_tss.bed')

	# Get bigWig path
	bigwig_file = infiles[0].replace('.bam', '.bw')

	# Command
	cmd_str = ''' awk '$3=="gene"' {infiles[1]} | awk 'BEGIN{{OFS="\\t"}} {{if($7=="+") print $1,$4-1,$4,$14,$6,$7; else print $1,$5-1,$5,$14,$6,$7}}' | sed 's/[";" ]//g' | sort -k1,1 -k2,2n | uniq > {tss_bed} && \
		computeMatrix reference-point --referencePoint TSS -b 2000 -a 2000 -R {tss_bed} -S {bigwig_file} --skipZeros -o {matrix_file} --numberOfProcessors 8 && \
		plotProfile -m {matrix_file} -o {outfile} --plotTitle "TSS Enrichment" --perGroup '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='01:00', n=4, GB=20, conda_env='deeptools_env', print_cmd=False)

#############################################
########## 9. Alignment MultiQC
#############################################

@follows(markDuplicates, estimateLibraryComplexity, filterBam, getMitochondrialStats, collectInsertSizeMetrics)
@files('data/bulk-atacseq/s03-alignment.dir',
	   'data/bulk-atacseq/s03-alignment.dir/multiqc_report.html')

def runAlignmentMultiQC(infile, outfile):

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = 'multiqc --force --outdir {outdir} {infile}'.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='00:20', GB=5, n=1, print_cmd=False)

#######################################################
#######################################################
########## S4. Peaks
#######################################################
#######################################################

#############################################
########## 1. Sort BAM by QNAME (for Genrich)
#############################################

@transform('data/bulk-atacseq/s03-alignment.dir/*/*_filtered.bam',
		   suffix('.bam'),
		   '_nsorted.bam')

def sortBAM(infile, outfile):

	# Command
	cmd_str = ''' samtools sort -n --threads 30 -o {outfile} {infile}'''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='02:00', n=10, GB=50, print_outfile=False)#, stderr=outfile.replace('.bam', '.err'), stdout=outfile.replace('.bam', '.log'))

# rm data/bulk-atacseq/s03-alignment.dir/*/*_nsorted.bam

#############################################
########## 2. Genrich
#############################################

@collate('data/bulk-atacseq/s03-alignment.dir/*/*_filtered_nsorted.bam',
		  regex(r'(.*)/s03-alignment.dir/(.*)_./.*_filtered_nsorted.bam'),
		  r'\1/s04-peaks.dir/genrich/q_0.01/\2/\2-genrich.narrowPeak')

def runGenrich(infiles, outfile):

	# Infiles
	bam_str = ','.join(infiles)
	basename = outfile.replace('.narrowPeak', '')
	qvalue = outfile.split('/')[-3].split('_')[1]

	# Command
	cmd_str = ''' Genrich -t {bam_str} -o {outfile} -j -v -q {qvalue} '''.format(**locals())
 
	# Run
	run_job(cmd_str, outfile, conda_env='genrich_env', W='03:00', n=10, GB=50, print_cmd=False)

#############################################
########## 3. Consensus peaks
#############################################

@collate('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/*/*-genrich.narrowPeak',
		 regex(r'(.*genrich)/(.*?)/.*.narrowPeak'),
		 r'\1/\2/ESC_DE-genrich_\2-consensus_peaks.bed')

def getConsensusPeaks(infiles, outfile):

	# Split files
	peak_files = [x[0] for x in infiles]

	# Run
	run_r_job('get_consensus_peaks', infiles, outfile, W='01:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 4. Run featureCounts
#############################################

@transform('data/bulk-atacseq/s03-alignment.dir/*/*_filtered.bam',
		   regex(r'(.*)/s03-alignment.dir/(.*)/.*_filtered.bam'),
		   add_inputs('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.saf'),
		   r'\1/s03-alignment.dir/\2/\2_peak_counts.txt')

def runFeatureCounts(infiles, outfile):

	# Command
	cmd_str = ''' featureCounts -F SAF -p -B -C -T 8 -o {outfile} -a {infiles[1]} {infiles[0]} '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='subread_env', W='00:10', GB=30, n=10, print_outfile=False, print_cmd=False)

#############################################
########## 5. Calculate FRiP
#############################################

@transform(runFeatureCounts,
		   suffix('_peak_counts.txt'),
		   '_frip.txt')

def calculateFRiP(infile, outfile):

	# Parse featureCounts summary
	summary_file = infile + '.summary'

	# Command
	cmd_str = ''' awk -F'\\t' 'NR>1 {{status=$1; count=$2; total+=count; if(status=="Assigned") assigned=count}} END {{printf "assigned_reads\\t%d\\ntotal_reads\\t%d\\nfrip\\t%.4f\\n", assigned, total, assigned/total}}' {summary_file} > {outfile} '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='00:05', n=1, GB=1, conda_env='qc_env', print_cmd=False)

#############################################
########## 6. Create count matrix
#############################################

@collate(runFeatureCounts,
		 regex(r'(.*)/s03-alignment.dir/.*/.*_peak_counts.txt'),
		 r'\1/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-count_matrix.rda')

def createCountMatrix(infiles, outfile):
	
	# Run
	run_r_job('create_count_matrix', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 7. Annotate consensus peaks
#############################################

@transform('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed',
		   regex(r'(.*).bed'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112.gtf'),
		   r'\1_annotated.tsv')

def annotateConsensusPeaks(infiles, outfile):

	# Run
	run_r_job('annotate_consensus_peaks', infiles, outfile, W='00:30', GB=20, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#############################################
########## 8. Get peak-gene links
#############################################
# Link a peak to a gene if 1) it's within proximity of a gene promoter, or 2) it overlaps with a linked enhancer (see code for details)

@transform('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed', 
		   suffix('.bed'),
		   add_inputs('/home/torred1/pipelines/esc-differentiation/data/s13-promoters.dir/Homo_sapiens.GRCh38.112-merged_promoters.tsv', '/home/torred1/pipelines/tf-perturbseq-model/data/s01-processed_data.dir/multiome/egnexus-multiome_ranges.bed'),
	       '-peak_to_gene_links.tsv')

def getPeakGeneLinks(infiles, outfile):

	# Run
	run_r_job('get_peak_gene_links', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S5. TOBIAS
#######################################################
#######################################################

############################################
######### 1. Merge replicates
############################################

@collate('data/bulk-atacseq/s03-alignment.dir/*/*_filtered.bam',
		 regex(r'.*/(.*)_./.*.bam'),
		 r'data/bulk-atacseq/s05-tobias.dir/01-merged_bam/\1/\1-merged.bam')

def mergeBam(infiles, outfile):

	# Get infiles str
	infiles_str = ' '.join(infiles)

	# Command
	cmd_str = ''' samtools merge -o {outfile} {infiles_str} && samtools index {outfile} '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='qc_env', W='01:00', GB=30, n=1, print_outfile=False, print_cmd=False)

#############################################
########## 2. Correct
#############################################

@transform('data/bulk-atacseq/s05-tobias.dir/01-merged_bam/*/*-merged.bam',
		   regex(r'.*/(.*)-merged.bam'),
		   add_inputs('/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa', 'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed', '/data1/huangfud/torred1/genome-indices/human/hg38/hg38-blacklist.v2.nochr.bed'),
		   r'data/bulk-atacseq/s05-tobias.dir/02-corrected/\1/\1-merged_corrected.bw')

def runATACorrect(infiles, outfile):

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = ''' TOBIAS ATACorrect --bam {infiles[0]} --genome {infiles[1]} --peaks {infiles[2]} --blacklist {infiles[3]} --outdir {outdir} --cores 8 '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='tobias_env', W='5:00', GB=50, n=10, print_outfile=False, print_cmd=False)#, stdout=outfile.replace('.bw', '.log'), stderr=outfile.replace('.bw', '.err'))

#############################################
########## 3. Score
#############################################

@transform('data/bulk-atacseq/s05-tobias.dir/02-corrected/*/*-merged_corrected.bw',
		   regex(r'(.*)/02-corrected/(.*)/.*.bw'),
		   add_inputs('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed'),
		   r'\1/03-footprints/\2/\2_footprints.bw')

def getFootprintScores(infiles, outfile):

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = ''' TOBIAS FootprintScores --signal {infiles[0]} --regions {infiles[1]} --output {outfile} --cores 8 '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='tobias_env', W='00:30', GB=20, n=8, print_outfile=False, print_cmd=False)

#############################################
########## 4. Detect binding
#############################################

@transform('data/bulk-atacseq/s05-tobias.dir/03-footprints/*/*_footprints.bw',
		   regex(r'(.*)/03-footprints/(.*)/.*.bw'),
		   add_inputs(r'/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa', r'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed', '/data1/huangfud/torred1/genome-indices/human/hg38/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt'),
		   r'\1/04-tf_binding/\2/bindetect_results.txt')

def detectTfBinding(infiles, outfile):

	# Get output directory
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = ''' TOBIAS BINDetect --motifs {infiles[3]} --signals {infiles[0]} --genome {infiles[1]} --peaks {infiles[2]} --outdir {outdir} --cores 12 '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='tobias_env', W='05:00', GB=32, n=12, print_outfile=False, print_cmd=False)

#############################################
########## 5. Differential binding time course
#############################################

@files(
	(
		'data/bulk-atacseq/s05-tobias.dir/03-footprints/ES_0h/ES_0h_footprints.bw',
		'data/bulk-atacseq/s05-tobias.dir/03-footprints/DE_12h/DE_12h_footprints.bw',
		'data/bulk-atacseq/s05-tobias.dir/03-footprints/DE_24h/DE_24h_footprints.bw',
		'data/bulk-atacseq/s05-tobias.dir/03-footprints/DE_36h/DE_36h_footprints.bw',
		'data/bulk-atacseq/s05-tobias.dir/03-footprints/DE_48h/DE_48h_footprints.bw',
		'data/bulk-atacseq/s05-tobias.dir/03-footprints/DE_60h/DE_60h_footprints.bw',
		'data/bulk-atacseq/s05-tobias.dir/03-footprints/DE_72h/DE_72h_footprints.bw',
		'/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa',
		'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed',
		'/data1/huangfud/torred1/genome-indices/human/hg38/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt'
	), 
		'data/bulk-atacseq/s05-tobias.dir/05-differential_binding_timecourse/bindetect_results.txt'
)

def getDifferentialBindingTimecourse(infiles, outfile):

	# Get output directory
	infiles_str = ' '.join(infiles[:7])
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = ''' TOBIAS BINDetect --motifs {infiles[9]} --time-series --signals {infiles_str} --genome {infiles[7]} --peaks {infiles[8]} --outdir {outdir} --cores 32 '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='tobias_env', W='00:30', GB=50, n=32, print_outfile=False, print_cmd=False)

#############################################
########## 6. Merge footprints
#############################################

@files('data/bulk-atacseq/s05-tobias.dir/04-tf_binding',
	   'data/bulk-atacseq/s05-tobias.dir/06-merged_footprints/ESC_DE-merged_footprints.tsv.gz')

def getFootprintPeakMatching(infile, outfile):

	# Run
	run_r_job('get_footprint_peak_matching', infile, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S5. Peak clustering
#######################################################
#######################################################

#############################################
########## 1. Prepare clustering data
#############################################

@subdivide(createCountMatrix,
		   regex(r'(.*)/s04-peaks.dir/genrich/q_0.01/(ESC_DE-genrich_q_0.01-count_matrix).rda'),
		   r'\1/s06-peak_clustering.dir/1-data/*.rds',
		   r'\1/s06-peak_clustering.dir/1-data/\2_clustering_data_var{var_percentile}.rds')

def prepareAtacClusteringData(infile, outfiles, outfileRoot):

	# Variance percentile cutoffs to test (top X% most variable peaks)
	var_percentiles = [0.5, 0.3, 0.2, 0.1]

	for var_percentile in var_percentiles:

		# Get outfile
		outfile = outfileRoot.format(**locals())

		# Run
		run_r_job('prepare_atac_clustering_data', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False, additional_params=[var_percentile])

#############################################
########## 2. Run Mfuzz
#############################################

@transform('data/bulk-atacseq/s06-peak_clustering.dir/1-data/*.rds',
		   regex(r'(.*)/1-data/(.*)_(var.*).rds'),
		   r'\1/2-mfuzz/\3/\2_\3_mfuzz.rda')

def runAtacMfuzz(infile, outfile):

	# Run
	run_r_job('run_atac_mfuzz', infile, outfile, W='00:20', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Overlap ChIP-Seq peaks
#############################################

# Get ChIP-seq datasets to overlap with
overlap_data = {
	'huangfu_tf_chipseq': {'directory': '/home/torred1/pipelines/esc-differentiation/data/s08-chipseq.dir/06-peaks/', 'regex': '*/*/*/*.narrowPeak'},
	'huangfu_ptm_chipseq': {'directory': '/home/torred1/pipelines/esc-differentiation/data/s08-chipseq.dir/06-peaks/', 'regex': '*/*/*/*H3*.broadPeak'},
	# 'encode_H1_chipseq': {'directory': '/home/torred1/pipelines/encode-data/data/s02-download.dir/01-H1_chipseq/renamed/', 'regex': '*.bigBed'},
	'pauklim_ptm_chipseq': {'directory': '/home/torred1/pipelines/tf-perturbseq-model/data/s01-processed_data.dir/pauklin/', 'regex': '*.bed'},
	# 'encode_non_H1_chipseq': {'directory': '/home/torred1/pipelines/encode-data/data/s02-download.dir/02-non_H1_chipseq_bed/renamed/', 'regex': '*.bigBed'},
	'remap_chipseq': {'directory': '/home/torred1/pipelines/tf-perturbseq-model/data/rawdata/remap/', 'regex': 'remap2022_nr_macs2_hg38_v1_0.bed.gz'},
	'encode_ptm_chipseq': {'directory': 'data/tf-gene-mapping/s07-histone_binding.dir/01-encode/', 'regex': 'encode_ptm_chipseq-peaks.bed.gz'}
}

def overlapChipSeqJobs():
	for chipseq_dataset_name, chipseq_dataset_info in overlap_data.items():
		infiles = (
			chipseq_dataset_info['directory'],
			'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed'
		)
		outfile = f'data/bulk-atacseq/s06-peak_clustering.dir/3-chipseq_overlap/{chipseq_dataset_name}-chipseq_overlap.tsv.gz'
		additional_params = (chipseq_dataset_name, chipseq_dataset_info['regex'])
		yield (infiles, outfile, additional_params)

@files(overlapChipSeqJobs)

def overlapChipSeqPeaks(infiles, outfile, additional_params):

	# Run
	run_r_job('overlap_chipseq_peaks', infiles, outfile, additional_params=additional_params, W='00:30', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Cluster enrichment (footprints and ChIP-seq)
#############################################

def clusterEnrichmentJobs():
	mfuzz_file = 'data/bulk-atacseq/s06-peak_clustering.dir/2-mfuzz/var0.3/ESC_DE-genrich_q_0.01-count_matrix_clustering_data_var0.3_mfuzz.rda'
	feature_sources = {
		'footprints': 'data/bulk-atacseq/s05-tobias.dir/06-merged_footprints/ESC_DE-merged_footprints.tsv.gz',
		'chipseq':    'data/bulk-atacseq/s06-peak_clustering.dir/3-chipseq_overlap'
	}
	for selected_k in [8]:
		for source_name, source_path in feature_sources.items():
			infiles = (mfuzz_file, source_path)
			outfile = f'data/bulk-atacseq/s06-peak_clustering.dir/4-tf_enrichment/{source_name}/ESC_DE-genrich_q_0.01-count_matrix_clustering_data_var0.3-k{selected_k}_{source_name}_enrichment.tsv'
			yield (infiles, outfile, [selected_k])

@files(clusterEnrichmentJobs)

def getClusterEnrichment(infiles, outfile, additional_params):

	# Run
	run_r_job('get_cluster_enrichment', infiles, outfile, additional_params=additional_params, W='06:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S7. Link peak clusters to gene clusters
#######################################################
#######################################################

#############################################
########## 1. Cluster linking
#############################################

@files(('data/bulk-rnaseq/s05-gene_clustering.dir/2-mfuzz/var0.3/ESC_DE-gene_clustering_data_var0.3_mfuzz.rda', 'data/bulk-atacseq/s06-peak_clustering.dir/2-mfuzz/var0.3/ESC_DE-genrich_q_0.01-count_matrix_clustering_data_var0.3_mfuzz.rda', 'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks-peak_to_gene_links.tsv'),
	   'data/bulk-atacseq/s07-cluster_linking.dir/ESC_DE-gene_peak_cluster_enrichment.tsv')

def linkPeakGeneClusters(infiles, outfile):

	# Set k values
	additional_params = [7, 8]

	# Run
	run_r_job('link_peak_gene_clusters', infiles, outfile, additional_params=additional_params, W='06:00', GB=30, n=1, run_locally=True, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## 9. Bulk peak-gene correlation
#######################################################
#######################################################

#############################################
########## 1. Calculate peak-gene correlations at the bulk-level
#############################################

@files(('data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-count_matrix.rda', 'data/bulk-rnaseq/s03-expression.dir/ESC_DE-merged_expression_dds.rds'),
	   'data/bulk-atacseq/s09-bulk_peak_gene_correlation.dir/ESC_DE-bulk_peak_gene_correlation.qs')

def calculatePeakGeneCorrelations(infiles, outfile):

	# Run
	run_r_job('calculate_peak_gene_correlations', infiles, outfile, W='00:30', GB=150, n=1, run_locally=False, print_outfile=False, print_cmd=False)


# pivot matrix too big to save as tsv, saving as qs instead
# will extract values for specific peak-gene pairs in R downstream as needed

#######################################################
#######################################################
########## 10. Overlap Histone PTM ChIP-Seq peaks
#######################################################
#######################################################

#############################################
########## 1. Get overlap between histone PTM ChIP-seq peaks and ATAC-seq peak clusters
#############################################

def overlapPtmChipSeqJobs():
	for dataset_name, dataset_info in overlap_data.items():
		if 'ptm' in dataset_name:
			infiles = (dataset_info['directory'], 'data/bulk-atacseq/s04-peaks.dir/genrich/q_0.01/ESC_DE-genrich_q_0.01-consensus_peaks.bed')
			outfile = f'data/bulk-atacseq/s10-ptm_chipseq.dir/1-peak_overlap/{dataset_name}-overlap.tsv.gz'
			additional_params = (dataset_name, dataset_info['regex'])
			yield (infiles, outfile, additional_params)

@files(overlapPtmChipSeqJobs)

def overlapPtmChipSeqPeaks(infiles, outfile, additional_params):

	# Run
	run_r_job('overlap_ptm_chipseq_peaks', infiles, outfile, additional_params=additional_params, W='00:30', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Calculate overlap statistics
#############################################

@transform('data/bulk-atacseq/s10-ptm_chipseq.dir/1-peak_overlap/*-overlap.tsv.gz',
		   regex(r'.*/1-peak_overlap/(.*)-overlap.tsv.gz'),
		   r'data/bulk-atacseq/s10-ptm_chipseq.dir/2-overlap_stats/\1-overlap_bp_counts.tsv')

def getPtmOverlapBpCounts(infile, outfile):

	# Run
	run_r_job('get_overlap_bp_counts', infile, outfile, W='00:30', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Apply data-driven threshold to define links
#############################################

@transform('data/bulk-atacseq/s10-ptm_chipseq.dir/1-peak_overlap/*-overlap.tsv.gz',
		   regex(r'.*/1-peak_overlap/(.*)-overlap.tsv.gz'),
		   r'data/bulk-atacseq/s10-ptm_chipseq.dir/3-ptm_links/\1-ptm_links.tsv.gz')

def getPtmLinks(infile, outfile):

	# Run
	run_r_job('get_ptm_links', infile, outfile, W='00:10', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## Archive 
#######################################################
#######################################################

# #############################################
# ########## 3. Extract cluster membership
# #############################################

# @subdivide('data/bulk-atacseq/s06-peak_clustering.dir/2-mfuzz/*_var0.3_mfuzz.rda',
# 		   regex(r'(.*)/2-mfuzz/(.*)_mfuzz.rda'),
# 		   r'\1/3-cluster_membership/\2_*.tsv',
# 		   r'\1/3-cluster_membership/\2_k{selected_k}.tsv')

# def getAtacClusterMembership(infile, outfiles, outfileRoot):

# 	# Selected k values
# 	for selected_k in range(6, 21):

# 		# Get outfile
# 		outfile = outfileRoot.format(**locals())

# 		# Run
# 		run_r_job('get_atac_cluster_membership', infile, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)

# for 0.2, k=8
# for 0.3, k=8

# #############################################
# ########## 3. Cluster footprint enrichment
# #############################################

# @subdivide('data/bulk-atacseq/s06-peak_clustering.dir/2-mfuzz/var0.3/ESC_DE-genrich_q_0.01-count_matrix_clustering_data_var0.3_mfuzz.rda',
# 		   regex(r'(.*)/2-mfuzz/(.*)/(.*).rda'),
# 		   add_inputs('data/bulk-atacseq/s05-tobias.dir/06-merged_footprints/ESC_DE-merged_footprints.tsv.gz'),
# 		   r'\1/3-footprint_enrichment/\2/\3-*.tsv1',
# 		   r'\1/3-footprint_enrichment/\2/\3-k{selected_k}.tsv')

# def getFootprintEnrichment(infiles, outfiles, outfileRoot):

# 	# Selected k values
# 	for selected_k in [8,9]:

# 		# Get outfile
# 		outfile = outfileRoot.format(**locals())

# 		# Run
# 		run_r_job('get_footprint_enrichment', infiles, outfile, W='00:15', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False, additional_params=[selected_k])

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