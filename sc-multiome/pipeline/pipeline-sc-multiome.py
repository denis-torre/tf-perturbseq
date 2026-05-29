#################################################################
#################################################################
############### TF-PerturbSeq - sc-multiome ################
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
r_source = 'pipeline/scripts/sc-multiome.R'
py_source = 'pipeline/scripts/ScMultiome.py'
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

# # Py (Singularity) — wraps the python command inside a singularity exec call
# def run_py_singularity_job(func_name, func_input, outfile, sif, W = W, GB = GB, n = n, q = q, **kwargs):
# 	import json
# 	func_input_json = json.dumps(func_input)
# 	cmd_str = (f'singularity exec --bind /home/torred1/pipelines/tf-perturbseq/data/sc-multiome/code/cellranger-arc/refdata-cellranger-arc-GRCh38-2024-A:/mnt/ref --bind /home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome:/mnt/data {sif} '
# 			   f'python /home/torred1/pipelines/support/run.py '
# 			   f'--func_name={func_name} '
# 			   f'--py_source={py_source} '
# 			   f"--func_input='{func_input_json}' "
# 			   f'--outfile={outfile};')
# 	lsf.run_job(cmd_str, outfile, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

# # R (Singularity) — uses a minimal base-R wrapper (no optparse) inside the container
# def run_r_singularity_job(func_name, func_input, outfile, sif, W = W, GB = GB, n = n, q = q, **kwargs):
# 	if isinstance(func_input, (list, tuple)):
# 		func_input_str = ','.join(func_input)
# 	else:
# 		func_input_str = func_input
# 	cmd_str = (f'singularity exec '
# 			   f'--bind /home/torred1/pipelines/tf-perturbseq/data/sc-multiome/code/cellranger-arc/refdata-cellranger-arc-GRCh38-2024-A:/mnt/ref '
# 			   f'--bind /home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome:/mnt/data '
# 			   f'{sif} '
# 			   f'Rscript /home/torred1/pipelines/support/run_singularity.R '
# 			   f'{func_name} '
# 			   f'{r_source} '
# 			   f'"{func_input_str}" '
# 			   f'{outfile};')
# 	lsf.run_job(cmd_str, outfile, W=W, GB=GB, n=n, q=q, mkdir=mkdir_val, **kwargs)

##### 3. Custom script imports #####
# 3.1 Python
#sys.path.append('pipeline/scripts')
#import ScMultiome as P

# 3.2 R
# r.source(r_source)

#############################################
########## 2. General Setup
#############################################
##### 1. Pipeline running #####
# Pipeline args
options = cmdline.get_argparse().parse_args()

##### 2. Variables #####

# Paths
cellranger_arc = '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/code/cellranger-arc/cellranger-arc-2.1.0/cellranger-arc'
cellranger_arc_reference = '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/code/cellranger-arc/refdata-cellranger-arc-GRCh38-2024-A'
rawdata_root = '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/rawdata/ESC_DED2_WT'
scarlink_sif = '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/code/scarlink_latest.sif'

# copy data
'''

smbclient //skiarc/HuangfuLab -A ~/.smbcred_huangfu -c "
    prompt OFF; \
    recurse ON; \
    lcd /home/torred1/pipelines/tf-perturbseq/data/sc-multiome/rawdata; \
    cd Migrated/Sequencing_data/2023_Renhe_Luo/snMultiome; \
    mget *
"
# install cellranger arc

cd /home/torred1/pipelines/tf-perturbseq/data/sc-multiome/code/cellranger-arc
wget -O cellranger-arc-2.1.0.tar.gz "https://cf.10xgenomics.com/releases/cell-arc/cellranger-arc-2.1.0.tar.gz?Expires=1774163211&Key-Pair-Id=APKAI7S6A5RYOXBWRPDA&Signature=Iz8SZPGuANP1NAss-3KJNJvLPQkD7YvLlBHOAGkHoCTiUy0-8bcU3H3LPd2ia7eD0mlyl-L5ffOGiAoIrtHVzqlA6HNfbrXpdUdIuFf6E9Xs376HRitGI8G4ZkNaiTATV5XtlaHhsU-eN6Ecye6uvml762rB-RFw-Oc1BMdyBUmEBaM83gU6vAwM3zQfXGpnIP~O3kjTUz9gNkmm4nxZPuttvSmJzVyzL~mGS8i8MqefKtDgC48zZgQdNEycswFh6Lg~7L-mmhX-o3poX-aGzZ~tAED1kDJkBKfjrpVUkRm9E423GoIFhV7KRT8oacdVtEjA2xBUTxh7Ed5kxHIwUg__"
tar -xzvf cellranger-arc-2.1.0.tar.gz

cd /home/torred1/pipelines/tf-perturbseq/data/sc-multiome/code/cellranger-arc
wget "https://cf.10xgenomics.com/supp/cell-arc/refdata-cellranger-arc-GRCh38-2024-A.tar.gz"
tar -xzvf refdata-cellranger-arc-GRCh38-2024-A.tar.gz

cd /home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/code
singularity pull docker://mitrasneha/scarlink:latest

'''

#######################################################
#######################################################
########## S1. CellRanger-ARC
#######################################################
#######################################################

#############################################
########## 1. Create libraries CSV
#############################################

def librariesCsvJobs():
	sample_metadata = {
		'ESC':  {'atac_igo': 'Sample_ESC_IGO_12431_2',  'rna_igo': 'Sample_ESC_IGO_12432_2'},
		'DED2': {'atac_igo': 'Sample_DED2_IGO_12431_3', 'rna_igo': 'Sample_DED2_IGO_12432_3'},
	}
	for sample_name, meta in sample_metadata.items():
		atac_fastq_dir = f'{rawdata_root}/ATAC/{meta["atac_igo"]}'
		rna_fastq_dir = f'{rawdata_root}/RNA/{meta["rna_igo"]}'
		outfile = f'data/sc-multiome/s01-cellranger_arc.dir/{sample_name}/{sample_name}-libraries.csv'
		yield ([atac_fastq_dir, rna_fastq_dir], outfile, sample_name)

@files(librariesCsvJobs)

def createLibrariesCsv(infiles, outfile, sample_name):

	# Make output directory and write libraries CSV
	outdir = os.path.dirname(outfile)
	os.makedirs(outdir, exist_ok=True)

	libraries_lines = [
		'fastqs,sample,library_type',
		f'{infiles[0]},{sample_name},Chromatin Accessibility',
		f'{infiles[1]},{sample_name},Gene Expression',
	]
	with open(outfile, 'w') as f:
		f.write('\n'.join(libraries_lines) + '\n')

#############################################
########## 2. Run CellRanger-ARC count
#############################################

@transform('data/sc-multiome/s01-cellranger_arc.dir/*/*DE*-libraries.csv',
		   regex(r'(.*)/s01-cellranger_arc.dir/(.*)/(.*)-libraries.csv'),
		   add_inputs(cellranger_arc_reference, cellranger_arc),
		   r'\1/s01-cellranger_arc.dir/\2/\3/outs/summary.csv')

def runCellrangerArc(infiles, outfile):

	# Files
	libraries_csv = os.path.abspath(infiles[0])
	reference     = infiles[1]
	cellranger_arc_bin = infiles[2]
	sample_name   = os.path.basename(libraries_csv).replace('-libraries.csv', '')
	outdir        = os.path.abspath(os.path.dirname(os.path.dirname(outfile)))

	# Command — workdir sets cwd so cellranger-arc writes --id folder there
	cmd_str = ''' {cellranger_arc_bin} count \
		--id={sample_name} \
		--reference={reference} \
		--libraries={libraries_csv} \
		--create-bam=true \
		--localcores=16 \
		--localmem=128 '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='24:00', GB=128, n=16, print_cmd=False, workdir=outdir)

#######################################################
#######################################################
########## S2. SCARlink preprocessing — Seurat + ArchR
#######################################################
#######################################################

#############################################
########## 1. Build Seurat + ArchR objects
#############################################

@transform('/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/s01-cellranger_arc.dir/*/*/*',
		   regex(r'(.*)/s01-cellranger_arc.dir/.*/(.*)'),
		   r'\1/s02-preprocessing.dir/1-load_data/\2/\2-preprocessed.rds')

def preprocessData(infile, outfile):

	# Run
	run_r_job('preprocess_data', infile, outfile, conda_env='scarlink_env_v5', W='01:00', GB=50, n=6, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Per-sample QC plots and metrics table
#############################################

@transform('data/sc-multiome/s02-preprocessing.dir/1-load_data/*/*-preprocessed.rds',
		   regex(r'(.*)/1-load_data/(.*?)/.*-preprocessed.rds'),
		   r'\1/2-qc/\2/\2-qc_metrics.tsv')

def runQC(infile, outfile):

	# Run
	run_r_job('qc_plots', infile, outfile, W='00:30', GB=20, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Apply QC thresholds — Seurat + ArchR
#############################################

@transform('data/sc-multiome/s02-preprocessing.dir/1-load_data/*/*-preprocessed.rds',
		   regex(r'(.*)/1-load_data/(.*?)/.*-preprocessed.rds'),
		   add_inputs(r'\1/2-qc/\2/\2-qc_metrics.tsv', 'pipeline/qc_thresholds.json'),
		   r'\1/3-filtered/\2/\2-filtered-seurat.rds')

def filterCells(infiles, outfile):

	# Run
	run_r_job('filter_cells', infiles, outfile, conda_env='scarlink_env_v5', W='03:00', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Prepare data for scarlink — Seurat + ArchR
#############################################

@transform('data/sc-multiome/s02-preprocessing.dir/3-filtered/*/*-filtered-seurat.rds',
		   regex(r'(.*)/(3-filtered)/(.*?)/.*-filtered-seurat.rds'),
		   add_inputs(r'\1/\2/\3/\3-archr'),
		   r'\1/4-prepared/\3/\3-prepared-seurat-for_scarlink.rds')

def prepareData(infiles, outfile):

	# Run
	run_r_job('prepare_data', infiles, outfile, conda_env='scarlink_env_v5', W='03:00', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S4. SCARlink
#######################################################
#######################################################

#############################################
########## 1. Preprocess
#############################################

@transform('data/sc-multiome/s02-preprocessing.dir/4-prepared/*/*-prepared-seurat-for_scarlink.rds',
		   regex(r'(.*)/(s02-preprocessing.dir)/(.*)/(.*)-prepared-seurat-for_scarlink.rds'),
		   add_inputs(r'\1/\2/\3/\4-archr'),
		   r'\1/s03-scarlink.dir/1-results/\4/cell_info.txt')

def scarlinkPreprocess(infiles, outfile):

	# Get correct paths
	outdir = os.path.dirname(outfile)

	# Command
	cmd_str = ''' scarlink_processing --genome hg38 --norm-factor-scatac ReadsInTSS --scrna {infiles[0]} --scatac {infiles[1]} -o {outdir} '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, W='00:30', conda_env='scarlink_env_v5', GB=30, n=12, print_outfile=False, print_cmd=False, run_locally=False)

#############################################
########## 2. Run scarlink
#############################################

def scarlinkJobs():
	nr_processes = 100
	for infile in glob.glob('data/sc-multiome/s03-scarlink.dir/1-results/*'):
		for i in range(1, nr_processes+1):
			cell_type = os.path.basename(infile)
			i_outfile = i-1
			outfile = f'data/sc-multiome/s03-scarlink.dir/1-results/{cell_type}/scarlink_out/coefficients_{i_outfile}.hd5'
			yield [infile, outfile, nr_processes, i]

@files(scarlinkJobs)

def runScarlink(infile, outfile, nr_processes, i):

	# Command
	cmd_str = ''' scarlink --outdir {infile} --genome hg38 --proc {i} --nproc {nr_processes} -c Sample '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='scarlink_env_v5', W='02:00', GB=5, n=1, print_outfile=False, print_cmd=False)

	# Sleep for a bit to avoid overloading the system with simultaneous scarlink runs starting at the same time
	import time
	time.sleep(0.5)

#############################################
########## 3. Get results
#############################################

@transform('data/sc-multiome/s03-scarlink.dir/1-results/*',
		   regex(r'(.*)/(.*)'),
		   r'\1/\2/gene_linked_tiles_Sample.csv.gz')

def getTileLinks(infile, outfile):

	# Command
	cmd_str = ''' scarlink_tiles --outdir {infile} -c Sample '''.format(**locals())

	# Run
	run_job(cmd_str, outfile, conda_env='scarlink_env_v5', W='03:00', GB=5, n=1, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S4. SCENT
#######################################################
#######################################################

#############################################
########## 1. Prepare data for SCENT
#############################################

@transform('data/sc-multiome/s01-cellranger_arc.dir/*/*/*E*',
		   regex(r'(.*)/s01-cellranger_arc.dir/.*/(.*)'),
		   r'\1/s04-scent.dir/1-load_data/\2/\2-preprocessed.rds')

def prepareScentData(infile, outfile):

	# Run
	run_r_job('prepare_scent_data', infile, outfile, conda_env='archr_env', W='01:00', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2. Filter cells
#############################################

@transform('data/sc-multiome/s04-scent.dir/1-load_data/*/*-preprocessed.rds',
		   regex(r'(.*)/(1-load_data)/(.*?)/.*-preprocessed.rds'),
		   add_inputs(r'\1/\2/\3/qc/\3-rna_metadata.tsv', r'\1/\2/\3/qc/\3-atac_metadata.tsv', 'pipeline/qc_thresholds.json'),
		   r'\1/2-filtered/\3/\3-filtered.rds')

def filterScentCells(infiles, outfile):

	# Run
	run_r_job('filter_scent_cells', infiles, outfile, conda_env='archr_env', W='03:00', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 2b. Process Seurat object
#############################################

@transform('data/sc-multiome/s04-scent.dir/2-filtered/*/*-filtered.rds',
		   regex(r'(.*)/2-filtered/(.*?)/.*-filtered\.rds'),
		   r'\1/2-filtered/\2/seurat_processed/\2-processed.rds')

def processSeurat(infile, outfile):

	# Run
	run_r_job('process_seurat', infile, outfile, conda_env='archr_env', W='01:00', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 3. Prepare gene-peak files for SCENT
#############################################

@transform('data/sc-multiome/s04-scent.dir/2-filtered/*/*-archr',
		   regex(r'(.*)/(2-filtered)/(..)(.*?)/.*'),
		   add_inputs(r'\1/\2/\3\4/seurat_processed/\3\4-processed.rds', '/home/torred1/pipelines/esc-differentiation/data/s13-promoters.dir/Homo_sapiens.GRCh38.112-merged_promoters.tsv', r'/home/torred1/pipelines/tf-perturbseq-model/data/s01-processed_data.dir/hicar/\3-hicar_ranges-distal.bed', '/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv'),
		   r'\1/3-gene_peak_files/\3\4/\3\4-gene_peak_file_annotated.tsv')

def preparePeakGeneFiles(infiles, outfile):

	# Run
	run_r_job('prepare_peak_gene_files', infiles, outfile, conda_env='archr_env', W='00:15', GB=30, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 4. Create SCENT object
#############################################

@transform('data/sc-multiome/s04-scent.dir/2-filtered/*/matrices',
		   regex(r'(.*)/(2-filtered)/(.*?)/matrices'),
		   add_inputs(r'\1/3-gene_peak_files/\3/\3-gene_peak_file_annotated.tsv'),
		   r'\1/4-scent_objects/\3/\3-scent_object-1000_batches.rds')

def createScentObject(infiles, outfile):

    # Run
    run_r_job('create_scent_object', infiles, outfile, conda_env='scent_env_v4', W='00:10', GB=50, n=1, run_locally=False, print_outfile=False, print_cmd=False)

#############################################
########## 5. Run SCENT
#############################################

def scentJobs():
	for rds_file in glob.glob('data/sc-multiome/s04-scent.dir/4-scent_objects/*/*batches.rds'):
		cell_type      = os.path.basename(os.path.dirname(rds_file))
		gene_peak_name = os.path.basename(rds_file).replace('-scent_object.rds', '')
		max_batches = int(gene_peak_name.split('-')[-1].replace('_batches.rds', ''))
		for batch_index in range(1, 998):
			outfile = f'data/sc-multiome/s04-scent.dir/5-scent_results/{cell_type}/{gene_peak_name}_batch{batch_index:04d}_scent_out.tsv'
			yield [rds_file, outfile, str(batch_index)]

@files(scentJobs)

def runScent(infiles, outfile, batch_index):

	# Run
	run_r_job('run_scent', infiles, outfile, additional_params=batch_index, conda_env='scent_env_v4', W='02:00', GB=30, n=8, run_locally=False, print_outfile=True, print_cmd=False)



	# run_r_job('run_scent', infiles, outfile, additional_params=batch_index, account='preemptable', q='preemptable', conda_env='scent_env_v4', W='02:00', GB=30, n=8, run_locally=False, print_outfile=False, print_cmd=False)

	# sleep for 0.3 seconds to avoid overloading the system with many jobs starting at the same time
	# import time
	# time.sleep(0.3)

# ls /home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir/5-scent_results/*/logs/*job.err | xargs grep completed &> scent_completed_jobs.txt

#############################################
########## 6. Merge SCENT results
#############################################

@collate('data/sc-multiome/s04-scent.dir/5-scent_results/*/*_scent_out.tsv',
		 regex(r'(.*)/5-scent_results/(.*?)/.*_scent_out\.tsv'),
		 r'\1/6-merged/\2/\2-scent_merged.tsv')

def mergeScentResults(infiles, outfile):

	# Run
	run_r_job('merge_scent_results', infiles, outfile, W='00:30', GB=10, n=1, run_locally=True, print_outfile=False, print_cmd=False)

'''
squeue -u $USER -o "%a %T" -h | sort | uniq -c
1000 batches - 167 pairs - range between 2,500 - 4,000 seconds
this means that, in the worse case scenario among these 6, it will be 1h5min walltime
let's set it to two and run and see how it goes

squeue -u $USER -o "%.18i %.9P %.30j %.10a %.8T %.10M"
sshare -u $USER

# ls /home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir/5-scent_results/*/*_scent_out.tsv | wc -l

ls /home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir/5-scent_results/DED2/logs/* | grep 997
ls /home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir/5-scent_results/DED2/logs | cut -f6 -d "_" | 
'''

'''
ca scent_env_v4
R
scent_object <- readRDS('/home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir/4-scent_objects/ESC/ESC-scent_object-1000_batches.rds')
scent_object <- readRDS('/home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir/4-scent_objects/DED2/DED2-scent_object-1000_batches.rds')
length(scent_object@peak.info.list)
scent_object@peak.info.list[[1]]
lapply(scent_object@peak.info.list, nrow)
names(scent_object)
slotNames(scent_object)
scent_object@atac[1:5,1:5]

'''
# #############################################
# ########## 4. Run SCENT
# #############################################

# def scentJobs():
# 	matrix_directories = glob.glob('data/sc-multiome/s04-scent.dir/2-filtered/*/matrices')
# 	gene_peak_files = glob.glob('data/sc-multiome/s04-scent.dir/3-gene_peak_files/*.tsv')
# 	for matrix_dir in matrix_directories[:1]:
# 		cell_type = os.path.basename(os.path.dirname(matrix_dir))
# 		matrix_files = sorted(glob.glob(f'{matrix_dir}/*.rds'))
# 		for gene_peak_file in gene_peak_files:
# 			gene_peak_name = os.path.basename(gene_peak_file).replace('-gene_peak_links.tsv', '')
# 			infiles = matrix_files+[gene_peak_file]
# 			outfile = f'data/sc-multiome/s04-scent.dir/91-scent_results/{cell_type}/{cell_type}_{gene_peak_name}_scent_out'
# 			yield [infiles, outfile]

# @files(scentJobs)

# def runScent(infiles, outfile):

# 	# Run
# 	run_r_job('run_scent', infiles, outfile, conda_env='scent_env_v4', W='30:00', GB=50, n=30, run_locally=False, print_outfile=False, print_cmd=False)


# @transform('data/sc-multiome/s04-scent.dir/3-gene_peak_files/*.txt',
# 		   regex(r'(.*)/3-gene_peak_files/.suffix'),
# 		   add_inputs(additionalInputs),
# 		   r'\1.new_suffix')

# def runScent(infiles, outfile):


# #############################################
# ########## 1. Prepare data for SCENT
# #############################################

# @transform('data/sc-multiome/s02-preprocessing.dir/4-prepared/*/*-prepared-seurat-for_scarlink.rds',
# 		   regex(r'(.*)/(.*?)-prepared-seurat-for_scarlink.rds'),
# 		   add_inputs(r'\1/\2-archr'),
# 		   r'data/sc-multiome/s04-scent.dir/\2/scent_data')

# def prepareScentData(infiles, outfile):

# 	# Run
# 	print(infiles)
# 	# run_r_job('prepare_scent_data', infile, outfile, W='00:15', GB=10, n=1, run_locally=False, print_outfile=False, print_cmd=False)


# #######################################################
# #######################################################
# ########## S5. Peak-to-gene links
# #######################################################
# #######################################################

# #############################################
# ########## 1. Calculate peak-to-gene links
# #############################################

# @transform('data/sc-multiome/s03-filtered.dir/*/*-filtered.rds',
# 		   regex(r'(data/sc-multiome/s03-filtered.dir/(\w+))/.*-filtered.rds'),
# 		   add_inputs(r'\1/\2-archr'),
# 		   r'data/sc-multiome/s05-peak2gene.dir/\2/\2-peak2gene_links.tsv')

# def peakToGeneLinks(infiles, outfile):

# 	# Run
# 	run_r_job('peak_to_gene_links', infiles, outfile, conda_env='scarlink_env', W='01:00', GB=60, n=6, run_locally=False, print_outfile=False, print_cmd=False)

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################

'''
ca scarlink_env_v5
scarlink_processing --genome hg38 --scrna data/sc-multiome/s03-filtered.dir/DED2/DED2-filtered.rds --scatac data/sc-multiome/s03-filtered.dir/DED2/DED2-archr -o data/sc-multiome/s03-scarlink.dir/1-results/DED2 

Traceback (most recent call last):
  File "/home/torred1/.conda/envs/scarlink_env/bin/scarlink_processing", line 7, in <module>
    sys.exit(main())
  File "/data1/huangfud/torred1/tf-perturbseq/sc-multiome/code/SCARlink/scarlink/preprocessing/create_h5_files.py", line 69, in main
    rfunc.write_files(scatac_out, scrna_out, out_dir, args.window, args.ncores, args.scale)
  File "/home/torred1/.conda/envs/scarlink_env/lib/python3.9/site-packages/rpy2/robjects/functions.py", line 208, in __call__
    return (super(SignatureTranslatedFunction, self)
  File "/home/torred1/.conda/envs/scarlink_env/lib/python3.9/site-packages/rpy2/robjects/functions.py", line 131, in __call__
    res = super(Function, self).__call__(*new_args, **new_kwargs)
  File "/home/torred1/.conda/envs/scarlink_env/lib/python3.9/site-packages/rpy2/rinterface_lib/conversion.py", line 46, in _
    cdata = function(*args, **kwargs)
  File "/home/torred1/.conda/envs/scarlink_env/lib/python3.9/site-packages/rpy2/rinterface/__init__.py", line 930, in __call__
    raise embedded.RRuntimeError(_rinterface._geterrmessage())
rpy2.rinterface_lib.embedded.RRuntimeError: Error in getReducedDims(ArchRProj = scatac.object, reducedDims = "IterativeLSI") : 
  Reduced dimensions not in computed reduceDims, Current ones are : 

scrna_infile = 'data/sc-multiome/s03-filtered.dir/DED2/DED2-filtered.rds'
scatac_infile = 'data/sc-multiome/s03-filtered.dir/DED2/DED2-archr'
outdir = 'data/sc-multiome/s03-scarlink.dir/1-results/DED2'

library(ArchR)
library(Seurat)
seurat_object <- readRDS(scrna_infile)
scatac_object <- loadArchRProject(scatac_infile)


# Add iterative LSI dimensionality reduction on the tile matrix (required by SCARlink)
scatac_filtered <- addIterativeLSI(
	ArchRProj = scatac_object,
	useMatrix = "TileMatrix",
	name = "IterativeLSI",
	iterations = 3,
	clusterParams = list(
		resolution = c(0.2),
		sampleCells = 10000,
		n.start = 10
	),
	varFeatures = 25000,
	dimsToUse = 1:30
)

# Add UMAP embedding (required by SCARlink)
scatac_filtered <- addUMAP(
	ArchRProj = scatac_filtered,
	reducedDims = "IterativeLSI",
	name = "UMAP",
	nNeighbors = 30,
	minDist = 0.5,
	metric = "cosine"
)

# make some plots


issue due to matrix version
trying to reinstall
trying to downgrate to matrix 1.5 but the seurat specific version wasn't happy
trying 1.6 and installing suerat after

The downloaded source packages are in
        ‘/tmp/RtmpVZaawj/downloaded_packages’
Updating HTML index of packages in '.Library'
Making 'packages.html' ... done
ERROR: dependencies ‘igraph’, ‘leiden’ are not available for package ‘Seurat’
* removing ‘/home/torred1/.conda/envs/scarlink_env_v3/lib/R/library/Seurat’
Warning messages:

fuck lol

uhh trying with conda again i guess



length(intersect(colnames(seurat_object), scatac_object$cellNames))

need to reduce dimensions first




scarlink -o multiome_out -g hg38 

scarlink_tiles -o multiome_out -c celltype 

'''

##################################################
##################################################
########## Run pipeline
##################################################
##################################################
if __name__ == '__main__':
	cmdline.run(options)
print('Done!')
