#################################################################
#################################################################
############### TF-PerturbSeq - bulk RNA-Seq - Python Support ############
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

#############################################
########## 1. Load libraries
#############################################
##### 1. Python modules #####
import os
import re
import gzip
import pandas as pd
import numpy as np

##### 2. Custom modules #####
# Pipeline running

#############################################
########## 2. General Setup
#############################################
##### 1. Variables #####

#######################################################
#######################################################
########## S3. Kallisto
#######################################################
#######################################################

#############################################
########## 3. Gene counts, ARCHS4 build
#############################################

def aggregateKallistoArchs4(infiles, outfile):
	"""
	Sum one dataset's kallisto transcript counts (ARCHS4 build) to Ensembl 107 genes and reindex them to ARCHS4's own gene list, as
	archs4-census reprocessSampleFastq does, so the counts line up gene-for-gene with the ARCHS4 H5. Genes come from the FASTA headers the
	index was built from (">ENST... cdna chromosome:GRCh38:6:... gene:ENSG..."), versions stripped. Also writes a collapsed copy in which
	each gene on an alternate-haplotype or patch contig is summed onto the primary-assembly gene with the same symbol, when exactly one
	exists (e.g. the four alternate POU5F1 loci onto ENSG00000204531), since kallisto splits reads between such near-identical copies.

	Parameters:
	-----------
	infiles : list
		Per-sample abundance.tsv files (one folder per sample), the Ensembl 107 FASTA the index was built from, and ARCHS4's gene annotations
	outfile : str
		Gene x sample counts TSV; the collapsed copy is written beside it as -counts_collapsed.tsv
	"""

	# Split infiles
	abundance_files = [x for x in infiles if x.endswith('abundance.tsv')]
	fasta_file = [x for x in infiles if '.fastq.gz' in x][0]
	gene_file = [x for x in infiles if 'gene_annotations' in x][0]

	# Get transcript -> gene and gene -> chromosome from the FASTA headers
	header_pattern = re.compile(r'^>(\S+)\s.*chromosome:[^:]+:([^:]+):.*gene:(\S+)')
	transcript_to_gene, gene_to_chromosome = {}, {}
	with gzip.open(fasta_file, 'rt') as f:
		for line in f:
			if line.startswith('>'):
				match = header_pattern.match(line)
				if match:
					transcript_id, chromosome, gene_id = match.group(1).split('.')[0], match.group(2), match.group(3).split('.')[0]
					transcript_to_gene[transcript_id] = gene_id
					gene_to_chromosome[gene_id] = chromosome

	# Sum transcript counts per gene, one column per sample
	count_dict = {}
	for abundance_file in abundance_files:
		sample = os.path.basename(os.path.dirname(abundance_file))
		abundance_dataframe = pd.read_csv(abundance_file, sep='\t')
		abundance_dataframe['gene_id'] = abundance_dataframe['target_id'].str.split('.').str[0].map(transcript_to_gene)
		count_dict[sample] = abundance_dataframe.dropna(subset=['gene_id']).groupby('gene_id')['est_counts'].sum()

	# Reindex to ARCHS4's gene list, so a gene the index has no transcripts for, or with no reads, reads as 0
	gene_dataframe = pd.read_csv(gene_file, sep='\t', keep_default_na=False, na_values=[])
	count_dataframe = pd.DataFrame(count_dict).reindex(gene_dataframe['gene_id']).fillna(0)
	count_dataframe = count_dataframe[sorted(count_dataframe.columns)]

	# Get the primary-assembly gene for each alternate-haplotype or patch gene, by symbol, when exactly one exists
	primary_chromosomes = set([str(x) for x in range(1, 23)] + ['X', 'Y', 'MT'])
	gene_dataframe['primary'] = gene_dataframe['gene_id'].map(gene_to_chromosome).isin(primary_chromosomes)
	primary_dataframe = gene_dataframe[gene_dataframe['primary']].groupby('gene_name').filter(lambda x: len(x) == 1)
	symbol_to_primary = dict(zip(primary_dataframe['gene_name'], primary_dataframe['gene_id']))
	gene_dataframe['collapsed_id'] = np.where(gene_dataframe['primary'], gene_dataframe['gene_id'], gene_dataframe['gene_name'].map(symbol_to_primary))
	gene_dataframe['collapsed_id'] = gene_dataframe['collapsed_id'].fillna(gene_dataframe['gene_id'])

	# Collapse
	collapsed_dataframe = count_dataframe.groupby(gene_dataframe.set_index('gene_id')['collapsed_id'].reindex(count_dataframe.index).values).sum()
	collapsed_dataframe.index.name = 'gene_id'

	# Write
	count_dataframe.round().astype(np.uint32).reset_index().to_csv(outfile, sep='\t', index=False)
	collapsed_dataframe.round().astype(np.uint32).reset_index().to_csv(outfile.replace('-counts.tsv', '-counts_collapsed.tsv'), sep='\t', index=False)
	print(f'[aggregateKallistoArchs4] {len(abundance_files)} samples, {len(count_dataframe):,} genes, {len(collapsed_dataframe):,} after collapsing -> {outfile}')

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################