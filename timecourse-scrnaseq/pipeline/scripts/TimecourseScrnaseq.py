#################################################################
#################################################################
############### Time-course scRNA-Seq data - Python Support ############
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

#############################################
########## 1. Load libraries
#############################################
##### 1. Python modules #####
import pandas as pd
import numpy as np
import scanpy as sc
import anndata as ad
import matplotlib.pyplot as plt
import json
import os
import sys

##### 2. Custom modules #####
# Pipeline running

#############################################
########## 2. General Setup
#############################################
##### 1. Variables #####

#######################################################
#######################################################
########## S1. 
#######################################################
#######################################################

#############################################
########## 1. Filter
#############################################

def filterCells(infiles, outfile):

    # Read
    adata = ad.read_h5ad(infiles[0])

    # Get stage
    stage = infiles[0].split('/')[-3]

    # Read parameters
    with open(infiles[1], 'r') as openfile:
        filter_dict = json.load(openfile)

    # Get specific filters
    stage_filter_dict = filter_dict[stage]

    # Get conditions
    conditions = (
        (adata.obs['total_counts'] >= stage_filter_dict['total_counts'][0]) & (adata.obs['total_counts'] <= stage_filter_dict['total_counts'][1]) &
        (adata.obs['n_genes_by_counts'] >= stage_filter_dict['n_genes_by_counts'][0]) & (adata.obs['n_genes_by_counts'] <= stage_filter_dict['n_genes_by_counts'][1]) &
        (adata.obs['pct_counts_mt'] >= stage_filter_dict['pct_counts_mt'][0]) & (adata.obs['pct_counts_mt'] <= stage_filter_dict['pct_counts_mt'][1])
    )

    # Filter the data
    adata_filtered = adata[conditions].copy()

    # Filter genes
    sc.pp.filter_genes(adata_filtered, min_cells=3)
    sc.pp.filter_genes(adata_filtered, min_counts=3)

    # QC
    sc.pp.calculate_qc_metrics(adata_filtered, qc_vars=["mt", "ribo"], inplace=True, log1p=True)

    # Write
    adata_filtered.write(outfile)

    # Create the plots
    fig, axes = plt.subplots(1, 3, figsize=(21, 6))

    find_dip_and_plot(adata_filtered.obs['total_counts'].values, axes[0], 'Distribution of total_counts', 'total_counts', 'skyblue')
    find_dip_and_plot(adata_filtered.obs['n_genes_by_counts'].values, axes[1], 'Distribution of n_genes_by_counts', 'n_genes_by_counts', 'lightgreen')
    find_dip_and_plot(adata_filtered.obs['pct_counts_mt'].values, axes[2], 'Distribution of pct_counts_mt', 'pct_counts_mt', 'lightcoral', show_dips=False)

    # Add a shared title for the plots
    fig.suptitle('Distribution of RNA Metrics with Local Minima', fontsize=16)

    plt.tight_layout(rect=[0, 0, 1, 1])  # Adjust layout to make room for the title

    # Save the figure to a PDF file
    plt.savefig(outfile.replace('.h5ad', '-qc.pdf'))

#############################################
########## 2. Merge timepoints
#############################################

def mergeTimepoints(infiles, outfile):

    # Initialize list
    adata_list = []

    # Loop
    for infile in infiles:

        # Read
        adata = ad.read_h5ad(infile)

        # Append
        adata_list.append(adata)

    # Merge the anndata objects into a single object
    merged_anndata = ad.concat(adata_list, join='inner')

    # Export
    merged_anndata.write(outfile)

    # Create the plots
    fig, axes = plt.subplots(1, 3, figsize=(21, 6))

    find_dip_and_plot(merged_anndata.obs['total_counts'].values, axes[0], 'Distribution of total_counts', 'total_counts', 'skyblue')
    find_dip_and_plot(merged_anndata.obs['n_genes_by_counts'].values, axes[1], 'Distribution of n_genes_by_counts', 'n_genes_by_counts', 'lightgreen')
    find_dip_and_plot(merged_anndata.obs['pct_counts_mt'].values, axes[2], 'Distribution of pct_counts_mt', 'pct_counts_mt', 'lightcoral', show_dips=False)

    # Add a shared title for the plots
    fig.suptitle('Distribution of RNA Metrics with Local Minima', fontsize=16)

    plt.tight_layout(rect=[0, 0, 1, 1])  # Adjust layout to make room for the title

    # Save the figure to a PDF file
    plt.savefig(outfile.replace('.h5ad', '-qc.pdf'))

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################