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
import seaborn as sns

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
########## 0. Helper function
#############################################

def find_dip_and_plot(data, ax, title, xlabel, color, show_dips=True):

    # Import
    from scipy.ndimage import gaussian_filter1d
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks
    from adjustText import adjust_text

    # Calculate histogram
    hist, bin_edges = np.histogram(data, bins=50)

    # Smooth the histogram
    smoothed_hist = gaussian_filter1d(hist, sigma=2)

    if show_dips:
        # Find peaks (local maxima) in the negative smoothed histogram
        inverted_hist = -smoothed_hist
        peaks, _ = find_peaks(inverted_hist)

        # Identify the dip (local minimum)
        dip_bins = bin_edges[peaks]
        dip_values = hist[peaks]

    # Plot the histogram and optionally the identified dips
    sns.histplot(data, bins=50, color=color, edgecolor='black', ax=ax)

    if show_dips:
        ax.plot(dip_bins, dip_values, 'ro', label='Local Minima (Dips)')
        
        # Create text labels for the dips
        texts = []
        for dip_bin, dip_value in zip(dip_bins, dip_values):
            texts.append(ax.text(dip_bin, dip_value, f'{dip_bin:.0f}', color='red', ha='center', va='bottom',
                                bbox=dict(facecolor='white', edgecolor='black', boxstyle='round,pad=0.3')))
        
        # Adjust text labels to avoid overlap
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle='->', color='black'))

    ax.set_xlabel(xlabel)
    ax.set_ylabel('Frequency')
    ax.set_title(title)
    if show_dips:
        ax.legend()
        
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

#############################################
########## 3. Run basic scanpy
#############################################

def runScanpy(infiles, outfile):

    # Import
    from matplotlib.backends.backend_pdf import PdfPages

    # Read data
    print('Loading data...')
    adata = ad.read_h5ad(infiles[0])

    # Read cell cycle genes
    cell_cycle_dataframe = pd.read_table(infiles[1])

    # Read msigdb genes
    msigdb_dataframe = pd.read_table(infiles[2])

    # Saving count data
    adata.layers["counts"] = adata.X.copy()

    # Saving raw data (as described in SCENIC+ protocol)
    adata.raw = adata

    # Normalizing to median total counts
    print('sc.pp.normalize_total(adata)')
    sc.pp.normalize_total(adata)

    # Logarithmize the data
    print('sc.pp.log1p(adata)')
    sc.pp.log1p(adata)

    # Find highly variable genes
    print('sc.pp.highly_variable_genes(adata, n_top_genes=2000)')
    sc.pp.highly_variable_genes(adata, n_top_genes=3000)

    # Run PCA
    print('sc.tl.pca(adata)')
    sc.tl.pca(adata)

    # Get neighbors
    print('sc.pp.neighbors(adata)')
    sc.pp.neighbors(adata)

    # Calculate umap
    print('sc.tl.umap(adata)')
    sc.tl.umap(adata)

    # Cluster
    print('sc.tl.leiden(adata, flavor="igraph", n_iterations=2)')
    sc.tl.leiden(adata, flavor="igraph", n_iterations=2)

    # Cell cycle scoring
    print('Cell cycle scores...')
    cell_cycle_genes = cell_cycle_dataframe.groupby('stage')['gene_name'].apply(list).to_dict()
    sc.tl.score_genes_cell_cycle(adata, s_genes=cell_cycle_genes['s.genes'], g2m_genes=cell_cycle_genes['g2m.genes'])

    # Msigdb scoring
    print('Msigdb scores...')
    # Get msigdb gene sets
    msigdb_dataframe = msigdb_dataframe[msigdb_dataframe['gene_symbol'].isin(adata.var_names)]
    msigdb_genes = msigdb_dataframe.groupby('gs_name')['gene_symbol'].apply(list).to_dict()

    # Loop
    for geneset_name, genes in msigdb_genes.items():
        sc.tl.score_genes(adata, gene_list=genes, score_name=geneset_name)
        
    # Save
    print('Saving...')
    adata.write(outfile)
    # adata.write_loom(outfile.replace('.h5ad', '.loom'), write_obsm_varm=True)
    # adata.to_df().to_csv(outfile.replace('.h5ad', '.csv'))

    # Create a PdfPages object
    print('Plotting...')
    with PdfPages(outfile.replace('.h5ad', '-plots.pdf')) as pdf:

        # Highly variable genes
        sc.pl.highly_variable_genes(adata, show=False)
        pdf.savefig()
        plt.close()

        # PCA
        sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True, show=False)
        pdf.savefig()
        plt.close()

        # UMAP
        # sc.pl.umap(adata, color=["S_score", "G2M_score", "phase"], show=False)
        # pdf.savefig()
        # plt.close()

        # UMAP
        sc.pl.umap(adata, color=["S_score"], color_map='Blues', show=False)
        pdf.savefig()
        plt.close()

        # UMAP and gene scores
        sc.pl.umap(adata, color=["G2M_score"], color_map='Reds', show=False)
        pdf.savefig()
        plt.close()

        # UMAP and gene scores
        sc.pl.umap(adata, color=["phase"], palette=('#4daf4a', '#e41a1c', '#377eb8'), show=False)
        pdf.savefig()
        plt.close()

        # UMAP and gene scores
        sc.pl.umap(adata, color=["timepoint"], show=False)
        pdf.savefig()
        plt.close()

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################