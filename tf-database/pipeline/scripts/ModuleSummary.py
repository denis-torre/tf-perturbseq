#################################################################
#################################################################
############### TF-PerturbSeq database - Module Summary ########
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
import os

#############################################
########## 2. Module summary
#############################################

def prepare_module_summary(infiles, outfile):

	# Unpack inputs
	module_table_file, gene_module_file, go_enrichment_file, \
	tf_enrichment_file, pub_count_file, dataset_table_file, gene_table_file = infiles

	# Read tables
	module_df   = pd.read_csv(module_table_file,   sep='\t')
	gene_mod_df = pd.read_csv(gene_module_file,    sep='\t')
	go_enr_df   = pd.read_csv(go_enrichment_file,  sep='\t')
	tf_enr_df   = pd.read_csv(tf_enrichment_file,  sep='\t')
	pub_df      = pd.read_csv(pub_count_file,      sep='\t')
	dataset_df  = pd.read_csv(dataset_table_file,  sep='\t')[['dataset_id', 'tf_gene_name']]
	gene_df     = pd.read_csv(gene_table_file,     sep='\t')[['gene_id', 'gene_name']]

	# --- 1. Top 5 genes by publication count ---
	gm = gene_mod_df[['gene_id', 'module_id']].dropna(subset=['gene_id'])
	gm = gm.merge(pub_df, on='gene_id', how='inner')
	gm = gm.merge(gene_df, on='gene_id', how='left')
	gm = gm.sort_values(['module_id', 'publication_count'], ascending=[True, False])
	top5_genes = gm.groupby('module_id').head(5)
	top_pub_genes = (
		top5_genes
		.sort_values(['module_id', 'publication_count'], ascending=[True, False])
		.groupby('module_id')
		.apply(lambda x: ', '.join(
			f"{r['gene_name']} ({int(r['publication_count'])})"
			for _, r in x.iterrows()
		))
		.reset_index(name='top_pub_genes')
	)

	# --- 2. Top 5 TFs by enrichment odds ratio ---
	tf_sig = tf_enr_df[
		(tf_enr_df['padj_fisher'] < 0.05) &
		tf_enr_df['module_id'].notna() &
		tf_enr_df['dataset_id'].notna()
	].copy()
	tf_sig = tf_sig.merge(dataset_df, on='dataset_id', how='left')
	tf_sig = tf_sig.dropna(subset=['tf_gene_name'])
	# Best OR per (module_id, tf_gene_name) across datasets/conditions
	tf_best = (
		tf_sig
		.groupby(['module_id', 'tf_gene_name'])['OR']
		.max()
		.reset_index()
	)
	tf_best = tf_best.sort_values(['module_id', 'OR'], ascending=[True, False])
	top_tfs = (
		tf_best.groupby('module_id')
		.head(5)
		.groupby('module_id')['tf_gene_name']
		.apply(lambda x: ', '.join(x.tolist()))
		.reset_index(name='top_tfs')
	)

	# --- 3. Non-redundant enriched pathways ---
	go_sig = go_enr_df[
		(go_enr_df['p_value'] < 0.05) &
		(go_enr_df['intersection_size'] >= 5) &
		(go_enr_df['term_size'] <= 500)
	].copy()
	go_sig = go_sig.sort_values(['module_id', 'source', 'p_value'])
	# Top 3 per (module_id, source), then cap at 15 total per module
	go_top3 = go_sig.groupby(['module_id', 'source']).head(3)
	go_top3 = go_top3.sort_values(['module_id', 'p_value'])
	go_capped = go_top3.groupby('module_id').head(15)
	enriched_terms = (
		go_capped
		.groupby('module_id')
		.apply(lambda x: '; '.join(
			f"{r['term_name']} [{r['source']}] (p={r['p_value']:.2e})"
			for _, r in x.iterrows()
		))
		.reset_index(name='enriched_terms')
	)

	# --- Assemble output ---
	result = (
		module_df
		.merge(top_pub_genes,  on='module_id', how='left')
		.merge(top_tfs,        on='module_id', how='left')
		.merge(enriched_terms, on='module_id', how='left')
	)
	result['top_pub_genes']  = result['top_pub_genes'].fillna('')
	result['top_tfs']        = result['top_tfs'].fillna('')
	result['enriched_terms'] = result['enriched_terms'].fillna('')

	os.makedirs(os.path.dirname(os.path.abspath(outfile)), exist_ok=True)
	result.to_csv(outfile, sep='\t', index=False)
