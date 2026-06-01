#################################################################
#################################################################
############### Hotspot modules - Python Support ############
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

#############################################
########## 1. Load libraries
#############################################
##### 1. Python modules #####
import pickle
import pandas as pd
# import numpy as np

##### 2. Custom modules #####
# Pipeline running

#############################################
########## 2. General Setup
#############################################
##### 1. Variables #####

#######################################################
#######################################################
########## S1. Hotspot gene modules
#######################################################
#######################################################

#############################################
########## 1. Get hotspot modules
#############################################

def getHotspotModules(infile, outfile, additional_params):
	"""
	Generate hotspot gene modules from a pickled hotspot object.

	Parameters:
	-----------
	infile : str
		Path to the pickled hotspot object file
	outfile : str
		Path to save the module assignments CSV file
	additional_params : dict
		Dictionary containing 'min_gene_threshold' and 'core_only' parameters
	"""
	import numpy as np
	import matplotlib
	matplotlib.use('Agg')

	print(f"[getHotspotModules] Starting module generation...")
	print(f"[getHotspotModules] Input file: {infile}")
	print(f"[getHotspotModules] Output file: {outfile}")

	# Extract and validate parameters
	min_gene_threshold = additional_params['min_gene_threshold']
	core_only = additional_params['core_only']
	print(f"[getHotspotModules] Parameters - min_gene_threshold: {min_gene_threshold}, core_only: {core_only}")

	# Load hotspot object from pickle file
	print(f"[getHotspotModules] Loading hotspot object from {infile}...")
	with open(infile, 'rb') as f:
		hs = pickle.load(f)

	# Create modules using specified parameters
	print(f"[getHotspotModules] Creating modules with parameters...")
	hs.create_modules(min_gene_threshold=min_gene_threshold, core_only=core_only)

	# Plot local correlations and save as PNG
	out_png = outfile.replace('.csv', '.png')
	print(f"[getHotspotModules] Plotting local correlations to {out_png}...")
	import matplotlib.pyplot as plt
	abs_vmax = 25 if 'DE' in outfile else 10
	hs.plot_local_correlations(vmin=-abs_vmax, vmax=abs_vmax)
	fig = plt.gcf()
	fig.savefig(out_png, bbox_inches='tight', dpi=150)
	plt.close(fig)
	print(f"[getHotspotModules] Plot saved successfully")

	# Save gene order
	print(f"[getHotspotModules] Saving gene order to {outfile.replace('.csv', '_gene_order.csv')}...")
	from scipy.cluster.hierarchy import leaves_list
	ii = leaves_list(hs.linkage)  # integer indices in dendrogram order
	gene_order = hs.local_correlation_z.index[ii]
	pd.Series(gene_order, name="gene").to_csv(outfile.replace('.csv', '_gene_order.csv'), index=False)
	print(f"[getHotspotModules] Gene order saved successfully")

	# Save module assignments to CSV file
	print(f"[getHotspotModules] Saving module assignments to {outfile}...")
	modules_df = hs.modules.reset_index()
	modules_df.rename(columns={'index': 'gene_name', 'Module': 'module'}, inplace=True)
	modules_df['module'] = 'module_' + modules_df['module'].astype(str)
	modules_df = modules_df.set_index('gene_name').loc[gene_order].reset_index()
	modules_df.to_csv(outfile, index=False)
	print(f"[getHotspotModules] Module assignments saved successfully")

#######################################################
#######################################################
########## S2. Extract Z matrix
#######################################################
#######################################################

#############################################
########## 1. Get Z matrix
#############################################

def getZMatrix(infile, outfile):

	# Load hotspot object
	with open(infile, 'rb') as f:
		hs = pickle.load(f)

	# Extract Z matrix
	z_matrix_dataframe = pd.DataFrame(hs.local_correlation_z).reset_index()

	# Write to parquet
	z_matrix_dataframe.to_parquet(outfile)

#######################################################
#######################################################
########## S.
#######################################################
#######################################################

#############################################
########## .
#############################################