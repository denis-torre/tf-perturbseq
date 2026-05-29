#################################################################
#################################################################
############### TF PerturbSeq Regression - Python Support ############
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
from sklearn.metrics import pairwise_distances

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
########## 1. 
#############################################

def getGuideCorrelations(infiles, outfile):

    # Read regression coefficient matrix (gRNAs x genes)
    coef_dataframe = pd.read_hdf(infiles[0], 'coefs')

    # Read active guides
    active_guides = sorted(pd.read_csv(infiles[1])['gRNA_id'].tolist())

    # Filter coefficient matrix to include only active guides
    coef_dataframe = coef_dataframe.loc[active_guides]

    # Compute pairwise correlations between active guides (rows)
    distance_dataframe = pd.DataFrame(
        1 - pairwise_distances(coef_dataframe, metric='correlation'),
        index=coef_dataframe.index,
        columns=coef_dataframe.index
    )

    # Set diagonal to 0
    np.fill_diagonal(distance_dataframe.values, 0)

    # Write to CSV
    distance_dataframe.to_csv(outfile)

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################