#################################################################
#################################################################
############### GSEA scores - Python Support ############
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
import glob
import json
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
########## S2. GSEA
#######################################################
#######################################################

#############################################
########## 1. fgsea
#############################################

def approvedComparisons(review_dir):

    # Comparison IDs of every approved series in the archs4-census review files
    comparison_ids = []
    for review_file in sorted(glob.glob(f'{review_dir}/archs4-*.json')):
        with open(review_file) as openfile:
            doc = json.load(openfile)
        if doc['status'] == 'approved':
            comparison_ids += [x['id'] for x in doc['comparisons']]
    return comparison_ids

def primedLofComparisons(review_dir):

    # Primed loss-of-function comparisons of approved series, with the review file each comes from
    comparison_dict = {}
    for review_file in sorted(glob.glob(f'{review_dir}/archs4-*.json')):
        with open(review_file) as openfile:
            doc = json.load(openfile)
        if doc['status'] == 'approved':
            for x in doc['comparisons']:
                if x.get('primed_lof', False):
                    comparison_dict[x['id']] = review_file
    return comparison_dict

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################