#################################################################
#################################################################
############### Time-course scRNA-Seq data - R Support #################
#################################################################
#################################################################

#############################################
########## 1. Load libraries
#############################################
##### 1. General support #####
suppressPackageStartupMessages(require(data.table))
suppressPackageStartupMessages(require(dplyr))
suppressPackageStartupMessages(require(tibble))
suppressPackageStartupMessages(require(glue))
suppressPackageStartupMessages(require(tidyr))

##### 2. Other libraries #####

#######################################################
#######################################################
########## S1. 
#######################################################
#######################################################

#############################################
########## 1. 
#############################################

map_tf_names <- function(infiles, outfile) {

    # Extract gene names from the h5ad file using anndata
    anndata_gene_names <- anndata::read_h5ad(infiles[1])$var_names

    # Extract unique TF gene names from regression coefficients HDF5 file
    tf_gene_names <- unique(gsub('(.*?)_.*', '\\1', rhdf5::h5read(infiles[2], 'coefs/axis1')))

    # Read HGNC dataframe
    hgnc_dataframe <- fread(infiles[3], sep='\t')

    # Split synonyms
    synonym_dataframe <- hgnc_dataframe %>%
        select(hgnc_id, symbol, alias_symbol) %>%
        separate_rows(alias_symbol, sep = '\\|') %>%
        pivot_longer(-hgnc_id) %>% 
        select(hgnc_id, gene_name = value) %>%
        filter(gene_name != '') %>%
        distinct

    # Step 1: Direct match - TF names found verbatim in scanpy gene list
    direct_match_dataframe <- data.frame(tf_name = tf_gene_names) %>%
        filter(tf_name %in% anndata_gene_names) %>%
        mutate(scanpy_name = tf_name, match_type = 'direct')

    cat(glue::glue('{nrow(direct_match_dataframe)} of {length(tf_gene_names)} TFs matched directly\n'))

    # Step 2: HGNC synonym match for TFs not directly found in scanpy
    unmatched_tf_names <- tf_gene_names[!tf_gene_names %in% direct_match_dataframe$tf_name]

    # Get hgnc IDs for scanpy genes that have an HGNC entry
    scanpy_hgnc_dataframe <- data.frame(scanpy_name = anndata_gene_names) %>%
        left_join(synonym_dataframe, by = c('scanpy_name' = 'gene_name')) %>%
        filter(!is.na(hgnc_id))

    # Match unmatched TFs to scanpy genes via HGNC synonyms
    hgnc_match_dataframe <- data.frame(tf_name = unmatched_tf_names) %>%
        left_join(synonym_dataframe, by = c('tf_name' = 'gene_name')) %>%
        filter(!is.na(hgnc_id)) %>%
        inner_join(scanpy_hgnc_dataframe, by = 'hgnc_id') %>%
        select(tf_name, scanpy_name, hgnc_id) %>%
        distinct %>%
        mutate(match_type = 'hgnc')

    cat(glue::glue('{length(unique(hgnc_match_dataframe$tf_name))} of {length(unmatched_tf_names)} unmatched TFs resolved via HGNC\n'))

    # Combine direct and HGNC matches into unified match table
    merged_matching_dataframe <- bind_rows(
        direct_match_dataframe %>%
            mutate(hgnc_id = NA_character_) %>%
            select(tf_name, scanpy_name, hgnc_id, match_type),
        hgnc_match_dataframe %>%
            select(tf_name, scanpy_name, hgnc_id, match_type)
    )

    # Keep existing object name for downstream cells
    tf_scanpy_match_dataframe <- merged_matching_dataframe

    # Report overall coverage
    n_matched <- length(unique(tf_scanpy_match_dataframe$tf_name))
    cat(glue::glue(
        '{n_matched} of {length(tf_gene_names)} TFs matched ({round(100*n_matched/length(tf_gene_names), 1)}%)\n',
        '  direct: {nrow(direct_match_dataframe)}\n',
        '  via HGNC: {length(unique(hgnc_match_dataframe$tf_name))}\n',
        '  unmatched: {length(tf_gene_names) - n_matched}'
    ))

    # Write
    fwrite(tf_scanpy_match_dataframe, outfile, sep='\t')
    
}


#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################