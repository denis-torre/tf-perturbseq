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

#############################################
########## 2. Calculate expected expressed TFs
#############################################

get_expected_expressed_tfs <- function(infiles, outfile, additional_params) {

    # Parse parameters (arrive as character strings from CLI)
    nr_tfs          <- as.integer(additional_params[1])
    umi_cutoff      <- as.numeric(additional_params[2])
    nr_permutations <- as.integer(additional_params[3])
    depth_target    <- as.integer(additional_params[4])
    cat(glue('Parameters: nr_tfs={nr_tfs}, umi_cutoff={umi_cutoff}, nr_permutations={nr_permutations}, depth_target={depth_target}\n'))

    # Load AnnData
    adata      <- anndata::read_h5ad(infiles[1])
    gene_names <- adata$var_names

    # Load TF mapping; intersect scanpy_name with genes present in this adata
    # (split adatas may have fewer genes than the merged adata used to build the mapping)
    tf_mapping    <- fread(infiles[2], sep='\t')
    tf_gene_names <- unique(tf_mapping$scanpy_name)
    tf_gene_names <- tf_gene_names[tf_gene_names %in% gene_names]
    cat(glue('{length(tf_gene_names)} TFs found in AnnData gene list\n'))

    # Extract expression matrix — prefer raw counts layer over potentially normalized X
    if ('counts' %in% names(adata$layers)) {
        expr_matrix <- as.matrix(adata$layers[['counts']])
    } else {
        cat('Warning: "counts" layer not found, falling back to adata$X\n')
        expr_matrix <- as.matrix(adata$X)
    }

    # Subset to TF columns
    tf_col_indices <- which(gene_names %in% tf_gene_names)
    tf_matrix      <- expr_matrix[, tf_col_indices, drop=FALSE]
    cat(glue('{nrow(tf_matrix)} cells x {ncol(tf_matrix)} TFs extracted\n'))

    # Set seed before any random operations for full reproducibility
    set.seed(42)

    # Equalize sequencing depth via binomial downsampling
    # Multinomial subsampling to depth_target induces Binomial marginals per gene:
    #   downsampled[i,j] ~ Binomial(depth_target, count[i,j] / total_depth[i])
    # Uses obs$total_counts (pre-computed by scanpy) so only the TF submatrix is needed
    if (depth_target > 0L) {
        cell_depths    <- as.integer(adata$obs$total_counts)
        downsample_mask <- cell_depths >= depth_target
        cat(glue('{sum(!downsample_mask)} of {length(cell_depths)} cells below target depth ({depth_target} UMIs) — kept as-is\n'))
        if (any(downsample_mask)) {
            for (j in seq_len(ncol(tf_matrix))) {
                probs <- tf_matrix[downsample_mask, j] / cell_depths[downsample_mask]
                tf_matrix[downsample_mask, j] <- rbinom(sum(downsample_mask), size=depth_target, prob=probs)
            }
        }
        cat(glue('Downsampled {sum(downsample_mask)} cells to {depth_target} UMIs\n'))
    }

    # Binarize: TRUE if UMI >= umi_cutoff
    tf_binary <- tf_matrix >= umi_cutoff
    cat(glue('{nrow(tf_binary)} cells x {ncol(tf_binary)} TFs in binary matrix\n'))

    # Run permutations: each iteration samples nr_tfs TFs and counts how many are expressed per cell
    cat(glue('Running {nr_permutations} permutations...\n'))
    permutation_matrix <- sapply(seq_len(nr_permutations), function(i) {
        sampled_cols <- sample.int(ncol(tf_binary), size=nr_tfs, replace=FALSE)
        rowSums(tf_binary[, sampled_cols, drop=FALSE])
    })
    # permutation_matrix: n_cells x nr_permutations integer matrix (values 0..nr_tfs)

    # Aggregate into a probability distribution over all cells and permutations
    all_counts  <- as.vector(permutation_matrix)
    # tabulate with +1L offset maps 0->bin1, ..., nr_tfs->bin(nr_tfs+1); nbins ensures zero-fill
    count_table <- tabulate(all_counts + 1L, nbins=nr_tfs + 1L)

    result_dataframe <- data.frame(
        n_expressed = 0:nr_tfs,
        count       = count_table,
        probability = count_table / length(all_counts)
    )

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}



#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################