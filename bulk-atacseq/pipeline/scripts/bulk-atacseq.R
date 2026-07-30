#################################################################
#################################################################
############### TF-PerturbSeq - bulk ATAC-Seq analysis - R Support #################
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
########## 6. Consensus peaks
#############################################

get_consensus_peaks <- function(infiles, outfile) {

    # Library
    require(GenomicRanges)

    # Read all narrowPeak files
    peak_list <- lapply(infiles, function(file) {
        rtracklayer::import(file, format = "narrowPeak")
    })

    # Combine all peaks into one GRanges object
    all_peaks <- do.call(c, peak_list)

    # Create consensus peak set by reducing overlapping peaks
    consensus_peaks <- reduce(all_peaks)

    # Rename each peak with a numbered ID
    names(consensus_peaks) <- paste0("ESC_DE_peak_", seq_along(consensus_peaks))

    # Write consensus peaks to BED file
    rtracklayer::export(consensus_peaks, outfile, format = "bed")

    # Also save to SAF
    consensus_peaks_df <- as.data.frame(consensus_peaks) %>%
        rownames_to_column('GeneID') %>%
        dplyr::rename('Chr'='seqnames', 'Start'='start', 'End'='end') %>%
        dplyr::select(GeneID, Chr, Start, End) %>%
        mutate(Strand='.')
    fwrite(consensus_peaks_df, gsub('.bed', '.saf', outfile), sep='\t')

}

#############################################
########## 7. Count matrix
#############################################

create_count_matrix <- function(infiles, outfile) {

    require(DESeq2)

    # Read each featureCounts file and extract the count column
    count_list <- lapply(infiles, function(f) {
        sample_name <- sub('_peak_counts\\.txt$', '', basename(f))
        data.table::fread(f, sep = '\t', skip = 1) %>%
            dplyr::select(Geneid, count = last_col()) %>%
            dplyr::rename(!!sample_name := count)
    })

    # Merge all samples into a single count matrix
    count_matrix_dataframe <- Reduce(function(a, b) full_join(a, b, by = 'Geneid'), count_list)

    # Convert to numeric matrix with peak IDs as rownames
    count_matrix <- count_matrix_dataframe %>%
        column_to_rownames('Geneid') %>%
        as.matrix()
    storage.mode(count_matrix) <- 'integer'

    # Build sample metadata from column names
    sample_metadata_dataframe <- data.frame(
            sample_name = colnames(count_matrix)
        ) %>%
        mutate(
            condition   = sub('_\\d+$', '', sample_name),
            timepoint   = sub('^.*_(\\d+h)_\\d+$', '\\1', sample_name),
            replicate   = sub('^.*_(\\d+)$', '\\1', sample_name)
        ) %>%
        column_to_rownames('sample_name')

    # Create DESeq2 object
    dds <- DESeqDataSetFromMatrix(
        countData = count_matrix,
        colData   = sample_metadata_dataframe,
        design    = ~ condition
    )

    # Filter low-count peaks (keep peaks with >= 10 counts in at least 2 samples)
    keep <- rowSums(counts(dds) >= 10) >= 2
    dds  <- dds[keep, ]

    # Run DESeq2 normalisation
    dds <- estimateSizeFactors(dds)

    # Compute variance-stabilising transformation for exploratory analysis
    vst_object <- vst(dds, blind = TRUE)

    # Write normalised counts to TSV
    normalised_counts_dataframe <- counts(dds, normalized = TRUE) %>%
        as.data.frame() %>%
        rownames_to_column('peak_id')
    data.table::fwrite(normalised_counts_dataframe, gsub('\\.rda$', '_normalised_counts.tsv', outfile), sep = '\t')

    # Save objects to RDA
    save(count_matrix, sample_metadata_dataframe, dds, vst_object, file = outfile)

}

#######################################################
#######################################################
########## S2. Peak clustering
#######################################################
#######################################################

#############################################
########## 1. Prepare clustering data
#############################################

prepare_atac_clustering_data <- function(infile, outfile, additional_params) {

    require(DESeq2)

    # Parse variance percentile
    var_percentile      <- as.numeric(additional_params[1])
    var_quantile_cutoff <- 1 - var_percentile
    message(glue('Selecting top {var_percentile*100}% most variable peaks (quantile cutoff = {var_quantile_cutoff})'))

    # Load DESeq2 objects
    load(infile)  # loads: count_matrix, sample_metadata_dataframe, dds, vst_object

    # Extract VST matrix
    vst_mat <- assay(vst_object)

    # Variance filter: keep top var_percentile fraction of peaks
    peak_vars    <- apply(vst_mat, 1, var)
    vst_filtered <- vst_mat[peak_vars > quantile(peak_vars, var_quantile_cutoff), ]
    message(glue('{nrow(vst_filtered)} peaks retained after variance filter'))

    # Build per-condition mean accessibility matrix (peaks x timepoints)
    conditions <- levels(factor(dds$condition))
    mean_mat <- sapply(conditions, function(cond) {
        cols <- colnames(vst_filtered)[dds$condition == cond]
        rowMeans(vst_filtered[, cols, drop = FALSE])
    })

    # Order columns by timepoint
    tp_order <- order(as.numeric(sub('.*_(\\d+)h$', '\\1', conditions)))
    mean_mat <- mean_mat[, tp_order, drop = FALSE]

    # Z-score each peak across timepoints
    zscore_mat <- t(scale(t(mean_mat)))

    # Remove peaks with zero variance across timepoints
    keep_peaks <- rowSums(is.na(zscore_mat)) == 0
    zscore_mat <- zscore_mat[keep_peaks, , drop = FALSE]
    message(glue('{nrow(zscore_mat)} peaks retained after removing zero-variance peaks'))

    # Save
    result <- list(
        zscore_mat     = zscore_mat,
        vst_mean_mat   = mean_mat[keep_peaks, , drop = FALSE],
        sig_peaks      = rownames(zscore_mat),
        var_percentile = var_percentile
    )
    saveRDS(result, outfile)

}

#############################################
########## 2. Run Mfuzz
#############################################

run_atac_mfuzz <- function(infile, outfile) {

    suppressPackageStartupMessages(require(Mfuzz))
    suppressPackageStartupMessages(require(ggplot2))
    suppressPackageStartupMessages(require(patchwork))

    # Load data
    data_list  <- readRDS(infile)
    zscore_mat <- data_list$zscore_mat
    timepoints <- colnames(zscore_mat)

    # Convert to ExpressionSet
    eset     <- new('ExpressionSet', exprs = zscore_mat)
    eset_std <- standardise(eset)

    # Estimate fuzzification parameter m
    m_val <- mestimate(eset_std)
    message(glue('Fuzzification parameter m = {round(m_val, 3)}'))

    # Run Mfuzz for k = 3..25
    k_range <- 3:25
    set.seed(42)

    cluster_list  <- vector('list', length(k_range))
    names(cluster_list) <- as.character(k_range)
    wcv_values    <- numeric(length(k_range))
    names(wcv_values) <- as.character(k_range)
    dmin_values   <- numeric(length(k_range))
    names(dmin_values) <- as.character(k_range)

    for (k in k_range) {
        message(glue('Running Mfuzz k = {k}'))
        cl <- mfuzz(eset_std, c = k, m = m_val)
        cluster_list[[as.character(k)]] <- cl
        wcv_values[[as.character(k)]]   <- sum(cl$withinerror)
        dmin_values[[as.character(k)]]  <- Dmin(eset_std, m = m_val, crange = k, repeats = 3, visu = FALSE)
    }

    # Save RDA
    mfuzz_result <- list(
        cluster_list   = cluster_list,
        wcv_values     = wcv_values,
        dmin_values    = dmin_values,
        m_val          = m_val,
        eset_std       = eset_std,
        timepoints     = timepoints,
        var_percentile = data_list$var_percentile
    )
    save(mfuzz_result, file = outfile)

    # Set up plot directory
    plot_dir <- file.path(dirname(outfile), 'plots')
    dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

    # ------------------------------------------------------------------ #
    # Elbow plot
    # ------------------------------------------------------------------ #
    wcv_dataframe <- data.frame(
        k    = k_range,
        wcv  = wcv_values,
        dmin = dmin_values
    )
    wcv_dataframe$delta_wcv  <- c(NA, diff(wcv_dataframe$wcv))
    wcv_dataframe$delta_dmin <- c(NA, diff(wcv_dataframe$dmin))

    wcv_plot <- ggplot(wcv_dataframe, aes(x = k, y = wcv)) +
        geom_line(colour = 'steelblue') + geom_point(colour = 'steelblue') +
        scale_x_continuous(breaks = k_range) +
        labs(title = 'Within-cluster variance', x = 'k', y = 'WCV') +
        theme_classic() + theme(plot.title = element_text(hjust = 0.5))

    dmin_plot <- ggplot(wcv_dataframe, aes(x = k, y = dmin)) +
        geom_line(colour = 'firebrick') + geom_point(colour = 'firebrick') +
        scale_x_continuous(breaks = k_range) +
        labs(title = 'Minimum centroid distance', x = 'k', y = 'Dmin') +
        theme_classic() + theme(plot.title = element_text(hjust = 0.5))

    ggsave(
        file.path(plot_dir, '00-elbow_plot.png'),
        wcv_plot / dmin_plot + plot_annotation(title = 'Mfuzz ATAC-seq peak clustering - elbow plots'),
        width = 8, height = 8
    )

    # ------------------------------------------------------------------ #
    # Per-k line plots: cluster centres + individual peak profiles
    # ------------------------------------------------------------------ #
    tp_numeric <- as.numeric(sub('.*_(\\d+)h$', '\\1', timepoints))
    tp_labels  <- paste0(tp_numeric, 'h')

    for (k in k_range) {
        cl                 <- cluster_list[[as.character(k)]]
        centres            <- cl$centers     # k x timepoints matrix
        membership         <- cl$membership  # peaks x k matrix
        cluster_assignment <- cl$cluster     # hard assignment per peak

        # Build long-format dataframe of peak profiles
        peak_profiles_dataframe <- as.data.frame(exprs(eset_std)) %>%
            rownames_to_column('peak_id') %>%
            pivot_longer(-peak_id, names_to = 'timepoint', values_to = 'zscore') %>%
            mutate(
                tp_numeric       = as.numeric(sub('.*_(\\d+)h$', '\\1', timepoint)),
                cluster          = cluster_assignment[peak_id],
                membership_score = membership[cbind(peak_id, as.character(cluster_assignment[peak_id]))]
            )

        # Build long-format dataframe of cluster centres
        centres_dataframe <- as.data.frame(centres) %>%
            rownames_to_column('cluster_id') %>%
            pivot_longer(-cluster_id, names_to = 'timepoint', values_to = 'zscore') %>%
            mutate(
                tp_numeric = as.numeric(sub('.*_(\\d+)h$', '\\1', timepoint)),
                cluster    = as.integer(sub('Cluster ', '', cluster_id))
            )

        # Count peaks per cluster for facet label
        cluster_sizes <- as.data.frame(table(cluster = cluster_assignment)) %>%
            mutate(
                cluster = as.integer(as.character(cluster)),
                label   = glue('Cluster {cluster}\n(n={Freq})')
            )

        peak_profiles_dataframe <- peak_profiles_dataframe %>%
            left_join(cluster_sizes, by = 'cluster')

        centres_dataframe <- centres_dataframe %>%
            left_join(cluster_sizes, by = 'cluster')

        # Subsample peaks for display if cluster is large (max 200 per cluster)
        sampled_peaks <- peak_profiles_dataframe %>%
            group_by(cluster) %>%
            summarise(peak_id = list(unique(peak_id)), .groups = 'drop') %>%
            rowwise() %>%
            mutate(peak_id = list(sample(peak_id, min(200, length(peak_id))))) %>%
            tidyr::unnest(peak_id) %>%
            pull(peak_id)

        peak_profiles_sub_dataframe <- peak_profiles_dataframe %>%
            filter(peak_id %in% sampled_peaks)

        n_cols <- ceiling(sqrt(k))

        # Plot
        profile_plot <- ggplot() +
            geom_line(
                data      = peak_profiles_sub_dataframe,
                aes(x = tp_numeric, y = zscore, group = peak_id, alpha = membership_score),
                colour    = 'steelblue', linewidth = 0.15
            ) +
            geom_line(
                data      = centres_dataframe,
                aes(x = tp_numeric, y = zscore),
                colour    = 'firebrick', linewidth = 1.2
            ) +
            geom_point(
                data   = centres_dataframe,
                aes(x = tp_numeric, y = zscore),
                colour = 'firebrick', size = 2
            ) +
            scale_x_continuous(breaks = tp_numeric, labels = tp_labels) +
            scale_alpha_continuous(range = c(0.05, 0.6), guide = 'none') +
            facet_wrap(~ label, ncol = n_cols) +
            labs(
                title = glue('Mfuzz ATAC-seq peak accessibility profiles - k = {k}'),
                x     = 'Timepoint',
                y     = 'Z-score'
            ) +
            theme_classic() +
            theme(
                plot.title  = element_text(hjust = 0.5),
                axis.text.x = element_text(angle = 45, hjust = 1),
                strip.text  = element_text(size = 8)
            )

        plot_height <- ceiling(k / n_cols) * 3 + 1
        plot_width  <- n_cols * 3 + 1

        ggsave(
            file.path(plot_dir, glue('{sprintf("%02d", k)}-mfuzz_k{k}_profiles.png')),
            profile_plot,
            width     = plot_width,
            height    = plot_height,
            dpi       = 200,
            limitsize = FALSE
        )
        message(glue('Saved profile plot for k = {k}'))
    }

    message('run_atac_mfuzz complete.')
}

#############################################
########## . 
#############################################

get_peak_gene_links <- function(infiles, outfile) {

    # Load
    library(GenomicRanges)

    # Read peaks
    peak_ranges <- rtracklayer::import(infiles[1])

    # Read TSS ranges
    tss_dataframe <- fread(infiles[2])

    # Read multiome ranges
    multiome_ranges <- rtracklayer::import(infiles[3])

    # Get TSS ranges
    tss_bp_window <- 10000
    tss_ranges <- tss_dataframe %>% 
        mutate(start=promoter_start - tss_bp_window, end=promoter_start + tss_bp_window) %>%
        dplyr::select(seqnames=promoter_seqnames, start, end, gene_id) %>%
        makeGRangesFromDataFrame(keep.extra.columns = TRUE)
        
    # Find all overlapping pairs between peaks and TSS ranges
    peak_tss_dataframe <- findOverlaps(peak_ranges, tss_ranges, ignore.strand = TRUE, type='any', select='all') %>%
        as.data.frame() %>%
        mutate(peak_name=peak_ranges[queryHits]$name, gene_id=tss_ranges[subjectHits]$gene_id) %>%
        select(peak_name, gene_id) %>%
        distinct %>%
        mutate(source='tss')

    # Find all overlapping pairs between peaks and multiome ranges
    peak_multiome_dataframe <- findOverlaps(peak_ranges, multiome_ranges, minoverlap = 100, ignore.strand = TRUE, type='any', select='all') %>%
        as.data.frame() %>%
        mutate(peak_name=peak_ranges[queryHits]$name, multiome_name=multiome_ranges[subjectHits]$name) %>%
        select(peak_name, multiome_name) %>%
        mutate(gene_id=gsub('(.*?)_.*', '\\1', multiome_name)) %>%
        select(peak_name, gene_id) %>%
        distinct %>%
        mutate(source='multiome')

    # Merge
    result_dataframe <- rbind(peak_tss_dataframe, peak_multiome_dataframe) %>% distinct

    # Save
    fwrite(result_dataframe, outfile, sep='\t')
}


#############################################
########## 3. Extract cluster membership
#############################################

get_atac_cluster_membership <- function(infile, outfile) {

    # Parse selected k from outfile name
    selected_k <- as.integer(sub('.*_k(\\d+)\\.tsv$', '\\1', basename(outfile)))

    # Load Mfuzz results
    load(infile)
    cl <- mfuzz_result$cluster_list[[as.character(selected_k)]]

    cluster_assignment <- cl$cluster
    membership         <- cl$membership
    peak_ids           <- names(cluster_assignment)

    # Build membership dataframe
    membership_dataframe <- data.frame(
        peak_id          = peak_ids,
        cluster          = as.integer(cluster_assignment),
        membership_score = membership[cbind(peak_ids, as.character(cluster_assignment))]
    ) %>%
        arrange(cluster, desc(membership_score))

    fwrite(membership_dataframe, outfile, sep = '\t')
    message(glue('Saved {nrow(membership_dataframe)} peaks for k = {selected_k}'))

}

#############################################
########## 6. Merge footprints
#############################################

get_footprint_peak_matching <- function(infile, outfile) {

    # Get infiles
    infiles <- Sys.glob(glue('{infile}/*/*/beds/*_bound.bed'))

    # Read all BED files, and extract motif-peak matches (motif in column 4, peak in column 10)
    motif_to_peak_dataframe <- lapply(infiles, function(x) {
        fread(x) %>% select(V4, V10) %>% distinct
    }) %>% bind_rows %>% distinct %>% rename(motif = V4, peak = V10)

    # Save
    fwrite(motif_to_peak_dataframe, outfile, sep = '\t')

}

#############################################
########## 7. Footprint enrichment per cluster
#############################################

get_footprint_enrichment <- function(infiles, outfile, additional_params) {

    # Parse selected_k from additional_params
    selected_k <- as.integer(additional_params[1])

    # Identify infiles
    mfuzz_file     <- infiles[grepl('\\.rda$', infiles)]
    footprint_file <- infiles[grepl('\\.tsv\\.gz$', infiles)]

    # Load Mfuzz results and extract cluster assignments for selected_k
    load(mfuzz_file)
    cl                 <- mfuzz_result$cluster_list[[as.character(selected_k)]]
    cluster_assignment <- cl$cluster    # named integer vector: peak_id -> cluster
    membership         <- cl$membership # matrix: peaks x k

    # Build peak-cluster dataframe (only Mfuzz-assigned peaks = the background set)
    peak_cluster_dataframe <- data.frame(
        peak_id          = names(cluster_assignment),
        cluster          = as.integer(cluster_assignment),
        membership_score = membership[cbind(names(cluster_assignment), as.character(cluster_assignment))]
    )
    all_clustered_peaks <- peak_cluster_dataframe$peak_id
    n_background        <- length(all_clustered_peaks)

    # Read motif-peak footprint table (motif, peak columns)
    footprint_dataframe <- data.table::fread(footprint_file, sep = '\t') %>%
        filter(peak %in% all_clustered_peaks) %>%
        distinct(motif, peak)

    # All motifs
    motif_ids <- unique(footprint_dataframe$motif)
    message(glue('{length(motif_ids)} motifs x {selected_k} clusters to test'))

    # Build peak x motif binary presence matrix as a named list for fast lookup
    motif_peak_sets <- footprint_dataframe %>%
        group_by(motif) %>%
        summarise(peaks = list(peak), .groups = 'drop') %>%
        { setNames(.$peaks, .$motif) }

    # Per-cluster peak sets
    cluster_ids        <- sort(unique(peak_cluster_dataframe$cluster))
    cluster_peak_sets  <- peak_cluster_dataframe %>%
        group_by(cluster) %>%
        summarise(peaks = list(peak_id), .groups = 'drop') %>%
        { setNames(.$peaks, as.character(.$cluster)) }

    # Run 2x2 Fisher + chi-square for every motif x cluster combination
    # Background = all other Mfuzz-assigned peaks (not in the focal cluster)
    results_dataframe <- lapply(cluster_ids, function(cl_id) {
        cluster_peaks     <- cluster_peak_sets[[as.character(cl_id)]]
        background_peaks  <- setdiff(all_clustered_peaks, cluster_peaks)
        n_cluster         <- length(cluster_peaks)
        n_bg              <- length(background_peaks)

        lapply(motif_ids, function(motif_id) {
            motif_peaks <- motif_peak_sets[[motif_id]]

            # Contingency table counts
            a <- sum(cluster_peaks    %in% motif_peaks)   # in cluster,    has motif
            b <- sum(background_peaks %in% motif_peaks)   # in background, has motif
            c <- n_cluster - a                             # in cluster,    no motif
            d <- n_bg      - b                             # in background, no motif

            cont_table <- matrix(c(a, c, b, d), nrow = 2,
                dimnames = list(c('has_motif', 'no_motif'), c('cluster', 'background')))

            # Fisher's exact test (one-sided: enriched in cluster)
            fisher_result <- fisher.test(cont_table, alternative = 'greater')

            # Chi-square test
            chi_result <- suppressWarnings(chisq.test(cont_table, correct = FALSE))

            data.frame(
                cluster         = cl_id,
                motif           = motif_id,
                n_cluster       = n_cluster,
                n_background    = n_bg,
                n_motif_cluster = a,
                n_motif_bg      = b,
                pct_cluster     = a / n_cluster,
                pct_background  = b / n_bg,
                odds_ratio      = fisher_result$estimate,
                fisher_p        = fisher_result$p.value,
                chisq_stat      = chi_result$statistic,
                chisq_p         = chi_result$p.value
            )
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Multiple-testing correction (BH) within each cluster
    results_dataframe <- results_dataframe %>%
        group_by(cluster) %>%
        mutate(
            fisher_fdr = p.adjust(fisher_p, method = 'BH'),
            chisq_fdr  = p.adjust(chisq_p,  method = 'BH')
        ) %>%
        ungroup() %>%
        arrange(cluster, fisher_fdr, fisher_p)

    # Write
    data.table::fwrite(results_dataframe, outfile, sep = '\t')
    message(glue('Saved {nrow(results_dataframe)} motif x cluster results to {outfile}'))

}

#############################################
########## 8. Generalised cluster enrichment (footprints or ChIP-seq)
#############################################

get_cluster_enrichment <- function(infiles, outfile, additional_params) {

    # Parse selected_k from additional_params
    selected_k <- as.integer(additional_params[1])

    # Identify the mfuzz RDA and the feature-peak source(s)
    mfuzz_file    <- infiles[grepl('\\.rda$', infiles)]
    feature_input <- infiles[!grepl('\\.rda$', infiles)]

    # Load Mfuzz results and extract cluster assignments for selected_k
    load(mfuzz_file)
    cl                 <- mfuzz_result$cluster_list[[as.character(selected_k)]]
    cluster_assignment <- cl$cluster
    membership         <- cl$membership

    # Build peak-cluster dataframe
    peak_cluster_dataframe <- data.frame(
        peak_id          = names(cluster_assignment),
        cluster          = as.integer(cluster_assignment),
        membership_score = membership[cbind(names(cluster_assignment), as.character(cluster_assignment))]
    )
    all_clustered_peaks <- peak_cluster_dataframe$peak_id

    # Read feature-peak associations; normalise column names to feature / peak
    # Footprints: single .tsv.gz with columns motif, peak
    # ChIP-seq:   directory path  -> read all *-chipseq_overlap.tsv.gz files with columns dataset, peak
    if (length(feature_input) == 1 && dir.exists(feature_input)) {

        # Read all chip-seq overlap files and bind
        chipseq_files <- Sys.glob(file.path(feature_input, '*-chipseq_overlap.tsv.gz'))
        feature_peak_dataframe <- lapply(chipseq_files, function(f) {
            data.table::fread(f, sep = '\t') %>%
                dplyr::rename(feature = dataset) %>%
                dplyr::mutate(source = tools::file_path_sans_ext(tools::file_path_sans_ext(basename(f))))
        }) %>% bind_rows()

    } else if (length(feature_input) == 1 && grepl('\\.tsv\\.gz$', feature_input)) {

        # Single footprint file: rename motif -> feature
        feature_peak_dataframe <- data.table::fread(feature_input, sep = '\t') %>%
            dplyr::rename(feature = motif) %>%
            dplyr::mutate(source = tools::file_path_sans_ext(tools::file_path_sans_ext(basename(feature_input))))

    } else {

        # Multiple .tsv.gz files supplied directly (e.g. both footprints and chipseq)
        feature_peak_dataframe <- lapply(feature_input, function(f) {
            df <- data.table::fread(f, sep = '\t')
            if ('motif'   %in% colnames(df)) df <- dplyr::rename(df, feature = motif)
            if ('dataset' %in% colnames(df)) df <- dplyr::rename(df, feature = dataset)
            df %>% dplyr::mutate(source = tools::file_path_sans_ext(tools::file_path_sans_ext(basename(f))))
        }) %>% bind_rows()

    }

    # Filter to clustered peaks and deduplicate
    feature_peak_dataframe <- feature_peak_dataframe %>%
        filter(peak %in% all_clustered_peaks) %>%
        distinct(feature, peak, source)

    # Build feature -> source lookup (one source per feature)
    feature_source_dataframe <- feature_peak_dataframe %>%
        distinct(feature, source)

    # Summarise features
    feature_ids <- unique(feature_peak_dataframe$feature)
    message(glue('{length(feature_ids)} features x {selected_k} clusters to test'))

    # Build fast lookup: feature -> set of peaks
    feature_peak_sets <- feature_peak_dataframe %>%
        group_by(feature) %>%
        summarise(peaks = list(peak), .groups = 'drop') %>%
        { setNames(.$peaks, .$feature) }

    # Per-cluster peak sets
    cluster_ids       <- sort(unique(peak_cluster_dataframe$cluster))
    cluster_peak_sets <- peak_cluster_dataframe %>%
        group_by(cluster) %>%
        summarise(peaks = list(peak_id), .groups = 'drop') %>%
        { setNames(.$peaks, as.character(.$cluster)) }

    # Run 2x2 Fisher + chi-square for every feature x cluster combination
    results_dataframe <- lapply(cluster_ids, function(cl_id) {
        cluster_peaks    <- cluster_peak_sets[[as.character(cl_id)]]
        background_peaks <- setdiff(all_clustered_peaks, cluster_peaks)
        n_cluster        <- length(cluster_peaks)
        n_bg             <- length(background_peaks)

        lapply(feature_ids, function(feat_id) {
            feat_peaks <- feature_peak_sets[[feat_id]]

            # Contingency table counts
            a <- sum(cluster_peaks    %in% feat_peaks)
            b <- sum(background_peaks %in% feat_peaks)
            c <- n_cluster - a
            d <- n_bg      - b

            cont_table <- matrix(c(a, c, b, d), nrow = 2,
                dimnames = list(c('has_feature', 'no_feature'), c('cluster', 'background')))

            # Fisher's exact test (one-sided: enriched in cluster)
            fisher_result <- fisher.test(cont_table, alternative = 'greater')

            # Chi-square test
            chi_result <- suppressWarnings(chisq.test(cont_table, correct = FALSE))

            data.frame(
                cluster            = cl_id,
                feature            = feat_id,
                n_cluster          = n_cluster,
                n_background       = n_bg,
                n_feature_cluster  = a,
                n_feature_bg       = b,
                pct_cluster        = a / n_cluster,
                pct_background     = b / n_bg,
                odds_ratio         = fisher_result$estimate,
                fisher_p           = fisher_result$p.value,
                chisq_stat         = chi_result$statistic,
                chisq_p            = chi_result$p.value
            )
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Multiple-testing correction (BH) within each cluster
    results_dataframe <- results_dataframe %>%
        group_by(cluster) %>%
        mutate(
            fisher_fdr = p.adjust(fisher_p, method = 'BH'),
            chisq_fdr  = p.adjust(chisq_p,  method = 'BH')
        ) %>%
        ungroup() %>%
        left_join(feature_source_dataframe, by = 'feature') %>%
        arrange(cluster, fisher_fdr, fisher_p)

    # Write
    data.table::fwrite(results_dataframe, outfile, sep = '\t')
    message(glue('Saved {nrow(results_dataframe)} feature x cluster results to {outfile}'))

}

#############################################
########## . 
#############################################

link_peak_gene_clusters <- function(infiles, outfile, additional_params) {

    # Parse k values from additional_params
    gene_k <- as.integer(additional_params[1])
    peak_k <- as.integer(additional_params[2])

    # Identify infiles
    gene_mfuzz_file <- infiles[grepl('gene_clustering', infiles)]
    peak_mfuzz_file <- infiles[grepl('peak_clustering', infiles)]
    link_file       <- infiles[grepl('peak_to_gene_links', infiles)]

    # Load gene cluster assignments
    load(gene_mfuzz_file)
    gene_cluster_dataframe <- mfuzz_result$cluster_list[[as.character(gene_k)]]$cluster %>%
        as.data.frame() %>%
        rownames_to_column('gene_id') %>%
        dplyr::rename(gene_cluster = '.') %>%
        mutate(gene_cluster_name = glue('gene_cluster_{gene_cluster}'))

    # Load peak cluster assignments
    load(peak_mfuzz_file)
    peak_cluster_dataframe <- mfuzz_result$cluster_list[[as.character(peak_k)]]$cluster %>%
        as.data.frame() %>%
        rownames_to_column('peak_id') %>%
        dplyr::rename(peak_cluster = '.') %>%
        mutate(peak_cluster_name = glue('peak_cluster_{peak_cluster}'))

    # Read peak-to-gene links
    link_dataframe <- data.table::fread(link_file, sep = '\t') %>%
        dplyr::select(peak_id = peak_name, gene_id)

    # Join peak and gene clusters via links
    linked_dataframe <- link_dataframe %>%
        left_join(peak_cluster_dataframe, by = 'peak_id') %>%
        left_join(gene_cluster_dataframe, by = 'gene_id') %>%
        filter(!is.na(peak_cluster_name), !is.na(gene_cluster_name))

    # Get total links and unique cluster names
    N <- nrow(linked_dataframe)
    peak_clusters <- sort(unique(linked_dataframe$peak_cluster_name))
    gene_clusters <- sort(unique(linked_dataframe$gene_cluster_name))

    # Build contingency table
    crosstab_matrix <- table(linked_dataframe$peak_cluster_name, linked_dataframe$gene_cluster_name)

    # Run Fisher's exact and chi-square tests for each peak-gene cluster pair
    stats_dataframe <- lapply(peak_clusters, function(pc) {
        lapply(gene_clusters, function(gc) {

            # Build 2x2 contingency table from marginals
            a <- crosstab_matrix[pc, gc]
            b <- sum(crosstab_matrix[pc, ]) - a
            c <- sum(crosstab_matrix[, gc]) - a
            d <- N - a - b - c
            contingency_table <- matrix(c(a, b, c, d), nrow = 2)

            # Fisher's exact test
            fisher_result <- fisher.test(contingency_table, alternative = 'two.sided')

            # Chi-square test
            chisq_result <- suppressWarnings(chisq.test(contingency_table))

            data.frame(
                peak_cluster    = pc,
                gene_cluster    = gc,
                overlap_count   = as.integer(a),
                odds_ratio      = fisher_result$estimate,
                log2_odds_ratio = log2(fisher_result$estimate),
                fisher_pval     = fisher_result$p.value,
                chisq_stat      = chisq_result$statistic,
                chisq_pval      = chisq_result$p.value
            )
        }) %>% bind_rows
    }) %>% bind_rows %>%
        mutate(
            fisher_padj = p.adjust(fisher_pval, method = 'BH'),
            chisq_padj  = p.adjust(chisq_pval,  method = 'BH'),
            log10_chisq_padj = -log10(chisq_padj),
            log10_fisher_padj = -log10(fisher_padj)
        ) %>%
        arrange(fisher_padj)

    # Write
    data.table::fwrite(stats_dataframe, outfile, sep = '\t')
    message(glue('Saved {nrow(stats_dataframe)} peak-gene cluster enrichment results to {outfile}'))

}


#######################################################
#######################################################
########## S. Annotation
#######################################################
#######################################################

#############################################
########## 1. Annotate consensus peaks
#############################################

annotate_consensus_peaks <- function(infiles, outfile) {

    require(ChIPseeker)
    require(GenomicFeatures)
    require(GenomicRanges)

    # Read inputs
    bed_file <- infiles[1]
    gtf_file <- infiles[2]

    # Build TxDb from GTF
    message('Building TxDb from GTF...')
    txdb <- makeTxDbFromGFF(gtf_file, format='gtf', organism='Homo sapiens')

    # Read BED file
    peaks_dataframe <- data.table::fread(bed_file, sep='\t', header=FALSE)
    n_cols <- ncol(peaks_dataframe)
    colnames(peaks_dataframe)[1:3] <- c('chr', 'start', 'end')
    if (n_cols >= 4) colnames(peaks_dataframe)[4] <- 'name'

    # Convert to GRanges (BED is 0-based, GRanges is 1-based)
    peaks_ranges <- GRanges(
        seqnames = peaks_dataframe$chr,
        ranges   = IRanges(start=peaks_dataframe$start + 1L, end=peaks_dataframe$end)
    )
    names(peaks_ranges) <- if ('name' %in% colnames(peaks_dataframe)) peaks_dataframe$name else paste0('peak_', seq_len(nrow(peaks_dataframe)))

    # Annotate peaks
    message('Annotating peaks...')
    annotation <- annotatePeak(
        peaks_ranges,
        TxDb            = txdb,
        tssRegion       = c(-2000, 200),
        genomicAnnotationPriority = c('Promoter', '5UTR', '3UTR', 'Exon', 'Intron', 'Downstream', 'Intergenic'),
        assignGenomicAnnotation   = TRUE,
        annoDb          = NULL,
        addFlankGeneInfo = FALSE,
        verbose         = TRUE
    )

    # Convert to dataframe and tidy
    annotation_dataframe <- as.data.frame(annotation) %>%
        dplyr::rename(
            chr        = seqnames,
            peak_start = start,
            peak_end   = end,
            peak_width = width
        ) %>%
        mutate(
            peak_start_bed = peak_start - 1L,
            peak_name      = rownames(.)
        ) %>%
        dplyr::select(peak_name, chr, peak_start_bed, peak_start, peak_end, peak_width,
               annotation, geneChr, geneStart, geneEnd, geneLength, geneStrand,
               geneId, transcriptId, distanceToTSS, everything())

    # Write
    data.table::fwrite(annotation_dataframe, outfile, sep='\t')
    message(glue('Annotated {nrow(annotation_dataframe)} peaks -> {outfile}'))

}


#############################################
########## 1. Region overlaps (level 1)
#############################################

overlap_chipseq_peaks <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(GenomicRanges))

    ### 1. Get parameters and files
    # Get parameters
    chip_range_type <- additional_params[1]
    chip_region_regex <- additional_params[2]

    # Get files
    chip_region_files <- Sys.glob(paste0(infiles[1], chip_region_regex))

    ### 2. Get and fix TF regions
    # Read TF regions
    if (chip_range_type == 'atac_footprints') {

        # For the footprints, read custom format and add names
        chip_ranges <- lapply(chip_region_files, function(x) {
            footprint_timepoint <- gsub('.*/04-tf_binding/(.*?)/.*', '\\1', x)
            gr <- fread(x) %>%
                dplyr::select(seqid=V1, start=V2, end=V3, motif=V4, strand=V6) %>%
                makeGRangesFromDataFrame(keep.extra.columns = TRUE)
            gr$name <- paste0(gr$motif, '_', footprint_timepoint, '_', stringr::str_pad(1:length(gr), pad='0', width=6))
            gr$dataset <- paste0(gr$motif, '___', footprint_timepoint)
            gr
        }) %>% do.call('c', .)

    } else if (chip_range_type == 'encode_H1_chipseq') {

        # For encode, remove 'chr' prefix and add dataset names
        chip_ranges <- lapply(chip_region_files, function(x) {
            gr <- rtracklayer::import(x) %>% 
                as.data.frame %>%
                mutate(dataset = gsub('.*/(.*)-(H1)_ChIPSeq.*', '\\1___\\2', x)) %>%
                makeGRangesFromDataFrame(., keep.extra.columns=TRUE)
        }) %>% do.call('c', .)
        seqlevelsStyle(chip_ranges) <- 'Ensembl'

    } else if (chip_range_type == 'encode_non_H1_chipseq') {

        # For encode, remove 'chr' prefix and add dataset names
        chip_ranges <- lapply(chip_region_files, function(x) {
            gr <- rtracklayer::import(x) %>% 
                as.data.frame %>%
                mutate(dataset = gsub('.*/(.*)-ChIPSeq-(.*).bigBed', '\\1___\\2', x)) %>%
                makeGRangesFromDataFrame(., keep.extra.columns=TRUE)
        }) %>% do.call('c', .)
        seqlevelsStyle(chip_ranges) <- 'Ensembl'

    } else if (chip_range_type == 'remap_chipseq') {

        # Remap - some "name" columns contain multiple cell types separated by commas. Need to split these into multiple ranges, allowing one-to-many mapping.
        # Otherwise, a peak that appears in multiple cell types only gets assigned to one row.
        # The eventual goal is to have one row per TF-cell type-gene region overlap.
        chip_ranges <- rtracklayer::import(chip_region_files) %>% 
                    as.data.frame %>%
                    mutate(cell_types = strsplit(gsub('.*\\:(.*)', '\\1', name), ',')) %>%
                    unnest(cell_types) %>%
                    mutate(tf_gene_name = gsub('(.*)\\:.*', '\\1', name), dataset = paste0(tf_gene_name, '___', cell_types)) %>%
                    makeGRangesFromDataFrame(., keep.extra.columns=TRUE)
        seqlevelsStyle(chip_ranges) <- 'Ensembl'

    } else {

        # For other types, just import - names should already be in the files
        chip_ranges <- lapply(chip_region_files, function(x) {
            rtracklayer::import(x)
        }) %>% do.call('c', .)

    }

    # Fix data as needed
    if (chip_range_type %in% c('huangfu_tf_chipseq', 'huangfu_ptm_chipseq')) {
        # Just extract dataset names from file names - remove the q value and directory
        chip_ranges$dataset <- gsub('.*/(.*?)_q.*', '\\1', chip_ranges$name)
    } else if (chip_range_type == 'encode_chipseq') {
    } else if (chip_range_type == 'atac_footprints') {
    } else if (chip_range_type == 'pauklim_ptm_chipseq') {
        chip_ranges$dataset <- gsub('(.*?)_peak.*', '\\1', chip_ranges$name)
    }

    ### 3. Get and fix gene regions
    # Read gene regions
    peak_ranges <- rtracklayer::import(infiles[2])

    # Get overlaps
    print('Finding overlaps...')
    overlap_dataframe <- findOverlaps(
        query=chip_ranges,
        subject=peak_ranges,
        maxgap=-1L,
        minoverlap=0L,
        type='any',
        select='all',
        ignore.strand=TRUE
    ) %>% as.data.frame %>% mutate(
        dataset = chip_ranges$dataset[queryHits], 
        peak = peak_ranges$name[subjectHits],
    ) %>% dplyr::select(dataset, peak) %>% distinct

    # Write
    fwrite(overlap_dataframe, file=outfile, sep='\t')
    print('Done!')

}


#############################################
########## 2. Overlap PTM ChIP-seq peaks
#############################################

overlap_ptm_chipseq_peaks <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(GenomicRanges))

    ### 1. Get parameters and files
    chip_range_type  <- additional_params[1]
    chip_region_regex <- additional_params[2]
    chip_region_files <- Sys.glob(paste0(infiles[1], chip_region_regex))

    ### 2. Read PTM ChIP regions
    chip_ranges <- lapply(chip_region_files, function(x) rtracklayer::import(x)) %>% do.call('c', .)

    # Parse dataset names
    if (chip_range_type == 'huangfu_ptm_chipseq') {
        chip_ranges$dataset <- gsub('.*/(.*?)_q.*', '\\1', chip_ranges$name)
    } else if (chip_range_type == 'pauklim_ptm_chipseq') {
        chip_ranges$dataset <- gsub('(.*?)_peak.*', '\\1', chip_ranges$name)
    } else if (chip_range_type == 'encode_ptm_chipseq') {
        # double check!
        chip_ranges$dataset <- gsub('(.*?)_peak.*', '\\1', chip_ranges$name)
    }

    ### 3. Read ATAC peak regions
    peak_ranges <- rtracklayer::import(infiles[2])

    ### 4. Get overlaps
    print('Finding overlaps...')
    hits <- findOverlaps(
        query=chip_ranges,
        subject=peak_ranges,
        maxgap=-1L,
        minoverlap=0L,
        type='any',
        select='all',
        ignore.strand=TRUE
    )

    # Build overlap dataframe with dataset, peak, and overlap in base pairs
    overlap_dataframe <- as.data.frame(hits) %>% mutate(
        dataset    = chip_ranges$dataset[queryHits],
        peak       = peak_ranges$name[subjectHits],
        overlap_bp = width(pintersect(chip_ranges[queryHits], peak_ranges[subjectHits], ignore.strand=TRUE))
    ) %>% dplyr::select(dataset, peak, overlap_bp) %>% distinct

    # Write
    fwrite(overlap_dataframe, file=outfile, sep='\t')
    print('Done!')

}


#############################################
########## 3. Overlap bp counts
#############################################

get_overlap_bp_counts <- function(infile, outfile) {

    # Library
    require(ggplot2)

    # Get source name
    source_name <- gsub('-ptm_overlap\\.tsv\\.gz$', '', basename(infile))
    message(glue('Counting overlap bp for: {source_name}'))

    # Read overlap_bp column by name
    overlap_bp_values <- fread(infile)$overlap_bp
    message(glue('Total overlaps: {length(overlap_bp_values)}'))

    # Count occurrences per overlap bp value
    count_dataframe <- data.table(overlap_bp = overlap_bp_values) %>%
        group_by(overlap_bp) %>%
        tally(name = 'count') %>%
        arrange(overlap_bp)

    # Write counts
    fwrite(count_dataframe, outfile, sep='\t')
    message(glue('Written {nrow(count_dataframe)} unique bp values to {outfile}'))

    # Plot
    plot_file <- gsub('.tsv', '.pdf', outfile)
    p <- ggplot(count_dataframe, aes(x=overlap_bp, y=count)) +
        geom_col(fill='steelblue', width=1) +
        scale_x_continuous(limits=c(0, quantile(overlap_bp_values, 0.99)), labels=scales::comma) +
        scale_y_continuous(labels=scales::comma) +
        geom_vline(xintercept=100, linetype='dashed', color='red') +
        labs(x='Overlap (bp)', y='Count', title=glue('{source_name} - PTM overlap distribution')) +
        theme_minimal(base_size=12)
    ggsave(plot_file, p, width=8, height=5)

    # Plot binned version (binsize=10)
    plot_file_bin10 <- gsub('.tsv', '_bin10.pdf', outfile)
    p_bin10 <- ggplot(data.table(overlap_bp = overlap_bp_values), aes(x=overlap_bp)) +
        geom_histogram(fill='steelblue', binwidth=10, boundary=0) +
        scale_x_continuous(limits=c(0, quantile(overlap_bp_values, 0.99)), labels=scales::comma) +
        scale_y_continuous(labels=scales::comma) +
        geom_vline(xintercept=100, linetype='dashed', color='red') +
        labs(x='Overlap (bp)', y='Count', title=glue('{source_name} - PTM overlap distribution (bin=10bp)')) +
        theme_minimal(base_size=12)
    ggsave(plot_file_bin10, p_bin10, width=8, height=5)

}


#############################################
########## 4. Filter PTM links by overlap bp
#############################################

get_ptm_links <- function(infile, outfile) {

    # Get source name
    source_name <- gsub('-overlap.tsv.gz', '', basename(infile))

    # Read overlaps, filter by bp threshold, add source column
    overlap_dataframe <- fread(infile) %>%
        filter(overlap_bp >= 100) %>%
        mutate(source = source_name) %>%
        dplyr::select(source, dataset, peak)

    # For huangfu data, strip replicate suffix and require both replicates to support the overlap
    if (source_name == 'huangfu_ptm_chipseq') {
        overlap_dataframe <- overlap_dataframe %>%
            mutate(dataset = gsub('(.*)-[12]', '\\1', dataset)) %>%
            group_by(source, dataset, peak) %>%
            tally() %>%
            filter(n >= 2) %>%
            dplyr::select(source, dataset, peak)
    }

    # Write
    fwrite(overlap_dataframe, file=outfile, sep='\t')

}



#######################################################
#######################################################
########## 9. Bulk peak-gene correlation
#######################################################
#######################################################

#############################################
########## 1. Calculate peak-gene correlations at the bulk-level
#############################################

calculate_peak_gene_correlations <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(DESeq2))

    # Load ATAC-Seq counts
    load(infiles[1])
    atacseq_vsd <- vst(dds)

    # Load RNA-Seq counts
    rnaseq_dds <- readRDS(infiles[2])
    rnaseq_vsd <- vst(rnaseq_dds)

    # Assemble VSD into a list
    vsd_list <- list(atacseq=assay(atacseq_vsd), rnaseq=assay(rnaseq_vsd))

    # Pivot and get average values for each timepoint
    average_matrices <- lapply(vsd_list, function(x) {
        x %>%
            as.data.frame() %>%
            rownames_to_column('feature_id') %>%
            pivot_longer(-feature_id, names_to='sample_name', values_to='value') %>%
            mutate(timepoint=gsub('(.*)_.*', '\\1', sample_name)) %>%
            group_by(feature_id, timepoint) %>%
            summarise(mean_value=mean(value)) %>%
            pivot_wider(id_cols=feature_id, names_from=timepoint, values_from=mean_value) %>%
            column_to_rownames('feature_id') %>%
            as.matrix()
    })

    # Get common features
    common_features <- intersect(colnames(average_matrices$atacseq), colnames(average_matrices$rnaseq))

    # Calculate correlation between ATAC-Seq and RNA-Seq average matrices
    correlation_matrix <- cor(t(average_matrices$atacseq[, common_features]), t(average_matrices$rnaseq[, common_features]), method='pearson')

    # # Set diagonal and upper triangle to NA
    # correlation_matrix[upper.tri(correlation_matrix, diag=TRUE)] <- NA

    # # Pivot longer
    # result_dataframe <- correlation_matrix %>%
    #     as.data.frame() %>%
    #     rownames_to_column(var = "atac_peak_id") %>%
    #     pivot_longer(-atac_peak_id, names_to = "gene_id", values_to = "correlation") %>%
    #     filter(!is.na(correlation))

    # Write
    qs::qsave(correlation_matrix, outfile)
    # fwrite(result_dataframe, outfile, sep='\t')

}