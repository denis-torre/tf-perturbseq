#################################################################
#################################################################
############### linkage-feature-analysis - R Support #################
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
########## S0. Helper functions
#######################################################
#######################################################

#############################################
########## 1. Core Fisher enrichment
#############################################

# Takes a named list (strategy → gene_id vector) and three gene sets;
# returns a data.table with one row per (strategy, gene_set) combination.
compute_overlap_from_sets <- function(target_sets, gene_sets, n_background) {
    rbindlist(lapply(names(target_sets), function(strategy_name) {
        ct <- target_sets[[strategy_name]]
        rbindlist(lapply(names(gene_sets), function(set_name) {
            gs  <- gene_sets[[set_name]]
            a   <- length(intersect(gs, ct))
            b   <- length(gs) - a
            c_  <- length(ct) - a
            d   <- max(n_background - a - b - c_, 0L)
            ft  <- fisher.test(matrix(c(a, b, c_, d), nrow = 2), alternative = 'greater')
            data.table(
                strategy     = strategy_name,
                gene_set     = set_name,
                n_overlap    = a,
                n_grna_set   = length(gs),
                n_chip_set   = length(ct),
                n_background = n_background,
                OR           = round(as.numeric(ft$estimate), 3),
                pval         = ft$p.value
            )
        }))
    }))
}

#############################################
########## 2. Target gene set helpers
#############################################

# Distance-based: TF ChIP peak GRanges → TSS GRanges, linked within maxgap bp
define_dist_targets <- function(peaks_gr, tss_gr, thresholds) {
    lapply(setNames(as.character(thresholds), as.character(thresholds)), function(gap) {
        hits <- findOverlaps(peaks_gr, tss_gr, maxgap = as.integer(gap))
        unique(tss_gr$gene_id[subjectHits(hits)])
    })
}

# Correlation-based: filter peak-gene correlation table by correlation ≥ threshold
define_correlation_targets <- function(cor_dt, thresholds) {
    lapply(setNames(as.character(thresholds), as.character(thresholds)), function(thresh) {
        unique(cor_dt[correlation >= as.numeric(thresh)]$gene_id)
    })
}

#######################################################
#######################################################
########## S1. DE gene sets (perturbseq side)
#######################################################
#######################################################

#############################################
########## 1. Filter DE results to per-TF subsets
#############################################

get_perturbseq_genesets <- function(infiles, outfile) {

    # Split infiles
    grna_table_file <- infiles[1]
    de_results_file <- infiles[2]

    # Extract TF name from outfile
    tf <- sub('-perturbseq_genesets\\.tsv\\.gz$', '', basename(outfile))
    message(glue('Processing TF: {tf}'))

    # Read active gRNAs for this TF
    grna_dataframe <- fread(grna_table_file) %>%
        filter(active == 1, toupper(gene_name) == toupper(tf))

    # Read DE results and filter to this TF's gRNAs
    perturbseq_dataframe <- fread(de_results_file) %>%
        filter(grna_id %in% grna_dataframe$grna_id) %>%
        select(grna_id, gene_id, coef) %>%
        left_join(grna_dataframe %>% select(grna_id, grna_name, gene_name), by='grna_id')

    # For each gRNA, select top 500 up, top 500 down, top 500 by absolute coef
    result_dataframe <- bind_rows(
        perturbseq_dataframe %>% group_by(grna_id) %>% slice_max(coef,      n=500, with_ties=FALSE) %>% mutate(geneset='up'),
        perturbseq_dataframe %>% group_by(grna_id) %>% slice_min(coef,      n=500, with_ties=FALSE) %>% mutate(geneset='down'),
        perturbseq_dataframe %>% group_by(grna_id) %>% slice_max(abs(coef), n=500, with_ties=FALSE) %>% mutate(geneset='abs')
    ) %>%
        distinct() %>%
        select(grna_id, grna_name, gene_name, gene_id, coef, geneset)

    message(glue('{tf}: {format(nrow(result_dataframe), big.mark=",")} rows → {basename(outfile)}'))

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#######################################################
#######################################################
########## S2. Target gene sets (linkage side)
#######################################################
#######################################################

#############################################
########## 1. Compute categorical binding gene sets per TF dataset
#############################################

get_binding_genesets_categorical <- function(infiles, outfile) {

    library(RSQLite)
    library(DBI)

    db_file    <- infiles[1]
    dataset_id <- as.integer(sub('-.*', '', basename(outfile)))
    message(glue('Processing dataset_id: {dataset_id} → {basename(outfile)}'))

    con <- dbConnect(SQLite(), db_file)

    # ATAC peaks overlapping this TF's ChIP peaks
    atac_ids <- dbGetQuery(con, glue("
        SELECT DISTINCT ato.atac_peak_id
        FROM atac_tf_overlaps ato
        JOIN tf_peaks tp ON ato.peak_id = tp.peak_id
        WHERE tp.dataset_id = {dataset_id}
    "))$atac_peak_id
    message(glue('ATAC peaks overlapping TF peaks: {format(length(atac_ids), big.mark=",")}'))

    if (length(atac_ids) == 0L) {
        message('No ATAC peaks — writing empty output')
        fwrite(data.table(strategy=character(), gene_id=character()), outfile, sep='\t')
        dbDisconnect(con)
        return(invisible(NULL))
    }
    dbWriteTable(con, 'tmp_atac_ids', data.frame(atac_peak_id=atac_ids), temporary=TRUE, overwrite=TRUE)

    # Multiome: all genes with a multiome link to any TF-overlapping ATAC peak
    multiome_genes <- dbGetQuery(con, "
        SELECT DISTINCT mao.gene_id
        FROM multiome_atac_overlaps mao
        JOIN tmp_atac_ids t ON mao.atac_peak_id = t.atac_peak_id
    ")$gene_id
    message(glue('Multiome genes: {format(length(multiome_genes), big.mark=",")}'))

    # All PTM datasets: one gene set per dataset label, via multiome links
    ptm_dataframe <- as.data.table(dbGetQuery(con, "
        SELECT DISTINCT p.dataset AS strategy, mao.gene_id
        FROM ptm_dataset_table p
        JOIN ptm_atac_links pal ON p.ptm_dataset_id = pal.ptm_dataset_id
        JOIN tmp_atac_ids t     ON pal.atac_peak_id  = t.atac_peak_id
        JOIN multiome_atac_overlaps mao ON t.atac_peak_id = mao.atac_peak_id
    "))
    message(glue('PTM-linked genes: {format(nrow(ptm_dataframe), big.mark=",")} rows across {length(unique(ptm_dataframe$strategy))} datasets'))

    dbDisconnect(con)

    result_dataframe <- rbindlist(list(
        data.table(strategy='multiome', gene_id=multiome_genes),
        ptm_dataframe
    ))
    message(glue('Result rows: {format(nrow(result_dataframe), big.mark=",")}'))

    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 2. Compute combined binding gene sets (pairwise intersections across categorical and continuous)
#############################################

get_binding_genesets_combined <- function(infiles, outfile) {

    cat_dataframe <- fread(infiles[1])
    con_dataframe <- fread(infiles[2])

    all_dataframe <- rbind(cat_dataframe, con_dataframe)
    strategies    <- unique(all_dataframe$strategy)
    sets          <- lapply(setNames(strategies, strategies), function(s) all_dataframe[strategy == s]$gene_id)

    combos <- combn(strategies, 2, simplify=FALSE)
    result_dataframe <- rbindlist(lapply(combos, function(pair) {
        gene_ids <- intersect(sets[[pair[1]]], sets[[pair[2]]])
        if (length(gene_ids) == 0L) return(NULL)
        data.table(strategy=paste0(pair[1], '+', pair[2]), gene_id=gene_ids)
    }))
    message(glue('Combined result rows: {format(nrow(result_dataframe), big.mark=",")} across {length(combos)} pairs'))

    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 3. Compute continuous binding gene sets per TF dataset
#############################################

get_binding_genesets_continuous <- function(infiles, outfile) {

    library(RSQLite)
    library(DBI)
    library(GenomicRanges)

    db_file    <- infiles[1]
    dataset_id <- as.integer(sub('-.*', '', basename(outfile)))
    message(glue('Processing dataset_id: {dataset_id} → {basename(outfile)}'))

    con <- dbConnect(SQLite(), db_file)

    # TF ChIP peaks for this dataset
    tf_peaks_dataframe <- as.data.table(dbGetQuery(con, glue("
        SELECT peak_id, chr, chrom_start, chrom_end
        FROM tf_peaks
        WHERE dataset_id = {dataset_id}
    ")))
    message(glue('TF peaks: {format(nrow(tf_peaks_dataframe), big.mark=",")}'))

    # TSS positions
    tss_dataframe <- as.data.table(dbGetQuery(con, "
        SELECT gene_id, chr, tss_position
        FROM gene_tss_table
    "))
    message(glue('TSS entries: {format(nrow(tss_dataframe), big.mark=",")}'))

    # ATAC peaks overlapping TF peaks
    dbWriteTable(con, 'tmp_peak_ids', data.frame(peak_id=tf_peaks_dataframe$peak_id), temporary=TRUE, overwrite=TRUE)
    atac_ids <- dbGetQuery(con, "
        SELECT DISTINCT ato.atac_peak_id
        FROM atac_tf_overlaps ato
        JOIN tmp_peak_ids t ON ato.peak_id = t.peak_id
    ")$atac_peak_id
    message(glue('ATAC peaks overlapping TF peaks: {format(length(atac_ids), big.mark=",")}'))

    # Peak-gene correlations for those ATAC peaks
    cor_dataframe <- as.data.table(data.frame(atac_peak_id=character(), gene_id=character(), correlation=numeric()))
    if (length(atac_ids) > 0L) {
        dbWriteTable(con, 'tmp_atac_ids', data.frame(atac_peak_id=atac_ids), temporary=TRUE, overwrite=TRUE)
        cor_dataframe <- as.data.table(dbGetQuery(con, "
            SELECT pgc.atac_peak_id, pgc.gene_id, pgc.correlation
            FROM peak_gene_correlation pgc
            JOIN tmp_atac_ids t ON pgc.atac_peak_id = t.atac_peak_id
        "))
    }
    message(glue('Peak-gene correlations: {format(nrow(cor_dataframe), big.mark=",")}'))

    dbDisconnect(con)

    # Build GRanges
    tss_gr <- GRanges(seqnames=tss_dataframe$chr, ranges=IRanges(tss_dataframe$tss_position, width=1), gene_id=tss_dataframe$gene_id)
    tf_gr  <- makeGRangesFromDataFrame(tf_peaks_dataframe, seqnames.field='chr', start.field='chrom_start', end.field='chrom_end', keep.extra.columns=FALSE)

    # Define thresholds
    dist_thresholds <- c(0L, 1000L, 5000L, 10000L)
    cor_thresholds  <- seq(0.3, 0.9, by=0.1)

    target_sets_list <- list(
        distance    = define_dist_targets(tf_gr, tss_gr, dist_thresholds),
        correlation = define_correlation_targets(cor_dataframe, cor_thresholds)
    )

    # Flatten to long format
    result_dataframe <- rbindlist(lapply(names(target_sets_list), function(strategy) {
        rbindlist(lapply(names(target_sets_list[[strategy]]), function(thresh) {
            gene_ids <- target_sets_list[[strategy]][[thresh]]
            if (length(gene_ids) == 0L) return(NULL)
            data.table(strategy=paste0(strategy, '_', thresh), gene_id=gene_ids)
        }))
    }))
    message(glue('Result rows: {format(nrow(result_dataframe), big.mark=",")}'))

    fwrite(result_dataframe, outfile, sep='\t')

}

#######################################################
#######################################################
########## S3. Enrichment
#######################################################
#######################################################

#############################################
########## 1. Fisher enrichment
#############################################

compute_enrichment <- function(infiles, outfile) {

    # Split infiles
    perturbseq_file  <- infiles[1]
    categorical_file <- infiles[2]
    continuous_file  <- infiles[3]
    combined_file    <- infiles[4]

    # Parse dataset_id and tf_gene_name from outfile
    base_name    <- sub('-enrichment\\.tsv\\.gz$', '', basename(outfile))
    dataset_id   <- as.integer(sub('-.*', '', base_name))
    tf_gene_name <- sub('^[0-9]+-', '', base_name)
    message(glue('dataset_id={dataset_id}, tf_gene_name={tf_gene_name}'))

    # Read perturbseq gene sets
    perturbseq_dataframe <- fread(perturbseq_file)

    # Read binding gene sets (all three layers: strategy, gene_id)
    cat_dataframe <- fread(categorical_file)
    con_dataframe <- fread(continuous_file)
    comb_dataframe <- fread(combined_file)

    # Combine and build flat target gene set list: [[strategy]] = gene_id vector
    target_dataframe <- rbind(cat_dataframe, con_dataframe, comb_dataframe)
    strategies       <- unique(target_dataframe$strategy)
    target_sets_list <- lapply(setNames(strategies, strategies), function(strat) {
        target_dataframe[strategy == strat]$gene_id
    })
    message(glue('Strategies: {length(strategies)}'))

    # Background universe
    tss_present_genes <- unique(target_dataframe$gene_id)

    # Run Fisher enrichment per gRNA
    n_top     <- 500L
    grna_rows <- unique(perturbseq_dataframe[, .(grna_id, grna_name)])

    # For each gRNA, define up/down/abs gene sets and run Fisher enrichment across all strategies
    results <- lapply(seq_len(nrow(grna_rows)), function(i) {
        grna_row <- grna_rows[i]
        de_grna  <- perturbseq_dataframe[grna_id == grna_row$grna_id]
        if (nrow(de_grna) == 0L) return(NULL)

        n_background <- length(tss_present_genes)

        # Top 500 up, down, and by absolute effect size
        gene_sets <- list(
            up  = de_grna[order(-coef)][seq_len(min(n_top, .N))]$gene_id,
            dn  = de_grna[order(coef)][seq_len(min(n_top, .N))]$gene_id,
            abs = de_grna[order(-abs(coef))][seq_len(min(n_top, .N))]$gene_id
        )

        # Run Fisher test across all strategies and attach gRNA metadata
        compute_overlap_from_sets(target_sets_list, gene_sets, n_background) %>%
            mutate(
                padj      = p.adjust(pval, method = 'BH'),
                grna_id   = grna_row$grna_id,
                grna_name = grna_row$grna_name
            )
    }) %>% bind_rows

    # Return early if nothing came back
    if (is.null(results) || nrow(results) == 0L) {
        message('No enrichment results — writing empty output')
        fwrite(data.table(), outfile, sep = '\t')
        return(invisible(NULL))
    }

    # Attach dataset metadata and reorder columns
    results <- results %>%
        mutate(dataset_id = dataset_id, tf_gene_name = tf_gene_name) %>%
        select(dataset_id, tf_gene_name, grna_id, grna_name,
               strategy, gene_set,
               n_overlap, n_grna_set, n_chip_set, n_background,
               OR, pval, padj)

    message(glue('Writing {format(nrow(results), big.mark=",")} enrichment rows'))

    # Write
    fwrite(results, outfile, sep = '\t')

}

#######################################################
#######################################################
########## S4. Merge
#######################################################
#######################################################

#############################################
########## 1. Merge all enrichment results
#############################################

merge_enrichment <- function(infiles, outfile) {
    merged <- rbindlist(lapply(infiles, fread), fill = TRUE)
    message(glue('Merged enrichment rows: {format(nrow(merged), big.mark=",")}'))
    fwrite(merged, outfile, sep = '\t')
}

#######################################################
#######################################################
########## S5. Visualization
#######################################################
#######################################################

#############################################
########## 1. OR heatmap (strategy x TF)
#############################################

visualize_or_heatmap <- function(infile, outfile) {

    library(pheatmap)

    outdir <- dirname(outfile)

    # Single-feature strategies in fixed display order
    single_feature_order <- c(
        'multiome',
        'h3k27ac',
        'distance_0', 'distance_1000', 'distance_5000', 'distance_10000',
        'correlation_0.3', 'correlation_0.4', 'correlation_0.5',
        'correlation_0.6', 'correlation_0.7', 'correlation_0.8', 'correlation_0.9'
    )

    # Read full enrichment table once
    enrichment_dataframe <- fread(infile) %>% filter(!is.na(OR))

    # Inner plotting function
    plot_or_heatmap <- function(mat, title, pdf_path, cluster_rows) {
        log2_mat   <- log2(pmax(mat, 0.05))
        abs_max    <- max(abs(log2_mat), na.rm = TRUE)
        breaks     <- seq(-abs_max, abs_max, length.out = 101)
        color_ramp <- colorRampPalette(c('#2166ac', 'white', '#d6604d'))(100)
        n_row      <- nrow(log2_mat)
        n_col      <- ncol(log2_mat)
        message(glue('  Plotting {n_row} strategies x {n_col} TFs → {basename(pdf_path)}'))
        pdf(pdf_path, width = max(8, n_col * 0.5 + 3), height = max(5, n_row * 0.3 + 3))
        pheatmap(
            log2_mat,
            color        = color_ramp,
            breaks       = breaks,
            cluster_rows = cluster_rows,
            cluster_cols = TRUE,
            border_color = NA,
            na_col       = 'grey90',
            main         = title,
            fontsize_row = 8,
            fontsize_col = 9
        )
        dev.off()
    }

    # Build OR matrix for a given gene_set and strategy subset
    build_matrix <- function(gs, strategies) {
        enrichment_dataframe %>%
            filter(gene_set == gs, strategy %in% strategies) %>%
            group_by(tf_gene_name, strategy) %>%
            summarise(mean_OR = mean(OR, na.rm = TRUE), .groups = 'drop') %>%
            pivot_wider(names_from = tf_gene_name, values_from = mean_OR) %>%
            column_to_rownames('strategy') %>%
            as.matrix()
    }

    all_strategies <- sort(unique(enrichment_dataframe$strategy))

    gene_set_labels <- c(up = 'upregulated', dn = 'downregulated', abs = 'absolute')

    for (gs in c('up', 'dn', 'abs')) {

        gs_label <- gene_set_labels[gs]

        # --- single-feature variant (rows fixed, cols clustered) ---
        mat_single <- build_matrix(gs, single_feature_order)
        mat_single <- mat_single[intersect(single_feature_order, rownames(mat_single)), , drop = FALSE]
        plot_or_heatmap(
            mat         = mat_single,
            title       = glue('log2(OR) | {gs_label} | single features'),
            pdf_path    = file.path(outdir, glue('OR-heatmap-{gs}-single.pdf')),
            cluster_rows = FALSE
        )

        # --- all-features variant (both axes clustered) ---
        mat_all <- build_matrix(gs, all_strategies)
        plot_or_heatmap(
            mat          = mat_all,
            title        = glue('log2(OR) | {gs_label} | all features'),
            pdf_path     = file.path(outdir, glue('OR-heatmap-{gs}-all.pdf')),
            cluster_rows = TRUE
        )
    }

    # Touch the representative outfile so Ruffus marks the step complete
    file.create(outfile)
    message(glue('All heatmaps written to {outdir}'))
}

#######################################################
#######################################################
########## S5. GSEA
#######################################################
#######################################################

#############################################
########## 1. Extract ranked coefficients per TF
#############################################

get_ranked_coefs <- function(infiles, outfile) {

    grna_table_file <- infiles[1]
    de_results_file <- infiles[2]

    tf <- sub('-ranked_coefs\\.tsv\\.gz$', '', basename(outfile))
    message(glue('Extracting ranked coefs for TF: {tf}'))

    grna_dataframe <- fread(grna_table_file) %>%
        filter(active == 1, toupper(gene_name) == toupper(tf))

    result_dataframe <- fread(de_results_file) %>%
        filter(grna_id %in% grna_dataframe$grna_id) %>%
        select(grna_id, gene_id, coef) %>%
        left_join(grna_dataframe %>% select(grna_id, grna_name, gene_name), by = 'grna_id')

    message(glue('{tf}: {format(nrow(result_dataframe), big.mark=",")} rows ({length(unique(result_dataframe$grna_id))} gRNAs)'))

    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. Run GSEA per TF dataset
#############################################

compute_gsea <- function(infiles, outfile) {

    library(fgsea)

    ranked_coefs_file <- infiles[1]
    categorical_file  <- infiles[2]
    continuous_file   <- infiles[3]
    combined_file     <- infiles[4]

    base_name    <- sub('-gsea\\.tsv\\.gz$', '', basename(outfile))
    dataset_id   <- as.integer(sub('-.*', '', base_name))
    tf_gene_name <- sub('^[0-9]+-', '', base_name)
    message(glue('dataset_id={dataset_id}, tf_gene_name={tf_gene_name}'))

    # Build pathway list from all binding strategies
    target_dataframe <- rbindlist(list(
        fread(categorical_file),
        fread(continuous_file),
        fread(combined_file)
    ))
    strategies <- unique(target_dataframe$strategy)
    pathways   <- lapply(setNames(strategies, strategies), function(s) {
        target_dataframe[strategy == s]$gene_id
    })
    message(glue('Pathways (strategies): {length(pathways)}'))

    # Read ranked coefs
    coef_dataframe <- fread(ranked_coefs_file)
    grna_rows      <- unique(coef_dataframe[, .(grna_id, grna_name)])

    results <- rbindlist(lapply(seq_len(nrow(grna_rows)), function(i) {
        grna_row    <- grna_rows[i]
        stats_named <- coef_dataframe[grna_id == grna_row$grna_id][
            order(-coef), setNames(coef, gene_id)
        ]
        message(glue('  gRNA {grna_row$grna_id} ({grna_row$grna_name}): {length(stats_named)} genes'))

        tryCatch({
            res <- suppressWarnings(fgsea(
                pathways = pathways,
                stats    = stats_named,
                minSize  = 5,
                eps      = 0
            ))
            res[, leadingEdge := NULL]
            res[, .(
                strategy  = pathway,
                ES, NES, pval, padj, size,
                grna_id   = grna_row$grna_id,
                grna_name = grna_row$grna_name
            )]
        }, error = function(e) {
            message(glue('  fgsea error for gRNA {grna_row$grna_id}: {e$message}'))
            NULL
        })
    }), fill = TRUE)

    if (is.null(results) || nrow(results) == 0L) {
        message('No GSEA results — writing empty output')
        fwrite(data.table(), outfile, sep = '\t')
        return(invisible(NULL))
    }

    results[, dataset_id   := dataset_id]
    results[, tf_gene_name := tf_gene_name]
    setcolorder(results, c('dataset_id', 'tf_gene_name', 'grna_id', 'grna_name',
                           'strategy', 'ES', 'NES', 'pval', 'padj', 'size'))

    message(glue('Writing {format(nrow(results), big.mark=",")} GSEA rows'))
    fwrite(results, outfile, sep = '\t')
}

#############################################
########## 3. Merge all GSEA results
#############################################

merge_gsea <- function(infiles, outfile) {
    merged <- rbindlist(lapply(infiles, fread), fill = TRUE)
    message(glue('Merged GSEA rows: {format(nrow(merged), big.mark=",")}'))
    fwrite(merged, outfile, sep = '\t')
}

#############################################
########## 4. NES heatmap (strategy x TF)
#############################################

visualize_nes_heatmap <- function(infile, outfile) {

    library(pheatmap)

    outdir <- dirname(outfile)

    single_feature_order <- c(
        'multiome',
        'h3k27ac',
        'distance_0', 'distance_1000', 'distance_5000', 'distance_10000',
        'correlation_0.3', 'correlation_0.4', 'correlation_0.5',
        'correlation_0.6', 'correlation_0.7', 'correlation_0.8', 'correlation_0.9'
    )

    gsea_dataframe <- fread(infile) %>% filter(!is.na(NES))

    plot_nes_heatmap <- function(mat, title, pdf_path, cluster_rows) {
        abs_max    <- max(abs(mat), na.rm = TRUE)
        breaks     <- seq(-abs_max, abs_max, length.out = 101)
        color_ramp <- colorRampPalette(c('#2166ac', 'white', '#d6604d'))(100)
        n_row      <- nrow(mat)
        n_col      <- ncol(mat)
        message(glue('  Plotting {n_row} strategies x {n_col} TFs → {basename(pdf_path)}'))
        pdf(pdf_path, width = max(8, n_col * 0.5 + 3), height = max(5, n_row * 0.3 + 3))
        pheatmap(
            mat,
            color        = color_ramp,
            breaks       = breaks,
            cluster_rows = cluster_rows,
            cluster_cols = TRUE,
            border_color = NA,
            na_col       = 'grey90',
            main         = title,
            fontsize_row = 8,
            fontsize_col = 9
        )
        dev.off()
    }

    build_nes_matrix <- function(strategies) {
        gsea_dataframe %>%
            filter(strategy %in% strategies) %>%
            group_by(tf_gene_name, strategy) %>%
            summarise(mean_NES = mean(NES, na.rm = TRUE), .groups = 'drop') %>%
            pivot_wider(names_from = tf_gene_name, values_from = mean_NES) %>%
            column_to_rownames('strategy') %>%
            as.matrix()
    }

    all_strategies <- sort(unique(gsea_dataframe$strategy))

    # Single-feature variant (rows fixed, cols clustered)
    mat_single <- build_nes_matrix(single_feature_order)
    mat_single <- mat_single[intersect(single_feature_order, rownames(mat_single)), , drop = FALSE]
    plot_nes_heatmap(mat_single, 'mean NES | single features', file.path(outdir, 'NES-heatmap-single.pdf'), cluster_rows = FALSE)

    # All-features variant (both axes clustered)
    mat_all <- build_nes_matrix(all_strategies)
    plot_nes_heatmap(mat_all, 'mean NES | all features', file.path(outdir, 'NES-heatmap-all.pdf'), cluster_rows = TRUE)

    file.create(outfile)
    message(glue('NES heatmaps written to {outdir}'))
}
