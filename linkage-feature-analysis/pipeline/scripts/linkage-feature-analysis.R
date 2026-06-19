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

# Multiome-based: filter pre-fetched multiome links by |distance_to_tss| ≤ threshold
define_multiome_targets <- function(links, thresholds) {
    lapply(setNames(as.character(thresholds), as.character(thresholds)), function(thresh) {
        unique(links[abs(distance_to_tss) <= as.integer(thresh)]$gene_id)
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
    de_dataframe <- fread(de_results_file) %>%
        filter(grna_id %in% grna_dataframe$grna_id) %>%
        select(grna_id, gene_id, coef) %>%
        left_join(grna_dataframe %>% select(grna_id, grna_name, gene_name), by='grna_id')

    # For each gRNA, select top 500 up, top 500 down, top 500 by absolute coef
    result_dataframe <- bind_rows(
        de_dataframe %>% group_by(grna_id) %>% slice_max(coef,      n=500, with_ties=FALSE) %>% mutate(geneset='up'),
        de_dataframe %>% group_by(grna_id) %>% slice_min(coef,      n=500, with_ties=FALSE) %>% mutate(geneset='down'),
        de_dataframe %>% group_by(grna_id) %>% slice_max(abs(coef), n=500, with_ties=FALSE) %>% mutate(geneset='abs')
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
########## 2. Compute continuous binding gene sets per TF dataset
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

#############################################
########## 3. Compute target gene sets per TF dataset
#############################################

get_binding_genesets_level1 <- function(infiles, outfile) {

    # Libraries
    library(RSQLite)
    library(DBI)
    library(GenomicRanges)

    # Split infiles
    db_file    <- infiles[1]
    dataset_id <- as.integer(sub('-.*', '', basename(outfile)))
    message(glue('Processing dataset_id: {dataset_id} → {basename(outfile)}'))

    con <- dbConnect(SQLite(), db_file)

    # Read TF ChIP peaks for this dataset
    tf_peaks_dataframe <- as.data.table(dbGetQuery(con, glue("
        SELECT peak_id, chr, chrom_start, chrom_end
        FROM tf_peaks
        WHERE dataset_id = {dataset_id}
    ")))
    message(glue('TF peaks: {format(nrow(tf_peaks_dataframe), big.mark=",")}'))

    # Read TSS positions
    tss_dataframe <- as.data.table(dbGetQuery(con, "
        SELECT gene_id, chr, tss_position
        FROM gene_tss_table
    "))
    message(glue('TSS entries: {format(nrow(tss_dataframe), big.mark=",")}'))

    # Get H3K27ac-linked ATAC peak IDs (union across all H3K27ac datasets)
    h3k27ac_ptm_ids  <- dbGetQuery(con, "SELECT ptm_dataset_id FROM ptm_dataset_table WHERE ptm_name = 'H3K27ac'")$ptm_dataset_id
    h3k27ac_atac_ids <- dbGetQuery(con, glue("SELECT DISTINCT atac_peak_id FROM ptm_atac_links WHERE ptm_dataset_id IN ({paste(h3k27ac_ptm_ids, collapse=',')})"))$atac_peak_id
    message(glue('H3K27ac ATAC peaks: {format(length(h3k27ac_atac_ids), big.mark=",")}'))

    # Get H3K4me3-linked ATAC peak IDs (Huangfu lab only)
    h3k4me3_ptm_ids  <- dbGetQuery(con, "SELECT ptm_dataset_id FROM ptm_dataset_table WHERE ptm_name = 'H3K4me3' AND source = 'huangfu_ptm_chipseq'")$ptm_dataset_id
    h3k4me3_atac_ids <- dbGetQuery(con, glue("SELECT DISTINCT atac_peak_id FROM ptm_atac_links WHERE ptm_dataset_id IN ({paste(h3k4me3_ptm_ids, collapse=',')})"))$atac_peak_id
    message(glue('H3K4me3 ATAC peaks (Huangfu): {format(length(h3k4me3_atac_ids), big.mark=",")}'))

    # Get ATAC peaks overlapping TF peaks
    dbWriteTable(con, 'tmp_peak_ids', data.frame(peak_id = tf_peaks_dataframe$peak_id), temporary=TRUE, overwrite=TRUE)
    atac_ids <- dbGetQuery(con, "
        SELECT DISTINCT ato.atac_peak_id
        FROM atac_tf_overlaps ato
        JOIN tmp_peak_ids t ON ato.peak_id = t.peak_id
    ")
    message(glue('ATAC peaks overlapping TF peaks: {format(nrow(atac_ids), big.mark=",")}'))

    # Get multiome peak-gene links for those ATAC peaks
    dbWriteTable(con, 'tmp_atac_ids', data.frame(atac_peak_id = atac_ids$atac_peak_id), temporary=TRUE, overwrite=TRUE)
    multiome_dataframe <- as.data.table(dbGetQuery(con, "
        SELECT mao.atac_peak_id, mao.gene_id, mao.distance_to_tss
        FROM multiome_atac_overlaps mao
        JOIN tmp_atac_ids t ON mao.atac_peak_id = t.atac_peak_id
    "))
    message(glue('Multiome links: {format(nrow(multiome_dataframe), big.mark=",")}'))

    # Get peak-gene expression correlations for those ATAC peaks
    cor_dataframe <- as.data.table(dbGetQuery(con, "
        SELECT pgc.atac_peak_id, pgc.gene_id, pgc.correlation
        FROM peak_gene_correlation pgc
        JOIN tmp_atac_ids t ON pgc.atac_peak_id = t.atac_peak_id
    "))
    message(glue('Peak-gene correlations: {format(nrow(cor_dataframe), big.mark=",")}'))

    # Get H3K27ac+ TF peak IDs (a TF peak is H3K27ac+ if any overlapping ATAC peak is H3K27ac+)
    dbWriteTable(con, 'tmp_h3k27ac_atac', data.frame(atac_peak_id = h3k27ac_atac_ids), temporary=TRUE, overwrite=TRUE)
    h3k27ac_pos_peak_ids <- dbGetQuery(con, "
        SELECT DISTINCT t.peak_id
        FROM tmp_peak_ids t
        JOIN atac_tf_overlaps ato ON t.peak_id        = ato.peak_id
        JOIN tmp_h3k27ac_atac h   ON ato.atac_peak_id = h.atac_peak_id
    ")$peak_id
    message(glue('H3K27ac+ TF peaks: {format(length(h3k27ac_pos_peak_ids), big.mark=",")} / {nrow(tf_peaks_dataframe)}'))

    # Get H3K4me3+ TF peak IDs
    dbWriteTable(con, 'tmp_h3k4me3_atac', data.frame(atac_peak_id = h3k4me3_atac_ids), temporary=TRUE, overwrite=TRUE)
    h3k4me3_pos_peak_ids <- dbGetQuery(con, "
        SELECT DISTINCT t.peak_id
        FROM tmp_peak_ids t
        JOIN atac_tf_overlaps ato ON t.peak_id        = ato.peak_id
        JOIN tmp_h3k4me3_atac h   ON ato.atac_peak_id = h.atac_peak_id
    ")$peak_id
    dbDisconnect(con)
    message(glue('H3K4me3+ TF peaks: {format(length(h3k4me3_pos_peak_ids), big.mark=",")} / {nrow(tf_peaks_dataframe)}'))

    # Build GRanges
    tss_gr             <- GRanges(seqnames=tss_dataframe$chr, ranges=IRanges(tss_dataframe$tss_position, width=1), gene_id=tss_dataframe$gene_id)
    make_gr            <- function(peaks) makeGRangesFromDataFrame(peaks, seqnames.field='chr', start.field='chrom_start', end.field='chrom_end', keep.extra.columns=FALSE)
    tf_gr              <- make_gr(tf_peaks_dataframe)
    tf_gr_h3k27ac_pos  <- make_gr(tf_peaks_dataframe[peak_id %in% h3k27ac_pos_peak_ids])
    tf_gr_h3k4me3_pos  <- make_gr(tf_peaks_dataframe[peak_id %in% h3k4me3_pos_peak_ids])

    # Define 5 single-variable gene sets (level 1)
    dist_thresholds <- c(0L, 1000L, 5000L, 10000L)
    cor_thresholds  <- seq(0.3, 0.9, by=0.1)
    target_sets_list <- list(
        distance    = define_dist_targets(tf_gr,             tss_gr, dist_thresholds),
        multiome    = define_multiome_targets(multiome_dataframe,     dist_thresholds),
        h3k27ac     = define_dist_targets(tf_gr_h3k27ac_pos, tss_gr, dist_thresholds),
        h3k4me3     = define_dist_targets(tf_gr_h3k4me3_pos, tss_gr, dist_thresholds),
        correlation = define_correlation_targets(cor_dataframe,        cor_thresholds)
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

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 2. Level 2 binding genesets (pairwise and higher-order intersections)
#############################################

get_binding_genesets_level2 <- function(infiles, outfile) {

    # Read Level 1 gene sets (strategy encodes base name + threshold, e.g. "distance_1000")
    level1_dataframe <- fread(infiles[1])

    # Parse base strategy name (everything before the last underscore)
    level1_dataframe[, base_strategy := sub('_[^_]*$', '', strategy)]

    # Build nested structure: sets[[base_strategy]] is a named list [[strategy]] = gene_id vector
    # strategies within each base are ordered by their numeric threshold value
    base_strategies <- sort(unique(level1_dataframe$base_strategy))
    sets <- lapply(setNames(base_strategies, base_strategies), function(s) {
        sub_dt      <- level1_dataframe[base_strategy == s]
        strat_names <- unique(sub_dt$strategy)
        strat_names <- strat_names[order(as.numeric(sub('.*_', '', strat_names)))]
        lapply(setNames(strat_names, strat_names), function(strat) {
            sub_dt[strategy == strat]$gene_id
        })
    })
    n_thresh <- length(sets[[base_strategies[1]]])

    # Compute intersections for all subsets of size 2+
    # Combined strategy name encodes each component's base name and threshold
    result_dataframe <- rbindlist(lapply(2:length(base_strategies), function(k) {
        combos <- combn(base_strategies, k, simplify=FALSE)
        rbindlist(lapply(combos, function(combo) {
            rbindlist(lapply(seq_len(n_thresh), function(i) {
                gene_ids      <- Reduce(intersect, lapply(combo, function(s) sets[[s]][[i]]))
                if (length(gene_ids) == 0L) return(NULL)
                combined_name <- paste(sapply(combo, function(s) names(sets[[s]])[i]), collapse='+')
                data.table(strategy=combined_name, gene_id=gene_ids)
            }))
        }))
    }))

    message(glue('Level 2 result rows: {format(nrow(result_dataframe), big.mark=",")}'))

    # Write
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
    de_file <- infiles[1]
    l1_file <- infiles[2]
    l2_file <- infiles[3]

    # Parse dataset_id and tf_gene_name from outfile
    base_name    <- sub('-enrichment\\.tsv\\.gz$', '', basename(outfile))
    dataset_id   <- as.integer(sub('-.*', '', base_name))
    tf_gene_name <- sub('^[0-9]+-', '', base_name)
    message(glue('dataset_id={dataset_id}, tf_gene_name={tf_gene_name}'))

    # Read DE gene sets
    de_dataframe <- fread(de_file)

    # Read level 1 and level 2 binding gene sets (both: strategy, gene_id)
    l1_dataframe <- fread(l1_file)
    l2_dataframe <- fread(l2_file)

    # Combine and build flat target gene set list: [[strategy]] = gene_id vector
    target_dataframe <- rbind(l1_dataframe, l2_dataframe)
    strategies       <- unique(target_dataframe$strategy)
    target_sets_list <- lapply(setNames(strategies, strategies), function(strat) {
        target_dataframe[strategy == strat]$gene_id
    })
    message(glue('Strategies: {length(strategies)}'))

    # Background universe
    tss_present_genes <- unique(target_dataframe$gene_id)

    # Run Fisher enrichment per gRNA
    n_top     <- 500L
    grna_rows <- unique(de_dataframe[, .(grna_id, grna_name)])

    # For each gRNA, define up/down/abs gene sets and run Fisher enrichment across all strategies
    results <- lapply(seq_len(nrow(grna_rows)), function(i) {
        grna_row <- grna_rows[i]
        de_grna  <- de_dataframe[grna_id == grna_row$grna_id]
        if (nrow(de_grna) == 0L) return(NULL)

        # Count genes detectable in both DE and target spaces as background
        n_background <- uniqueN(de_grna$gene_id[de_grna$gene_id %in% tss_present_genes])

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
