#################################################################
#################################################################
############### SOX4-SOX11 analysis - R Support #################
#################################################################
#################################################################

#############################################
########## 1. Load libraries
#############################################
##### 1. General support #####
suppressPackageStartupMessages(require(data.table))
suppressPackageStartupMessages(require(dplyr))

##### 2. Other libraries #####

#######################################################
#######################################################
########## S1. SOX4/Sox11 ES0h target genes and networks
#######################################################
#######################################################

#############################################
########## 1. ATAC peaks overlapping SOX4/Sox11 binding data (motif or CUT&RUN, per TF)
#############################################

get_atac_peaks_with_tf_overlap <- function(infiles, outfile) {

    # Library

    # GRanges class and overlap operations
    library(GenomicRanges)

    # import() for narrowPeak format
    library(rtracklayer)

    # Split infiles
    atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
    genrich_peak_file     <- infiles[grepl('genrich.narrowPeak', infiles)]
    tf_binding_file       <- infiles[grepl('_all.bed$|clean_peaks', infiles)]

    # Read atac peak table
    atac_dataframe <- fread(atac_peak_table_file)

    # Build GRanges, 0-based start -> 1-based, keep atac_peak_id as metadata
    atac_ranges <- GRanges(seqnames = atac_dataframe$chr,
                            ranges = IRanges(start = atac_dataframe$start + 1L, end = atac_dataframe$end),
                            atac_peak_id = atac_dataframe$atac_peak_id)

    # Read Genrich peaks and restrict to ES_0h-accessible atac peaks
    genrich_ranges <- import(genrich_peak_file, format = 'narrowPeak')

    # Keep only atac peaks overlapping an accessible Genrich peak
    es_accessible_atac_ranges <- atac_ranges[overlapsAny(atac_ranges, genrich_ranges, ignore.strand = TRUE)]

    # Read TF binding data (motif footprints or CUT&RUN peaks) and build ranges

    # CUT&RUN beds are named '*_clean_peaks.bed'; motif beds are not
    is_cutrun <- grepl('clean_peaks', tf_binding_file)
    if (is_cutrun) {

        # CUT&RUN narrowPeak-like columns
        cutrun_col_names <- c('chrom', 'start', 'end', 'name', 'score', 'strand', 'signalValue', 'pValue', 'qValue', 'summit')

        # Skip the '#chrom' header row
        tf_dataframe <- fread(tf_binding_file, skip = 1, header = FALSE, col.names = cutrun_col_names)

        # Strip 'chr' prefix to match the pipeline's bare-number seqnames, 0-based -> 1-based
        tf_ranges <- GRanges(seqnames = gsub('^chr', '', tf_dataframe$chrom),
                              ranges = IRanges(start = tf_dataframe$start + 1L, end = tf_dataframe$end))

        # CUT&RUN peaks require a minimum 50bp overlap with the atac peak
        overlap_type <- 'any'
        min_overlap <- 50L

        # Normalize to generic chromosome/coordinates/id columns for the output
        tf_feature_dataframe <- data.table(tf_chr = tf_dataframe$chrom, tf_start = tf_dataframe$start,
                                            tf_end = tf_dataframe$end, tf_id = tf_dataframe$name)

    } else {

        # TOBIAS motif footprint bed columns (motif + underlying atac peak)
        motif_col_names <- c('tfbs_chr', 'tfbs_start', 'tfbs_end', 'tfbs_name', 'tfbs_score', 'tfbs_strand',
                              'peak_chr', 'peak_start', 'peak_end', 'atac_peak_name', 'peak_score', 'peak_strand', 'footprint_score')
        tf_dataframe <- fread(tf_binding_file, col.names = motif_col_names)

        # Motif coordinates only, 0-based -> 1-based
        tf_ranges <- GRanges(seqnames = tf_dataframe$tfbs_chr,
                              ranges = IRanges(start = tf_dataframe$tfbs_start + 1L, end = tf_dataframe$tfbs_end))

        # Motifs require full containment within the atac peak
        overlap_type <- 'within'
        min_overlap <- 0L

        # Normalize to generic chromosome/coordinates/id columns for the output
        tf_feature_dataframe <- data.table(tf_chr = tf_dataframe$tfbs_chr, tf_start = tf_dataframe$tfbs_start,
                                            tf_end = tf_dataframe$tfbs_end, tf_id = tf_dataframe$tfbs_name)

    }

    # Get atac peaks overlapping the tf binding data
    overlap_hits <- findOverlaps(tf_ranges, es_accessible_atac_ranges, type = overlap_type, minoverlap = min_overlap, ignore.strand = TRUE)

    # Pair each tf feature hit with the atac peak it overlaps
    atac_hit_dataframe <- data.table(atac_peak_id = es_accessible_atac_ranges$atac_peak_id[subjectHits(overlap_hits)])
    result_dataframe <- cbind(atac_hit_dataframe, tf_feature_dataframe[queryHits(overlap_hits)])

    # Add atac peak chromosome, coordinates, and name
    result_dataframe <- merge(result_dataframe, atac_dataframe, by = 'atac_peak_id')

    # Order columns: atac peak info first, then tf feature info
    setcolorder(result_dataframe, c('atac_peak_id', 'chr', 'start', 'end', 'atac_peak_name', 'tf_chr', 'tf_start', 'tf_end', 'tf_id'))

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. TF-bound ATAC peaks linked to genes (TSS or Multiome linkage)
#############################################

get_tf_to_gene_links <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Split infiles
    tf_to_atac_file <- infiles[grepl('tf_to_atac_peak_overlap', infiles)]

    # Read tf-to-atac peak overlap table
    tf_to_atac_dataframe <- fread(tf_to_atac_file)

    # Dispatch on linkage modality
    is_tss <- any(grepl('TSS_ranges', infiles))
    if (is_tss) {

        # TSS bed file
        tss_bed_file <- infiles[grepl('TSS_ranges', infiles)]

        # Build tf feature ranges, normalizing 'chr' prefix (present on CUT&RUN, absent on motif), 0-based -> 1-based
        tf_ranges <- GRanges(seqnames = gsub('^chr', '', tf_to_atac_dataframe$tf_chr),
                              ranges = IRanges(start = tf_to_atac_dataframe$tf_start + 1L, end = tf_to_atac_dataframe$tf_end))

        # Read TSS positions (1bp features) and parse gene_id/gene_name out of the promoter name
        tss_dataframe <- fread(tss_bed_file, header = FALSE,
                                col.names = c('chr', 'start', 'end', 'name', 'score', 'strand')) %>%
            mutate(gene_id   = sub('_.*', '', name),
                   gene_name = sub('^[^_]+_(.*)_promoter_[0-9]+$', '\\1', name))
        tss_ranges <- GRanges(seqnames = tss_dataframe$chr,
                               ranges = IRanges(start = tss_dataframe$start + 1L, end = tss_dataframe$end))

        # Extend tf features by the distance threshold to catch nearby TSSs
        max_distance_bp <- 500L
        tf_ranges_extended <- tf_ranges + max_distance_bp

        # Link tf features to TSSs within the distance threshold
        overlap_hits <- findOverlaps(tf_ranges_extended, tss_ranges, ignore.strand = TRUE)

        # Compute the actual tf feature - TSS distance
        distance_bp <- distance(tf_ranges[queryHits(overlap_hits)], tss_ranges[subjectHits(overlap_hits)])

        # Build one row per tf feature - gene link
        result_dataframe <- tf_to_atac_dataframe %>%
            dplyr::slice(queryHits(overlap_hits)) %>%
            bind_cols(tss_dataframe %>% dplyr::slice(subjectHits(overlap_hits)) %>%
                          select(tss_chr = chr, tss_start = start, tss_end = end, gene_id, gene_name)) %>%
            mutate(distance_bp = distance_bp)

    } else {

        # SCENT multiome links file
        scent_file <- infiles[grepl('scent_merged', infiles)]

        # Build atac peak ranges, 0-based -> 1-based
        atac_ranges <- GRanges(seqnames = tf_to_atac_dataframe$chr,
                                ranges = IRanges(start = tf_to_atac_dataframe$start + 1L, end = tf_to_atac_dataframe$end))

        # Read scent links, keep significant positive ES-stage links, and parse the peak coordinates
        scent_dataframe <- fread(scent_file) %>%
            filter(cell_type == 'ES', padj < 0.05, beta > 0) %>%
            mutate(multiome_chr   = sub('^chr', '', sub(':.*', '', peak)),
                   multiome_start = as.integer(sub('.*:', '', sub('-.*', '', peak))),
                   multiome_end   = as.integer(sub('.*-', '', peak)))
        multiome_ranges <- GRanges(seqnames = scent_dataframe$multiome_chr,
                                    ranges = IRanges(start = scent_dataframe$multiome_start, end = scent_dataframe$multiome_end))

        # Link atac peaks to significant multiome links overlapping by at least 50bp
        min_overlap_bp <- 50L
        overlap_hits <- findOverlaps(atac_ranges, multiome_ranges, minoverlap = min_overlap_bp, ignore.strand = TRUE)

        # Build one row per atac peak - gene link
        result_dataframe <- tf_to_atac_dataframe %>%
            dplyr::slice(queryHits(overlap_hits)) %>%
            bind_cols(scent_dataframe %>% dplyr::slice(subjectHits(overlap_hits)) %>%
                          select(multiome_chr, multiome_start, multiome_end, gene_name = gene, beta, padj))

    }

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 3. Gene sets (one per TF x binding type x linkage combination)
#############################################

write_tf_to_gene_geneset <- function(infile, outfile) {

    # Read
    gene_names <- fread(infile, select = 'gene_name') %>%
        distinct(gene_name) %>%
        pull(gene_name)

    # Write
    writeLines(gene_names, outfile)
}

#############################################
########## 4. Background gene sets (TSS or Multiome linkage, TF-agnostic)
#############################################

write_tf_to_gene_background <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Dispatch on linkage modality
    is_tss <- any(grepl('TSS_ranges', infiles))
    if (is_tss) {

        # Split infiles
        atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
        genrich_peak_file     <- infiles[grepl('genrich.narrowPeak', infiles)]
        tss_bed_file          <- infiles[grepl('TSS_ranges', infiles)]

        # Read atac peak table and restrict to ES_0h-accessible peaks
        atac_dataframe <- fread(atac_peak_table_file)
        atac_ranges <- GRanges(seqnames = atac_dataframe$chr,
                                ranges = IRanges(start = atac_dataframe$start + 1L, end = atac_dataframe$end))
        genrich_ranges <- import(genrich_peak_file, format = 'narrowPeak')
        es_accessible_atac_ranges <- atac_ranges[overlapsAny(atac_ranges, genrich_ranges, ignore.strand = TRUE)]

        # Read TSS positions and parse gene_name out of the promoter name
        tss_dataframe <- fread(tss_bed_file, header = FALSE,
                                col.names = c('chr', 'start', 'end', 'name', 'score', 'strand')) %>%
            mutate(gene_name = sub('^[^_]+_(.*)_promoter_[0-9]+$', '\\1', name))
        tss_ranges <- GRanges(seqnames = tss_dataframe$chr,
                               ranges = IRanges(start = tss_dataframe$start + 1L, end = tss_dataframe$end))

        # Extend accessible atac peaks by the same distance threshold used for the foreground linkage
        max_distance_bp <- 500L
        es_accessible_atac_ranges_extended <- es_accessible_atac_ranges + max_distance_bp

        # Background: any gene whose TSS is near an ES_0h-accessible atac peak, regardless of TF
        overlap_hits <- findOverlaps(es_accessible_atac_ranges_extended, tss_ranges, ignore.strand = TRUE)
        gene_names <- tss_dataframe %>%
            dplyr::slice(subjectHits(overlap_hits)) %>%
            distinct(gene_name) %>%
            pull(gene_name)

    } else {

        # Split infiles
        scent_file <- infiles[grepl('scent_merged', infiles)]

        # Background: any gene with a significant, positive ES-stage multiome link, regardless of TF
        gene_names <- fread(scent_file) %>%
            filter(cell_type == 'ES', padj < 0.05, beta > 0) %>%
            distinct(gene) %>%
            pull(gene)

    }

    # Write
    writeLines(gene_names, outfile)
}

#############################################
########## 5. Merge gene lists (reused for TF merge, linkage merge, and background merge)
#############################################

merge_gene_lists <- function(infiles, outfile) {

    # Read
    gene_names <- infiles %>%
        lapply(readLines) %>%
        unlist() %>%
        unique()

    # Write
    writeLines(gene_names, outfile)
}

#############################################
########## 6. GO Biological Process enrichment (gprofiler)
#############################################

run_gprofiler_go_bp <- function(infiles, outfile) {

    # Library
    library(gprofiler2)

    # Split infiles
    geneset_file    <- infiles[grepl('geneset', basename(infiles))]
    background_file <- infiles[grepl('background', basename(infiles))]

    # Read
    foreground_genes <- readLines(geneset_file)
    background_genes <- readLines(background_file)

    # Run
    gost_result <- gost(query = foreground_genes, organism = 'hsapiens', custom_bg = background_genes,
                         sources = 'GO:BP', evcodes = TRUE, correction_method = 'fdr')

    # Build result table (gost() returns NULL when nothing is significant)
    if (is.null(gost_result)) {
        result_dataframe <- data.table()
    } else {
        result_dataframe <- as.data.table(gost_result$result) %>%
            select(-any_of('parents'))
    }

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 7. TF-target enrichment/depletion in ES dKO differential expression
#############################################

test_dko_target_enrichment <- function(infiles, outfile) {

    # Split infiles
    de_file       <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    geneset_files <- infiles[!grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]

    # Read the DE table, drop untested genes, and collapse duplicate gene_name rows (different
    # gene_id's sharing a symbol) by keeping the highest-baseMean (dominant transcript) row
    de_dataframe <- fread(de_file) %>%
        filter(!is.na(padj)) %>%
        arrange(desc(baseMean)) %>%
        distinct(gene_name, .keep_all = TRUE)

    # Define the up/down/universe gene sets
    up_genes       <- de_dataframe %>% filter(padj < 0.05, log2FoldChange > 1) %>% pull(gene_name)
    down_genes     <- de_dataframe %>% filter(padj < 0.05, log2FoldChange < -1) %>% pull(gene_name)
    universe_genes <- de_dataframe %>% pull(gene_name)
    direction_gene_lists <- list(up = up_genes, down = down_genes)

    # Test every gene set against both directions
    result_dataframe <- lapply(geneset_files, function(geneset_file) {

        # Get the geneset label and source tier from the file path, and restrict target genes to the DE-testable universe
        geneset      <- sub('\\.txt$', '', basename(geneset_file))
        source_tier  <- basename(dirname(geneset_file))
        target_genes <- readLines(geneset_file) %>% intersect(universe_genes)

        lapply(names(direction_gene_lists), function(direction) {

            direction_genes <- direction_gene_lists[[direction]]

            # Build the 2x2 contingency table (target x direction) and run Fisher's exact test
            n_overlap <- length(intersect(target_genes, direction_genes))
            contingency_table <- matrix(
                c(n_overlap,
                  length(target_genes) - n_overlap,
                  length(direction_genes) - n_overlap,
                  length(universe_genes) - length(union(target_genes, direction_genes))),
                nrow = 2
            )
            fisher_result <- fisher.test(contingency_table)

            data.table(geneset = geneset, source_tier = source_tier, direction = direction,
                       n_universe = length(universe_genes), n_direction = length(direction_genes),
                       n_target = length(target_genes), n_overlap = n_overlap,
                       odds_ratio = unname(fisher_result$estimate),
                       ci_lower = fisher_result$conf.int[1], ci_upper = fisher_result$conf.int[2],
                       p_value = fisher_result$p.value)
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Adjust for multiple testing across all gene set x direction tests
    result_dataframe <- result_dataframe %>%
        mutate(padj = p.adjust(p_value, method = 'BH'))

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#######################################################
#######################################################
########## S2. Fixed +/-500bp TSS-window TF binding overlap (width-confound-free)
#######################################################
#######################################################

#############################################
########## 1. Extract fixed TSS windows
#############################################

get_tss_windows <- function(infile, outfile) {

    # Read TSS positions (1bp features) and parse gene_id/gene_name out of the promoter name
    tss_dataframe <- fread(infile, header = FALSE,
                            col.names = c('chr', 'start', 'end', 'name', 'score', 'strand')) %>%
        mutate(gene_id   = sub('_.*', '', name),
               gene_name = sub('^[^_]+_(.*)_promoter_[0-9]+$', '\\1', name))

    # Extend to a fixed +/-500bp window around each TSS
    window_bp <- 500L
    result_dataframe <- tss_dataframe %>%
        mutate(start = pmax(0L, start - window_bp), end = end + window_bp)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 1b. Restrict fixed TSS windows to ES_0h-accessible ones
#############################################

get_accessible_tss_windows <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    region_file  <- infiles[grepl('tss_window', basename(infiles))]
    genrich_file <- infiles[grepl('genrich.narrowPeak', basename(infiles))]

    # Read tss windows and Genrich peaks
    region_dataframe <- fread(region_file)
    region_ranges <- GRanges(seqnames = region_dataframe$chr,
                              ranges = IRanges(start = region_dataframe$start + 1L, end = region_dataframe$end))
    genrich_ranges <- import(genrich_file, format = 'narrowPeak')

    # Restrict to windows overlapping an ES_0h-accessible peak
    result_dataframe <- region_dataframe[overlapsAny(region_ranges, genrich_ranges, ignore.strand = TRUE)]

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. Overlap fixed windows against raw TF binding data
#############################################

get_tss_window_tf_overlap <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Split infiles
    region_file     <- infiles[grepl('tss_window', basename(infiles))]
    tf_binding_file <- infiles[!grepl('tss_window', basename(infiles))]

    # Read tss windows
    region_dataframe <- fread(region_file)
    region_ranges <- GRanges(seqnames = region_dataframe$chr,
                              ranges = IRanges(start = region_dataframe$start + 1L, end = region_dataframe$end))

    # Read TF binding data (motif footprints or CUT&RUN peaks) and build ranges

    # CUT&RUN beds are named '*_clean_peaks.bed'; motif beds are not
    is_cutrun <- grepl('clean_peaks', tf_binding_file)
    if (is_cutrun) {

        # CUT&RUN narrowPeak-like columns
        cutrun_col_names <- c('chrom', 'start', 'end', 'name', 'score', 'strand', 'signalValue', 'pValue', 'qValue', 'summit')

        # Skip the '#chrom' header row
        tf_dataframe <- fread(tf_binding_file, skip = 1, header = FALSE, col.names = cutrun_col_names)

        # Strip 'chr' prefix to match the pipeline's bare-number seqnames, 0-based -> 1-based
        tf_ranges <- GRanges(seqnames = gsub('^chr', '', tf_dataframe$chrom),
                              ranges = IRanges(start = tf_dataframe$start + 1L, end = tf_dataframe$end))

        # Normalize to generic chromosome/coordinates/id columns for the output
        tf_feature_dataframe <- data.table(tf_chr = tf_dataframe$chrom, tf_start = tf_dataframe$start,
                                            tf_end = tf_dataframe$end, tf_id = tf_dataframe$name)

    } else {

        # TOBIAS motif footprint bed columns (motif + underlying atac peak)
        motif_col_names <- c('tfbs_chr', 'tfbs_start', 'tfbs_end', 'tfbs_name', 'tfbs_score', 'tfbs_strand',
                              'peak_chr', 'peak_start', 'peak_end', 'atac_peak_name', 'peak_score', 'peak_strand', 'footprint_score')
        tf_dataframe <- fread(tf_binding_file, col.names = motif_col_names)

        # Motif coordinates only, 0-based -> 1-based
        tf_ranges <- GRanges(seqnames = tf_dataframe$tfbs_chr,
                              ranges = IRanges(start = tf_dataframe$tfbs_start + 1L, end = tf_dataframe$tfbs_end))

        # Normalize to generic chromosome/coordinates/id columns for the output
        tf_feature_dataframe <- data.table(tf_chr = tf_dataframe$tfbs_chr, tf_start = tf_dataframe$tfbs_start,
                                            tf_end = tf_dataframe$tfbs_end, tf_id = tf_dataframe$tfbs_name)

    }

    # Get tss windows overlapping the tf binding data (fixed window size - no minoverlap/type needed)
    overlap_hits <- findOverlaps(tf_ranges, region_ranges, ignore.strand = TRUE)

    # Pair each tf feature hit with the tss window it overlaps
    result_dataframe <- region_dataframe %>%
        dplyr::slice(subjectHits(overlap_hits)) %>%
        bind_cols(tf_feature_dataframe %>% dplyr::slice(queryHits(overlap_hits)))

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}
