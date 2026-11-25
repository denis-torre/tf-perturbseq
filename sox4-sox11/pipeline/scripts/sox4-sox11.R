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
########## S1. TSS definition (Ensembl GRCh38.112, CAGE + ATAC two-tier)
#######################################################
#######################################################

#############################################
########## 1. CAGE- and ATAC-supported TSS regions
#############################################

define_tss_regions <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)
    library(glue)

    # Split infiles
    cage_file       <- infiles[grepl('cage_best_promoters', infiles)]
    atac_file       <- infiles[grepl('accessible_promoters', infiles)]
    gene_names_file <- infiles[grepl('gene_names', infiles)]

    # Read gene names
    gene_dataframe <- fread(gene_names_file)

    # Tier 1: CAGE-supported promoters (run across all transcripts), strip the Ensembl version suffix
    cage_dataframe <- fread(cage_file) %>%
        mutate(gene_id = gsub('\\..*', '', gene_id), promoter_source = 'cage') %>%
        select(gene_id, promoter_seqnames, promoter_start, promoter_name, promoter_source) %>%
        distinct()

    # Tier 2: ATAC-supported promoters (ES_0h, run across all transcripts) - one promoter per gene per
    # accessible peak (find_accessible_promoters already picks the closest-to-summit promoter within each peak)
    atac_dataframe <- fread(atac_file) %>%
        mutate(promoter_source = 'atac') %>%
        select(gene_id, promoter_seqnames, promoter_start, promoter_name, promoter_source) %>%
        distinct()

    # Record raw per-gene source coverage (before tier priority) for the summary notebook
    coverage_dataframe <- full_join(
        cage_dataframe %>% distinct(gene_id) %>% mutate(has_cage = TRUE),
        atac_dataframe %>% distinct(gene_id) %>% mutate(has_atac = TRUE),
        by = 'gene_id'
    ) %>%
        mutate(has_cage = !is.na(has_cage), has_atac = !is.na(has_atac),
               used_source = ifelse(has_cage, 'cage', 'atac'))

    # Merge tiers: keep every CAGE promoter, and every ATAC promoter for genes CAGE didn't cover.
    # Genes with no resolvable symbol (absent from the lookup table, or present but symbol-less -
    # Ensembl's own table sets gene_name == gene_id for many unnamed loci, mostly lncRNAs) are kept,
    # not dropped - promoter_name aliases them to their Ensembl ID so every gene gets a window, and
    # downstream gene-set/background writers record gene_id and gene_name as separate columns so
    # symbol-less genes stay distinguishable rather than silently posing as a real gene symbol
    promoter_dataframe <- bind_rows(
        cage_dataframe,
        atac_dataframe %>% filter(!gene_id %in% cage_dataframe$gene_id)
    ) %>%
        arrange(promoter_seqnames, promoter_start) %>%
        left_join(gene_dataframe, by = 'gene_id') %>%
        mutate(gene_name = ifelse(is.na(gene_name), gene_id, gene_name)) %>%
        group_by(gene_id, gene_name) %>%
        mutate(promoter_number = row_number(), promoter_name = glue('{gene_id}_{gene_name}_promoter_{promoter_number}')) %>%
        ungroup()

    # Build ranges (1bp TSS position per promoter)
    promoter_ranges <- makeGRangesFromDataFrame(promoter_dataframe,
        seqnames.field = 'promoter_seqnames', start.field = 'promoter_start', end.field = 'promoter_start')
    names(promoter_ranges) <- promoter_dataframe$promoter_name

    # Write
    export(promoter_ranges, outfile)

    # Write per-gene source coverage summary (for the source-coverage figure notebook)
    coverage_outfile <- gsub('TSS_ranges-at_tss.bed', 'promoter_source_coverage.tsv', outfile)
    fwrite(coverage_dataframe, coverage_outfile, sep = '\t')
}

#######################################################
#######################################################
########## S2. TSS windows
#######################################################
#######################################################

#############################################
########## 1. Fixed +/-500bp TSS windows
#############################################

get_tss_windows <- function(infile, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Read
    tss_ranges <- import(infile, format = 'bed')

    # Extend to a fixed +/-500bp window around each TSS
    window_bp <- 500L
    tss_window_ranges <- tss_ranges
    start(tss_window_ranges) <- pmax(1L, start(tss_ranges) - window_bp)
    end(tss_window_ranges)   <- end(tss_ranges) + window_bp

    # Write
    export(tss_window_ranges, outfile)
}

#############################################
########## 2. Restrict windows to ES_0h-accessible regions
#############################################

get_accessible_tss_windows <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    tss_window_file <- infiles[grepl('tss_window_500bp', infiles)]
    genrich_file    <- infiles[grepl('genrich.narrowPeak', infiles)]

    # Read
    tss_window_ranges <- import(tss_window_file, format = 'bed')
    genrich_ranges    <- import(genrich_file, format = 'narrowPeak')

    # Filter to windows overlapping an ES_0h-accessible peak
    result_ranges <- tss_window_ranges[overlapsAny(tss_window_ranges, genrich_ranges, ignore.strand = TRUE)]

    # Write
    export(result_ranges, outfile)
}

#############################################
########## 3. Overlap windows against SOX4/SOX11 binding data (motif or CUT&RUN, per TF)
#############################################

get_tss_window_tf_overlap <- function(infiles, outfile) {

    # Library

    # GRanges class and overlap operations
    library(GenomicRanges)

    # import() for BED format
    library(rtracklayer)

    # Split infiles
    tss_window_file <- infiles[grepl('tss_window_500bp', infiles)]
    tf_binding_file <- infiles[grepl('_all.bed$|clean_peaks', infiles)]

    # Read tss windows
    tss_window_ranges <- import(tss_window_file, format = 'bed')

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

        # CUT&RUN peaks require a minimum 50bp overlap with the tss window
        overlap_type <- 'any'
        min_overlap  <- 50L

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

        # Motifs require full containment within the tss window
        overlap_type <- 'within'
        min_overlap  <- 0L

        # Normalize to generic chromosome/coordinates/id columns for the output
        tf_feature_dataframe <- data.table(tf_chr = tf_dataframe$tfbs_chr, tf_start = tf_dataframe$tfbs_start,
                                            tf_end = tf_dataframe$tfbs_end, tf_id = tf_dataframe$tfbs_name)

    }

    # Get tss windows overlapping the tf binding data
    overlap_hits <- findOverlaps(tf_ranges, tss_window_ranges, type = overlap_type, minoverlap = min_overlap, ignore.strand = TRUE)

    # Pair each tf feature hit with the tss window it overlaps, 1-based -> 0-based
    window_hit_dataframe <- data.table(window_chr   = as.character(seqnames(tss_window_ranges))[subjectHits(overlap_hits)],
                                        window_start = start(tss_window_ranges)[subjectHits(overlap_hits)] - 1L,
                                        window_end   = end(tss_window_ranges)[subjectHits(overlap_hits)],
                                        window_name  = tss_window_ranges$name[subjectHits(overlap_hits)])
    result_dataframe <- cbind(window_hit_dataframe, tf_feature_dataframe[queryHits(overlap_hits)])

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 4. Gene sets (gene_id + gene_name per gene)
#############################################

write_tss_window_geneset <- function(infile, outfile) {

    # Read and parse gene_id/gene_name out of the window name; genes with no resolved symbol were
    # aliased to their gene_id upstream (gene_id == gene_name) - recover that as a missing gene_name
    # rather than keeping the duplicate, so downstream code can tell a real symbol from a placeholder
    result_dataframe <- fread(infile, select = 'window_name') %>%
        mutate(gene_id   = sub('^([^_]+)_.*_promoter_[0-9]+$', '\\1', window_name),
               gene_name = sub('^[^_]+_(.*)_promoter_[0-9]+$', '\\1', window_name),
               gene_name = ifelse(gene_name == gene_id, NA_character_, gene_name)) %>%
        distinct(gene_id, gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 5. Merged gene sets (SOX4+SOX11 union, per binding type)
#############################################

merge_gene_lists <- function(infiles, outfile) {

    # Read and combine, then dedupe by gene_id (keep a resolved gene_name over a missing one if either input has it)
    result_dataframe <- infiles %>%
        lapply(fread) %>%
        bind_rows() %>%
        arrange(gene_id, gene_name) %>%
        distinct(gene_id, .keep_all = TRUE)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 6. Background genes (any TOBIAS motif footprint, all TFs)
#############################################

get_tss_window_background <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    tss_window_file <- infiles[grepl('tss_window_500bp', infiles)]
    tobias_dir      <- infiles[grepl('04-tf_binding', infiles)]

    # Read tss windows
    tss_window_ranges <- import(tss_window_file, format = 'bed')

    # Read every TF's motif footprints for this stage (coordinates only, same '_all.bed' evidence used per-TF)
    motif_files <- list.files(tobias_dir, pattern = '_all.bed$', recursive = TRUE, full.names = TRUE)
    motif_dataframe <- rbindlist(lapply(motif_files, fread, select = 1:3, col.names = c('tfbs_chr', 'tfbs_start', 'tfbs_end')))

    # Build ranges, 0-based -> 1-based
    motif_ranges <- GRanges(seqnames = motif_dataframe$tfbs_chr,
                             ranges = IRanges(start = motif_dataframe$tfbs_start + 1L, end = motif_dataframe$tfbs_end))

    # Keep tss windows containing at least one motif footprint (same full-containment criterion as the per-TF motif overlap)
    overlap_hits <- findOverlaps(motif_ranges, tss_window_ranges, type = 'within', ignore.strand = TRUE)
    background_ranges <- tss_window_ranges[unique(subjectHits(overlap_hits))]

    # Parse gene_id/gene_name out of the window name; recover a missing gene_name from the gene_id alias (see write_tss_window_geneset)
    result_dataframe <- data.table(window_name = background_ranges$name) %>%
        mutate(gene_id   = sub('^([^_]+)_.*_promoter_[0-9]+$', '\\1', window_name),
               gene_name = sub('^[^_]+_(.*)_promoter_[0-9]+$', '\\1', window_name),
               gene_name = ifelse(gene_name == gene_id, NA_character_, gene_name)) %>%
        distinct(gene_id, gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 7. GO Biological Process enrichment (gprofiler, run twice - pure Ensembl ID vs symbol+ID fallback)
#############################################

run_gprofiler_go_bp <- function(infiles, outfileRoot) {

    # Library
    library(gprofiler2)
    library(glue)

    # Split infiles
    geneset_file    <- infiles[grepl('geneset', basename(infiles))]
    background_file <- infiles[grepl('background', basename(infiles))]

    # Read
    geneset_dataframe    <- fread(geneset_file)
    background_dataframe <- fread(background_file)

    # The background is always symbol-based (falling back to the Ensembl ID only for symbol-less
    # genes) regardless of query ID mode - an ENSG-formatted custom_bg was empirically confirmed to
    # silently zero out every result (verified directly against the live API: same query, same
    # background genes, only the ID format changed), while a symbol-formatted background works
    # correctly. Only the query itself varies between the two ID modes being compared.
    background_genes <- coalesce(background_dataframe$gene_name, background_dataframe$gene_id)

    # Two ID modes tested against the same underlying gene set and the same (symbol) background:
    # 'ensg' queries every gene's Ensembl ID (a single, unambiguous ID space); 'symbol' queries the
    # gene symbol where resolved, falling back to the Ensembl ID for symbol-less genes (the mixed
    # representation gprofiler queries used previously)
    id_modes <- list(
        ensg   = geneset_dataframe$gene_id,
        symbol = coalesce(geneset_dataframe$gene_name, geneset_dataframe$gene_id)
    )

    # Loop over both ID modes
    for (id_mode in names(id_modes)) {

        # Run
        gost_result <- gost(query = id_modes[[id_mode]], organism = 'hsapiens', custom_bg = background_genes,
                             sources = 'GO:BP', evcodes = TRUE, correction_method = 'fdr')

        # Build result table (gost() returns NULL when nothing is significant)
        if (is.null(gost_result)) {
            result_dataframe <- data.table()
        } else {
            result_dataframe <- as.data.table(gost_result$result) %>%
                select(-any_of('parents'))
        }

        # Get outfile
        outfile <- glue(outfileRoot)

        # Write
        fwrite(result_dataframe, outfile, sep = '\t')
    }
}

#############################################
########## 8. clusterProfiler GO:BP enrichResult objects (saved as .rds for reuse)
#############################################

run_clusterprofiler_go_bp <- function(infiles, outfile) {

    # Library
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(glue)

    # Split infiles
    geneset_file    <- infiles[grepl('geneset', basename(infiles))]
    background_file <- infiles[grepl('background', basename(infiles))]

    # Read (Ensembl gene IDs in the gene_id column)
    geneset_dataframe    <- fread(geneset_file)
    background_dataframe <- fread(background_file)

    # GO:BP overrepresentation on the same gene set and background as the g:Profiler
    # step (step 7), so the two enrichments are directly comparable. maxGSSize is
    # raised far above clusterProfiler's default of 500: the broad
    # transcriptional-regulation terms that carry the g:Profiler signal have term
    # sizes in the thousands, and with the default cap nothing survives FDR
    # correction against the accessible-promoter background.
    enrich_result <- enrichGO(
        gene          = geneset_dataframe$gene_id,
        universe      = background_dataframe$gene_id,
        OrgDb         = org.Hs.eg.db,
        keyType       = 'ENSEMBL',
        ont           = 'BP',
        pAdjustMethod = 'BH',
        pvalueCutoff  = 0.05,
        qvalueCutoff  = 0.05,
        minGSSize     = 10,
        maxGSSize     = 5000,
        readable      = TRUE
    )

    # enrichGO() returns NULL only when no query gene maps to the ontology
    if (is.null(enrich_result)) {
        saveRDS(NULL, outfile)
        fwrite(data.table(), gsub('\\.rds$', '.tsv', outfile), sep = '\t')
        return(invisible(NULL))
    }

    # Precompute pairwise term similarity so the saved object can be handed straight
    # to emapplot()/treeplot() later without recomputing it
    if (nrow(as.data.frame(enrich_result)) > 1) {
        enrich_result <- enrichplot::pairwise_termsim(enrich_result)
    }

    # Save the enrichResult object for reuse, plus a flat table of the significant terms
    saveRDS(enrich_result, outfile)
    fwrite(as.data.frame(enrich_result), gsub('\\.rds$', '.tsv', outfile), sep = '\t')
}

#############################################
########## 9. Lollipop charts (top 15 terms per term-size category)
#############################################

plot_gprofiler_lollipop <- function(infile, outfile) {

    # Library
    library(ggplot2)
    library(glue)

    # Get a clean gene set label from the file name
    geneset_label <- infile %>%
        basename() %>%
        gsub('ES_0h-', '', .) %>%
        gsub('-tss_window-gprofiler_go_bp', '', .) %>%
        gsub('\\.tsv$', '', .)

    # Drop overly generic terms, bucket the rest by size, then take the top 15 most significant per bucket
    max_term_size <- 3000
    size_levels <- c('large', 'medium', 'small')
    plot_dataframe <- fread(infile) %>%
        filter(term_size < max_term_size) %>%
        mutate(size_category = case_when(term_size < 100 ~ 'small',
                                          term_size < 500 ~ 'medium',
                                          TRUE ~ 'large'),
               size_category = factor(size_category, levels = size_levels)) %>%
        group_by(size_category) %>%
        arrange(p_value) %>%
        slice_head(n = 15) %>%
        ungroup() %>%
        arrange(size_category, p_value) %>%
        mutate(neg_log10_fdr = -log10(p_value),
               term_name = factor(term_name, levels = rev(term_name)))

    # Plot
    gp <- ggplot(plot_dataframe, aes(x = neg_log10_fdr, y = term_name)) +
        geom_segment(aes(xend = 0, yend = term_name), color = 'grey60') +
        geom_point(aes(size = intersection_size), color = '#D55E00') +
        scale_size_continuous(name = 'Overlap genes') +
        facet_grid(rows = vars(size_category), scales = 'free_y', space = 'free_y') +
        labs(x = '-log10(FDR)', y = NULL, title = glue('GO:BP enrichment - {geneset_label}'),
             subtitle = glue('Top 15 terms per term-size category, term_size < {max_term_size} (small <100, medium 100-500, large 500-{max_term_size})')) +
        theme_bw() +
        theme(axis.text.y = element_text(size = 8))

    # Write
    ggsave(outfile, gp, width = 9, height = 15, dpi = 300)
    png_outfile <- gsub('\\.pdf$', '.png', outfile)
    ggsave(png_outfile, gp, width = 9, height = 15, dpi = 300)
}

#############################################
########## 10. TF-target enrichment/depletion in ES dKO differential expression
#############################################

test_dko_target_enrichment <- function(infiles, outfile) {

    # Split infiles
    de_file       <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    geneset_files <- infiles[!grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]

    # Read the DE table and drop untested genes
    de_dataframe <- fread(de_file) %>%
        filter(!is.na(padj))
    universe_genes <- de_dataframe %>% pull(gene_id)

    # Test every gene set against both directions, at each |log2FC| threshold (1, 0.5, 0 - for comparison
    # of how sensitive the enrichment/depletion pattern is to the magnitude cutoff)
    lfc_thresholds <- c(1, 0.5, 0)

    result_dataframe <- lapply(lfc_thresholds, function(lfc_threshold) {

        # Define the up/down gene sets at this threshold (keyed by gene_id, unique per row in the DE table)
        up_genes   <- de_dataframe %>% filter(padj < 0.05, log2FoldChange > lfc_threshold) %>% pull(gene_id)
        down_genes <- de_dataframe %>% filter(padj < 0.05, log2FoldChange < -lfc_threshold) %>% pull(gene_id)
        direction_gene_lists <- list(up = up_genes, down = down_genes)

        lapply(geneset_files, function(geneset_file) {

            # Get the geneset label from the file name, and restrict target genes to the DE-testable universe
            geneset      <- basename(geneset_file) %>% sub('^ES_0h-', '', .) %>% sub('-tss_window_geneset', '', .) %>% sub('\\.tsv$', '', .)
            target_genes <- fread(geneset_file)$gene_id %>% intersect(universe_genes)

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

                data.table(lfc_threshold = lfc_threshold, geneset = geneset, direction = direction,
                           n_universe = length(universe_genes), n_direction = length(direction_genes),
                           n_target = length(target_genes), n_overlap = n_overlap,
                           odds_ratio = unname(fisher_result$estimate),
                           ci_lower = fisher_result$conf.int[1], ci_upper = fisher_result$conf.int[2],
                           p_value = fisher_result$p.value)
            }) %>% bind_rows()
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Adjust for multiple testing separately within each threshold's set of gene set x direction tests
    result_dataframe <- result_dataframe %>%
        group_by(lfc_threshold) %>%
        mutate(padj = p.adjust(p_value, method = 'BH')) %>%
        ungroup()

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 11. TF-target enrichment/depletion vs the non-differential gene set only
#############################################

# Same design as test_dko_target_enrichment, but each direction (up/down) is tested against the
# non-differential genes only, with the OPPOSITE direction's genes excluded from that test's
# universe entirely - rather than against "everything else" (non-differential + opposite direction
# combined, as the whole-universe contingency table in test_dko_target_enrichment implicitly does)
test_dko_target_enrichment_vs_nonde <- function(infiles, outfile) {

    # Split infiles
    de_file       <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    geneset_files <- infiles[!grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]

    # Read the DE table and drop untested genes
    de_dataframe <- fread(de_file) %>%
        filter(!is.na(padj))
    universe_genes <- de_dataframe %>% pull(gene_id)

    # Test every gene set against both directions, at each |log2FC| threshold (1, 0.5, 0)
    lfc_thresholds <- c(1, 0.5, 0)

    result_dataframe <- lapply(lfc_thresholds, function(lfc_threshold) {

        # Define the up/down/non-differential gene sets at this threshold (keyed by gene_id)
        up_genes     <- de_dataframe %>% filter(padj < 0.05, log2FoldChange > lfc_threshold) %>% pull(gene_id)
        down_genes   <- de_dataframe %>% filter(padj < 0.05, log2FoldChange < -lfc_threshold) %>% pull(gene_id)
        non_de_genes <- setdiff(universe_genes, union(up_genes, down_genes))
        direction_gene_lists <- list(up = up_genes, down = down_genes)

        lapply(geneset_files, function(geneset_file) {

            # Get the geneset label from the file name
            geneset           <- basename(geneset_file) %>% sub('^ES_0h-', '', .) %>% sub('-tss_window_geneset', '', .) %>% sub('\\.tsv$', '', .)
            target_genes_full <- fread(geneset_file)$gene_id %>% intersect(universe_genes)

            lapply(names(direction_gene_lists), function(direction) {

                direction_genes <- direction_gene_lists[[direction]]

                # Restrict this test's universe to direction + non-differential genes only, excluding
                # the opposite direction's genes, then build the 2x2 table and run Fisher's exact test
                restricted_universe <- union(direction_genes, non_de_genes)
                target_genes         <- intersect(target_genes_full, restricted_universe)

                n_overlap <- length(intersect(target_genes, direction_genes))
                contingency_table <- matrix(
                    c(n_overlap,
                      length(target_genes) - n_overlap,
                      length(direction_genes) - n_overlap,
                      length(restricted_universe) - length(union(target_genes, direction_genes))),
                    nrow = 2
                )
                fisher_result <- fisher.test(contingency_table)

                data.table(lfc_threshold = lfc_threshold, geneset = geneset, direction = direction,
                           n_universe = length(restricted_universe), n_direction = length(direction_genes),
                           n_target = length(target_genes), n_overlap = n_overlap,
                           odds_ratio = unname(fisher_result$estimate),
                           ci_lower = fisher_result$conf.int[1], ci_upper = fisher_result$conf.int[2],
                           p_value = fisher_result$p.value)
            }) %>% bind_rows()
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Adjust for multiple testing separately within each threshold's set of gene set x direction tests
    result_dataframe <- result_dataframe %>%
        group_by(lfc_threshold) %>%
        mutate(padj = p.adjust(p_value, method = 'BH')) %>%
        ungroup()

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#######################################################
#######################################################
########## S3. Multiome linking
#######################################################
#######################################################

#############################################
########## 1. ES_0h Genrich ATAC peaks overlapping a SOX4 or SOX11 motif (per-TF flags)
#############################################

get_genrich_motif_peaks <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    genrich_file <- infiles[grepl('genrich.narrowPeak', infiles)]
    sox4_file    <- infiles[grepl('SOX4_MA0867.3_all.bed', infiles)]
    sox11_file   <- infiles[grepl('Sox11_MA0869.3_all.bed', infiles)]

    # Read Genrich peaks (carries a unique peak name/id already, e.g. 'peak_30868')
    genrich_ranges <- import(genrich_file, format = 'narrowPeak')

    # Read TOBIAS motif beds (same fixed column layout as get_tss_window_tf_overlap), 0-based -> 1-based
    motif_col_names <- c('tfbs_chr', 'tfbs_start', 'tfbs_end', 'tfbs_name', 'tfbs_score', 'tfbs_strand',
                          'peak_chr', 'peak_start', 'peak_end', 'atac_peak_name', 'peak_score', 'peak_strand', 'footprint_score')
    sox4_dataframe  <- fread(sox4_file, col.names = motif_col_names)
    sox11_dataframe <- fread(sox11_file, col.names = motif_col_names)
    sox4_ranges  <- GRanges(seqnames = sox4_dataframe$tfbs_chr,
                             ranges = IRanges(start = sox4_dataframe$tfbs_start + 1L, end = sox4_dataframe$tfbs_end))
    sox11_ranges <- GRanges(seqnames = sox11_dataframe$tfbs_chr,
                             ranges = IRanges(start = sox11_dataframe$tfbs_start + 1L, end = sox11_dataframe$tfbs_end))

    # Flag every Genrich peak for SOX4/SOX11 motif overlap (any overlap, bound/unbound status
    # ignored - matches the "motif under an ES_0h Genrich peak" enhancer definition from the
    # sandbox network analysis), keep only peaks with at least one motif, 1-based -> 0-based
    result_dataframe <- data.table(genrich_peak_id = genrich_ranges$name,
                                    chr   = as.character(seqnames(genrich_ranges)),
                                    start = start(genrich_ranges) - 1L,
                                    end   = end(genrich_ranges),
                                    sox4_motif  = overlapsAny(genrich_ranges, sox4_ranges, ignore.strand = TRUE),
                                    sox11_motif = overlapsAny(genrich_ranges, sox11_ranges, ignore.strand = TRUE)) %>%
        filter(sox4_motif | sox11_motif)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. ES-stage, significant, positive multiome peak-gene links, and their peak coordinates
#############################################

get_sig_positive_multiome_links <- function(infile, outfile) {

    # Read the raw SCENT merged links (gene, peak 'chr:start-end', beta, padj, cell_type), parse
    # peak coordinates directly out of the peak string (0-based, matches this pipeline's other BED
    # coordinates), assign an integer multiome_peak_id per unique peak, and filter to ES-stage,
    # significant, positive links
    result_dataframe <- fread(infile) %>%
        rename(gene_name = gene) %>%
        mutate(chr   = sub(':.*', '', sub('^chr', '', peak)),
               start = as.integer(sub('.*:', '', sub('-.*', '', peak))),
               end   = as.integer(sub('.*-', '', peak)),
               multiome_peak_id = as.integer(factor(peak, levels = unique(peak)))) %>%
        filter(cell_type == 'ES', padj < 0.1, beta > 0)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

get_sig_positive_multiome_peaks <- function(infile, outfile) {

    # Dedupe to one row per unique significant peak (coordinates already carried on every link row)
    result_dataframe <- fread(infile) %>%
        distinct(multiome_peak_id, chr, start, end)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 3. Overlap the Genrich/motif peaks against the significant multiome peaks (every overlapping pair kept)
#############################################

get_genrich_multiome_peak_overlap <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Split infiles
    genrich_motif_file <- infiles[grepl('genrich_motif_peaks', infiles)]
    multiome_peak_file <- infiles[grepl('positive_sig-peaks', infiles)]

    # Read and build ranges, 0-based -> 1-based
    genrich_dataframe <- fread(genrich_motif_file)
    genrich_ranges <- GRanges(seqnames = genrich_dataframe$chr,
                               ranges = IRanges(start = genrich_dataframe$start + 1L, end = genrich_dataframe$end))
    names(genrich_ranges) <- genrich_dataframe$genrich_peak_id

    multiome_dataframe <- fread(multiome_peak_file)
    multiome_ranges <- GRanges(seqnames = multiome_dataframe$chr,
                                ranges = IRanges(start = multiome_dataframe$start + 1L, end = multiome_dataframe$end))
    names(multiome_ranges) <- as.character(multiome_dataframe$multiome_peak_id)

    # Overlap (any overlap) - every genuinely overlapping pair is kept, symmetrically, whether one
    # Genrich peak maps to several multiome peaks or vice versa; Genrich/motif peaks with no
    # overlapping significant multiome peak are simply absent from the result (dropped, not forced
    # to a nearest-neighbor match)
    overlap_hits <- findOverlaps(genrich_ranges, multiome_ranges, type = 'any', ignore.strand = TRUE)

    # Exact bp overlap for each kept pair, and what % of the multiome peak's own width that overlap covers
    overlap_bp    <- width(pintersect(genrich_ranges[queryHits(overlap_hits)], multiome_ranges[subjectHits(overlap_hits)]))
    multiome_width <- width(multiome_ranges)[subjectHits(overlap_hits)]

    result_dataframe <- data.table(
        genrich_peak_id     = names(genrich_ranges)[queryHits(overlap_hits)],
        multiome_peak_id    = as.integer(names(multiome_ranges)[subjectHits(overlap_hits)]),
        overlap_bp          = overlap_bp,
        pct_multiome_covered = 100 * overlap_bp / multiome_width
    )

    # Require a minimum 100bp overlap and at least 50% of the multiome peak contained in the Genrich peak
    result_dataframe <- result_dataframe %>%
        filter(overlap_bp >= 100, pct_multiome_covered >= 50)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 4. Distribution of overlap bp amount across all kept pairs
#############################################

plot_genrich_multiome_peak_overlap_distribution <- function(infile, outfile) {

    # Library
    library(ggplot2)
    library(glue)

    # Read
    plot_dataframe <- fread(infile)

    # Plot
    gp <- ggplot(plot_dataframe, aes(x = overlap_bp)) +
        geom_histogram(bins = 60, fill = '#0072B2') +
        labs(x = 'Overlap amount (bp)', y = 'Number of (Genrich peak, multiome peak) pairs',
             title = 'Genrich/motif peak vs. significant multiome peak overlap',
             subtitle = glue('n={nrow(plot_dataframe)} overlapping pairs; median overlap = {round(median(plot_dataframe$overlap_bp))}bp')) +
        theme_classic()

    # Write
    ggsave(outfile, gp, width = 7, height = 5, dpi = 300)
    png_outfile <- gsub('\\.pdf$', '.png', outfile)
    ggsave(png_outfile, gp, width = 7, height = 5, dpi = 300)

    # Second plot: % of the multiome peak's own width that the Genrich-peak overlap covers
    gp_pct <- ggplot(plot_dataframe, aes(x = pct_multiome_covered)) +
        geom_histogram(bins = 60, fill = '#009E73') +
        labs(x = '% of multiome peak width covered by the Genrich-peak overlap', y = 'Number of (Genrich peak, multiome peak) pairs',
             title = 'Genrich/motif peak vs. significant multiome peak overlap',
             subtitle = glue('n={nrow(plot_dataframe)} overlapping pairs; median coverage = {round(median(plot_dataframe$pct_multiome_covered))}%')) +
        theme_classic()

    pct_outfile <- gsub('_bp_distribution', '_pct_multiome_covered_distribution', outfile)
    ggsave(pct_outfile, gp_pct, width = 7, height = 5, dpi = 300)
    pct_png_outfile <- gsub('\\.pdf$', '.png', pct_outfile)
    ggsave(pct_png_outfile, gp_pct, width = 7, height = 5, dpi = 300)
}

#############################################
########## 5. Genrich peak -> gene links (every overlapping (Genrich peak, multiome peak, gene) triple kept)
#############################################

get_genrich_peak_gene_links <- function(infiles, outfile) {

    # Split infiles
    overlap_file       <- infiles[grepl('genrich_multiome_peak_overlap', infiles)]
    genrich_motif_file <- infiles[grepl('genrich_motif_peaks', infiles)]
    links_file         <- infiles[grepl('positive_sig.tsv$', infiles)]

    # Read
    overlap_dataframe <- fread(overlap_file)
    genrich_dataframe <- fread(genrich_motif_file) %>% select(genrich_peak_id, sox4_motif, sox11_motif)
    links_dataframe   <- fread(links_file) %>% select(multiome_peak_id, gene_name, beta, padj)

    # Join every overlapping (Genrich peak, multiome peak) pair to its motif flags and every gene
    # linked to that multiome peak - preserves all pairs on both sides (a Genrich peak can map to
    # multiple multiome peaks, and a multiome peak can link to multiple genes)
    result_dataframe <- overlap_dataframe %>%
        inner_join(genrich_dataframe, by = 'genrich_peak_id') %>%
        inner_join(links_dataframe, by = 'multiome_peak_id') %>%
        select(genrich_peak_id, multiome_peak_id, overlap_bp, gene_name, beta, padj, sox4_motif, sox11_motif)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 6. Final deduplicated gene list, by motif category
#############################################

write_multiome_sox_target_genes <- function(infile, outfile) {

    # Read, collapse to one row per gene (a gene may be linked via multiple peaks with different
    # motif flags - take the union of motif support across all its linking peaks), and assign a category
    result_dataframe <- fread(infile) %>%
        group_by(gene_name) %>%
        summarise(sox4_motif = any(sox4_motif), sox11_motif = any(sox11_motif), .groups = 'drop') %>%
        mutate(motif_category = case_when(sox4_motif & sox11_motif  ~ 'both',
                                           sox4_motif & !sox11_motif ~ 'sox4_only',
                                           !sox4_motif & sox11_motif ~ 'sox11_only'))

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 7. ES dKO DESeq2 results, annotated with multiome SOX linkage
#############################################

annotate_dko_de_with_multiome_links <- function(infiles, outfile) {

    # Split infiles
    de_file    <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    genes_file <- infiles[grepl('multiome_sox_target_genes', infiles)]

    # Read
    de_dataframe    <- fread(de_file)
    genes_dataframe <- fread(genes_file) %>% select(gene_name, motif_category)

    # Left-join the multiome gene-level category onto every DE row by gene_name; genes with no
    # multiome SOX link are explicitly labeled 'neither' rather than left NA
    result_dataframe <- de_dataframe %>%
        left_join(genes_dataframe, by = 'gene_name') %>%
        mutate(multiome_sox_link = ifelse(is.na(motif_category), 'neither', motif_category)) %>%
        select(-motif_category)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 8. Candidate SOX4/SOX11 targets: significantly downregulated, multiome-linked genes, at several log2FC thresholds
#############################################

get_candidate_targets <- function(infile, outfile, additional_params) {

    lfc_threshold <- as.numeric(additional_params[1])

    # Read and filter to significantly downregulated genes that are also linked to a SOX4/SOX11
    # motif via multiome (excludes 'neither' - genome-wide DE hits with no multiome SOX evidence)
    result_dataframe <- fread(infile) %>%
        filter(padj < 0.05, log2FoldChange < lfc_threshold, multiome_sox_link != 'neither')

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 9. TF -> Genrich peak -> gene network, per log2FC threshold (Kamada-Kawai layout, Cytoscape export)
#############################################

make_tf_target_network <- function(infiles, outfile) {

    # Library
    library(igraph)
    library(jsonlite)
    library(glue)

    # Split infiles
    candidate_file    <- infiles[grepl('candidate_targets', infiles)]
    gene_links_file    <- infiles[grepl('genrich_peak_gene_links', infiles)]
    genrich_motif_file <- infiles[grepl('genrich_motif_peaks', infiles)]

    # Read
    candidate_dataframe    <- fread(candidate_file)
    gene_links_dataframe    <- fread(gene_links_file)
    genrich_motif_dataframe <- fread(genrich_motif_file)

    # Built backwards from the candidate gene pool: restrict peak-gene edges to genes in this
    # threshold's candidate set, then restrict TF-peak edges to only the Genrich peaks actually
    # used by those genes
    peak_gene_edges <- gene_links_dataframe %>%
        filter(gene_name %in% candidate_dataframe$gene_name)

    used_peak_dataframe <- genrich_motif_dataframe %>%
        filter(genrich_peak_id %in% unique(peak_gene_edges$genrich_peak_id))

    tf_peak_edges <- bind_rows(
        used_peak_dataframe %>% filter(sox4_motif)  %>% transmute(tf = 'SOX4',  genrich_peak_id),
        used_peak_dataframe %>% filter(sox11_motif) %>% transmute(tf = 'SOX11', genrich_peak_id)
    )

    # Node table (gene / peak / tf), thoroughly annotated per type
    gene_nodes <- candidate_dataframe %>%
        filter(gene_name %in% peak_gene_edges$gene_name) %>%
        transmute(node_id = paste0('GENE:', gene_name), node_type = 'gene', label = gene_name,
                  gene_id, gene_biotype, baseMean, log2FoldChange, de_padj = padj, multiome_sox_link)

    peak_nodes <- used_peak_dataframe %>%
        transmute(node_id = paste0('PEAK:', genrich_peak_id), node_type = 'peak', label = genrich_peak_id,
                  chr, start, end, sox4_motif, sox11_motif)

    tf_nodes <- data.table(node_id = paste0('TF:', unique(tf_peak_edges$tf)), node_type = 'tf',
                            label = unique(tf_peak_edges$tf))

    node_dataframe <- bind_rows(gene_nodes, peak_nodes, tf_nodes)

    # Edge table (tf->peak, peak->gene), thoroughly annotated per type - source/target first for igraph
    edge_dataframe <- bind_rows(
        tf_peak_edges %>%
            transmute(source = paste0('TF:', tf), target = paste0('PEAK:', genrich_peak_id),
                      edge_type = 'tf_to_peak', tf, genrich_peak_id,
                      gene_name = NA_character_, multiome_beta = NA_real_, multiome_padj = NA_real_, overlap_bp = NA_integer_),
        peak_gene_edges %>%
            transmute(source = paste0('PEAK:', genrich_peak_id), target = paste0('GENE:', gene_name),
                      edge_type = 'peak_to_gene', tf = NA_character_, genrich_peak_id, gene_name,
                      multiome_beta = beta, multiome_padj = padj, overlap_bp)
    )

    # Write nodes/edges
    nodes_outfile <- outfile
    edges_outfile <- gsub('-nodes.tsv', '-edges.tsv', outfile)
    fwrite(node_dataframe, nodes_outfile, sep = '\t')
    fwrite(edge_dataframe, edges_outfile, sep = '\t')

    # Build graph and compute a Kamada-Kawai layout
    graph <- graph_from_data_frame(edge_dataframe, directed = TRUE,
                                    vertices = node_dataframe %>% rename(name = node_id))
    set.seed(42)
    layout_matrix <- layout_with_kk(graph)
    rownames(layout_matrix) <- V(graph)$name

    # Save the layout for reuse
    rda_outfile <- gsub('-nodes.tsv', '-kamada_kawai_layout.rda', outfile)
    save(layout_matrix, file = rda_outfile)

    # Plot the network (PDF + PNG)
    threshold_label <- basename(dirname(outfile))
    node_type_vec <- V(graph)$node_type
    node_colors <- c(tf = '#D55E00', peak = '#0072B2', gene = '#009E73')
    node_sizes  <- c(tf = 10, peak = 2, gene = 2.5)

    png_outfile <- gsub('-nodes.tsv', '-kamada_kawai.png', outfile)
    pdf_outfile <- gsub('-nodes.tsv', '-kamada_kawai.pdf', outfile)
    for (plot_outfile in c(png_outfile, pdf_outfile)) {
        if (grepl('\\.png$', plot_outfile)) png(plot_outfile, width = 2000, height = 2000, res = 200) else pdf(plot_outfile, width = 10, height = 10)
        par(mar = c(0, 0, 3, 0), bg = 'white')
        plot(graph, layout = layout_matrix,
             vertex.size = node_sizes[node_type_vec], vertex.color = node_colors[node_type_vec],
             vertex.frame.color = NA, vertex.label = ifelse(node_type_vec == 'tf', V(graph)$label, NA),
             vertex.label.color = 'black', vertex.label.cex = 1.2, vertex.label.dist = 2,
             edge.arrow.size = 0.1, edge.color = adjustcolor('grey60', alpha.f = 0.4), edge.width = 0.4,
             main = glue('SOX4/SOX11 -> Genrich peak -> gene network ({threshold_label})'))
        legend('bottomright', legend = c('TF', 'Genrich peak', 'Gene'), pt.bg = node_colors, pch = 21, pt.cex = 2, bty = 'n')
        dev.off()
    }

    # Cytoscape (.cyjs) export, with the Kamada-Kawai coordinates baked in directly as node
    # positions (a live Cytoscape instance isn't available on this pipeline to set a default
    # layout interactively, so this bakes in the same visual result on import instead)
    layout_scaled <- layout_matrix * 300
    node_json_list <- lapply(seq_len(nrow(node_dataframe)), function(i) {
        row <- as.list(node_dataframe[i, ])
        row <- row[!is.na(row)]
        names(row)[names(row) == 'node_id'] <- 'id'
        list(data = row, position = list(x = unname(layout_scaled[node_dataframe$node_id[i], 1]),
                                          y = unname(layout_scaled[node_dataframe$node_id[i], 2])))
    })
    edge_json_list <- lapply(seq_len(nrow(edge_dataframe)), function(i) {
        row <- as.list(edge_dataframe[i, ])
        row <- row[!is.na(row)]
        row$id <- glue('e{i}')
        list(data = row)
    })
    cyjs <- list(elements = list(nodes = node_json_list, edges = edge_json_list))
    cyjs_outfile <- gsub('-nodes.tsv', '.cyjs', outfile)
    write(toJSON(cyjs, auto_unbox = TRUE, null = 'null'), cyjs_outfile)
}

#######################################################
#######################################################
########## S4. CUT&RUN linking
#######################################################
#######################################################

#############################################
########## 1. ES_0h Genrich ATAC peaks overlapping a SOX4 or SOX11 CUT&RUN peak (per-TF flags)
#############################################

get_genrich_cutrun_peaks <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    genrich_file <- infiles[grepl('genrich.narrowPeak', infiles)]
    sox4_file    <- infiles[grepl('SOX4_clean_peaks', infiles)]
    sox11_file   <- infiles[grepl('SOX11_clean_peaks', infiles)]

    # Read Genrich peaks (carries a unique peak name/id already, e.g. 'peak_30868')
    genrich_ranges <- import(genrich_file, format = 'narrowPeak')

    # Read CUT&RUN peaks (narrowPeak-like, '#chrom' header row to skip), strip 'chr' prefix to
    # match this pipeline's bare-number seqnames, 0-based -> 1-based (same parsing as the CUT&RUN
    # branch of get_tss_window_tf_overlap)
    cutrun_col_names <- c('chrom', 'start', 'end', 'name', 'score', 'strand', 'signalValue', 'pValue', 'qValue', 'summit')
    sox4_dataframe  <- fread(sox4_file, skip = 1, header = FALSE, col.names = cutrun_col_names)
    sox11_dataframe <- fread(sox11_file, skip = 1, header = FALSE, col.names = cutrun_col_names)
    sox4_ranges  <- GRanges(seqnames = gsub('^chr', '', sox4_dataframe$chrom),
                             ranges = IRanges(start = sox4_dataframe$start + 1L, end = sox4_dataframe$end))
    sox11_ranges <- GRanges(seqnames = gsub('^chr', '', sox11_dataframe$chrom),
                             ranges = IRanges(start = sox11_dataframe$start + 1L, end = sox11_dataframe$end))

    # Flag every Genrich peak for SOX4/SOX11 CUT&RUN overlap (minimum 50bp overlap, matching the
    # CUT&RUN convention used elsewhere in this pipeline), keep only peaks with at least one hit,
    # 1-based -> 0-based
    result_dataframe <- data.table(genrich_peak_id = genrich_ranges$name,
                                    chr   = as.character(seqnames(genrich_ranges)),
                                    start = start(genrich_ranges) - 1L,
                                    end   = end(genrich_ranges),
                                    sox4_cutrun  = overlapsAny(genrich_ranges, sox4_ranges, minoverlap = 50L, ignore.strand = TRUE),
                                    sox11_cutrun = overlapsAny(genrich_ranges, sox11_ranges, minoverlap = 50L, ignore.strand = TRUE)) %>%
        filter(sox4_cutrun | sox11_cutrun)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. Overlap the Genrich/CUT&RUN peaks against the significant multiome peaks (reusing the S3 sig-peaks table)
#############################################

get_genrich_cutrun_multiome_peak_overlap <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Split infiles
    genrich_cutrun_file <- infiles[grepl('genrich_cutrun_peaks', infiles)]
    multiome_peak_file  <- infiles[grepl('positive_sig-peaks', infiles)]

    # Read and build ranges, 0-based -> 1-based
    genrich_dataframe <- fread(genrich_cutrun_file)
    genrich_ranges <- GRanges(seqnames = genrich_dataframe$chr,
                               ranges = IRanges(start = genrich_dataframe$start + 1L, end = genrich_dataframe$end))
    names(genrich_ranges) <- genrich_dataframe$genrich_peak_id

    multiome_dataframe <- fread(multiome_peak_file)
    multiome_ranges <- GRanges(seqnames = multiome_dataframe$chr,
                                ranges = IRanges(start = multiome_dataframe$start + 1L, end = multiome_dataframe$end))
    names(multiome_ranges) <- as.character(multiome_dataframe$multiome_peak_id)

    # Overlap (any overlap) - every genuinely overlapping pair is kept, symmetrically; Genrich/CUT&RUN
    # peaks with no overlapping significant multiome peak are simply absent (dropped, not forced to
    # a nearest-neighbor match)
    overlap_hits <- findOverlaps(genrich_ranges, multiome_ranges, type = 'any', ignore.strand = TRUE)

    # Exact bp overlap for each kept pair, and what % of the multiome peak's own width that overlap covers
    overlap_bp     <- width(pintersect(genrich_ranges[queryHits(overlap_hits)], multiome_ranges[subjectHits(overlap_hits)]))
    multiome_width <- width(multiome_ranges)[subjectHits(overlap_hits)]

    result_dataframe <- data.table(
        genrich_peak_id      = names(genrich_ranges)[queryHits(overlap_hits)],
        multiome_peak_id     = as.integer(names(multiome_ranges)[subjectHits(overlap_hits)]),
        overlap_bp           = overlap_bp,
        pct_multiome_covered = 100 * overlap_bp / multiome_width
    )

    # Require a minimum 100bp overlap and at least 50% of the multiome peak contained in the Genrich peak
    result_dataframe <- result_dataframe %>%
        filter(overlap_bp >= 100, pct_multiome_covered >= 50)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 3. Distribution of overlap bp amount and %-of-multiome-peak-covered, across all kept pairs
#############################################

plot_genrich_cutrun_multiome_peak_overlap_distribution <- function(infile, outfile) {

    # Library
    library(ggplot2)
    library(glue)

    # Read
    plot_dataframe <- fread(infile)

    # Plot
    gp <- ggplot(plot_dataframe, aes(x = overlap_bp)) +
        geom_histogram(bins = 60, fill = '#0072B2') +
        labs(x = 'Overlap amount (bp)', y = 'Number of (Genrich peak, multiome peak) pairs',
             title = 'Genrich/CUT&RUN peak vs. significant multiome peak overlap',
             subtitle = glue('n={nrow(plot_dataframe)} overlapping pairs; median overlap = {round(median(plot_dataframe$overlap_bp))}bp')) +
        theme_classic()

    # Write
    ggsave(outfile, gp, width = 7, height = 5, dpi = 300)
    png_outfile <- gsub('\\.pdf$', '.png', outfile)
    ggsave(png_outfile, gp, width = 7, height = 5, dpi = 300)

    # Second plot: % of the multiome peak's own width that the Genrich-peak overlap covers
    gp_pct <- ggplot(plot_dataframe, aes(x = pct_multiome_covered)) +
        geom_histogram(bins = 60, fill = '#009E73') +
        labs(x = '% of multiome peak width covered by the Genrich-peak overlap', y = 'Number of (Genrich peak, multiome peak) pairs',
             title = 'Genrich/CUT&RUN peak vs. significant multiome peak overlap',
             subtitle = glue('n={nrow(plot_dataframe)} overlapping pairs; median coverage = {round(median(plot_dataframe$pct_multiome_covered))}%')) +
        theme_classic()

    pct_outfile <- gsub('_bp_distribution', '_pct_multiome_covered_distribution', outfile)
    ggsave(pct_outfile, gp_pct, width = 7, height = 5, dpi = 300)
    pct_png_outfile <- gsub('\\.pdf$', '.png', pct_outfile)
    ggsave(pct_png_outfile, gp_pct, width = 7, height = 5, dpi = 300)
}

#############################################
########## 4. Genrich peak -> gene links (every overlapping (Genrich peak, multiome peak, gene) triple kept)
#############################################

get_genrich_cutrun_peak_gene_links <- function(infiles, outfile) {

    # Split infiles
    overlap_file        <- infiles[grepl('genrich_cutrun_multiome_peak_overlap', infiles)]
    genrich_cutrun_file <- infiles[grepl('genrich_cutrun_peaks', infiles)]
    links_file          <- infiles[grepl('positive_sig.tsv$', infiles)]

    # Read
    overlap_dataframe <- fread(overlap_file)
    genrich_dataframe <- fread(genrich_cutrun_file) %>% select(genrich_peak_id, sox4_cutrun, sox11_cutrun)
    links_dataframe   <- fread(links_file) %>% select(multiome_peak_id, gene_name, beta, padj)

    # Join every overlapping (Genrich peak, multiome peak) pair to its CUT&RUN flags and every gene
    # linked to that multiome peak - preserves all pairs on both sides (a Genrich peak can map to
    # multiple multiome peaks, and a multiome peak can link to multiple genes)
    result_dataframe <- overlap_dataframe %>%
        inner_join(genrich_dataframe, by = 'genrich_peak_id') %>%
        inner_join(links_dataframe, by = 'multiome_peak_id') %>%
        select(genrich_peak_id, multiome_peak_id, overlap_bp, gene_name, beta, padj, sox4_cutrun, sox11_cutrun)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 5. Final deduplicated gene list, by CUT&RUN category
#############################################

write_cutrun_sox_target_genes <- function(infile, outfile) {

    # Read, collapse to one row per gene (a gene may be linked via multiple peaks with different
    # CUT&RUN flags - take the union of support across all its linking peaks), and assign a category
    result_dataframe <- fread(infile) %>%
        group_by(gene_name) %>%
        summarise(sox4_cutrun = any(sox4_cutrun), sox11_cutrun = any(sox11_cutrun), .groups = 'drop') %>%
        mutate(cutrun_category = case_when(sox4_cutrun & sox11_cutrun  ~ 'both',
                                            sox4_cutrun & !sox11_cutrun ~ 'sox4_only',
                                            !sox4_cutrun & sox11_cutrun ~ 'sox11_only'))

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 6. ES dKO DESeq2 results, annotated with CUT&RUN SOX linkage
#############################################

annotate_dko_de_with_cutrun_links <- function(infiles, outfile) {

    # Split infiles
    de_file    <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    genes_file <- infiles[grepl('cutrun_sox_target_genes', infiles)]

    # Read
    de_dataframe    <- fread(de_file)
    genes_dataframe <- fread(genes_file) %>% select(gene_name, cutrun_category)

    # Left-join the CUT&RUN gene-level category onto every DE row by gene_name; genes with no
    # CUT&RUN SOX link are explicitly labeled 'neither' rather than left NA
    result_dataframe <- de_dataframe %>%
        left_join(genes_dataframe, by = 'gene_name') %>%
        mutate(cutrun_sox_link = ifelse(is.na(cutrun_category), 'neither', cutrun_category)) %>%
        select(-cutrun_category)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 7. Candidate SOX4/SOX11 CUT&RUN targets: significantly downregulated, CUT&RUN-linked genes, at several log2FC thresholds
#############################################

get_cutrun_candidate_targets <- function(infile, outfile, additional_params) {

    lfc_threshold <- as.numeric(additional_params[1])

    # Read and filter to significantly downregulated genes that are also linked to a SOX4/SOX11
    # CUT&RUN peak via multiome (excludes 'neither' - genome-wide DE hits with no CUT&RUN evidence)
    result_dataframe <- fread(infile) %>%
        filter(padj < 0.05, log2FoldChange < lfc_threshold, cutrun_sox_link != 'neither')

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#######################################################
#######################################################
########## S5. ENCODE H1 hESC ChIP-seq TSS-binding enrichment
#######################################################
#######################################################

#############################################
########## 1. Collect ENCODE H1 hESC ChIP-seq peaks (76 datasets, 62 TFs)
#############################################

collect_encode_h1_chip_peaks <- function(infiles, outfile) {

    # Split infiles
    peak_file     <- infiles[grepl('encode_chipseq-peaks', infiles)]
    metadata_file <- infiles[grepl('sample_metadata', infiles)]

    # Read the ENCODE ChIP-seq sample metadata and keep the H1 hESC datasets
    metadata_dataframe <- fread(metadata_file) %>%
        filter(cell_type == 'H1') %>%
        select(dataset, tf_gene_name)

    # Read every ENCODE ChIP peak, recover the dataset accession from the peak name
    # (column 4 is '<accession>_peak<NNNNN>'), and keep only the H1 datasets' peaks
    result_dataframe <- fread(peak_file, select = 1:4, header = FALSE,
                              col.names = c('chr', 'start', 'end', 'peak_name')) %>%
        mutate(dataset = sub('_peak[0-9]+$', '', peak_name)) %>%
        filter(dataset %in% metadata_dataframe$dataset) %>%
        inner_join(metadata_dataframe, by = 'dataset') %>%
        select(chr, start, end, dataset, tf_gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. TSS-window ChIP regulons (bound-gene set per ENCODE dataset, +/-1kb around each canonical TSS)
#############################################

get_encode_chip_tss_window_regulons <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles (the accessible variant additionally carries the ES_0h Genrich peaks)
    tss_range_file <- infiles[grepl('TSS_ranges-at_tss', infiles)]
    genrich_file   <- infiles[grepl('genrich.narrowPeak', infiles)]
    peak_file      <- infiles[grepl('encode_h1_chip_peaks', infiles)]

    # Build +/-1kb windows around each canonical TSS
    window_bp <- 1000L
    tss_window_ranges <- import(tss_range_file, format = 'bed')
    start(tss_window_ranges) <- pmax(1L, start(tss_window_ranges) - window_bp)
    end(tss_window_ranges)   <- end(tss_window_ranges) + window_bp

    # Accessible variant: keep only windows overlapping an ES_0h Genrich ATAC peak
    if (length(genrich_file) > 0) {
        genrich_ranges <- import(genrich_file, format = 'narrowPeak')
        tss_window_ranges <- tss_window_ranges[overlapsAny(tss_window_ranges, genrich_ranges, ignore.strand = TRUE)]
    }

    # Read the ENCODE H1 ChIP peaks and build ranges, 0-based -> 1-based
    peak_dataframe <- fread(peak_file)
    peak_ranges <- GRanges(seqnames = peak_dataframe$chr,
                           ranges = IRanges(start = peak_dataframe$start + 1L, end = peak_dataframe$end))

    # Overlap each window against the ChIP peaks (any overlap, >=1bp)
    overlap_hits <- findOverlaps(tss_window_ranges, peak_ranges, ignore.strand = TRUE)

    # Parse gene_id out of the window name (same convention as write_tss_window_geneset) and pair
    # each bound gene with the dataset and TF of the overlapping peak
    result_dataframe <- data.table(
        window_name  = tss_window_ranges$name[queryHits(overlap_hits)],
        dataset      = peak_dataframe$dataset[subjectHits(overlap_hits)],
        tf_gene_name = peak_dataframe$tf_gene_name[subjectHits(overlap_hits)]) %>%
        mutate(gene_id = sub('^([^_]+)_.*_promoter_[0-9]+$', '\\1', window_name)) %>%
        distinct(dataset, tf_gene_name, gene_id)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 3. ChIP TSS-binding enrichment/depletion in ES dKO differential expression (log2FC sweep)
#############################################

test_encode_chip_enrichment <- function(infiles, outfile, additional_params) {

    lfc_threshold <- as.numeric(additional_params[1])

    # Split infiles
    de_file      <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    regulon_file <- infiles[grepl('encode_h1_chip_tss_window_regulons', basename(infiles))]

    # Read the per-dataset regulons and the DE table; universe = DE-tested genes that carry a
    # ChIP-bound TSS window
    regulon_dataframe <- fread(regulon_file)
    dataset_tf_dataframe <- regulon_dataframe %>% distinct(dataset, tf_gene_name)
    de_dataframe <- fread(de_file) %>%
        filter(!is.na(padj), gene_id %in% regulon_dataframe$gene_id)
    universe_genes <- de_dataframe %>% pull(gene_id)

    # In-universe bound-gene set per ENCODE dataset; drop datasets whose set is too small for a
    # stable odds ratio (<15 genes)
    min_regulon_size <- 15L
    regulon_gene_lists <- split(regulon_dataframe$gene_id, regulon_dataframe$dataset) %>%
        lapply(function(genes) intersect(unique(genes), universe_genes))
    regulon_gene_lists <- regulon_gene_lists[lengths(regulon_gene_lists) >= min_regulon_size]

    # dKO up/down gene sets at this threshold
    up_genes   <- de_dataframe %>% filter(padj < 0.05, log2FoldChange > lfc_threshold) %>% pull(gene_id)
    down_genes <- de_dataframe %>% filter(padj < 0.05, log2FoldChange < -lfc_threshold) %>% pull(gene_id)
    direction_gene_lists <- list(up = up_genes, down = down_genes)

    # 2x2 Fisher of each dataset's bound genes against each dKO direction, vs the rest of the universe
    result_dataframe <- lapply(names(regulon_gene_lists), function(dataset) {

        # This dataset's in-universe bound genes
        target_genes <- regulon_gene_lists[[dataset]]

        lapply(names(direction_gene_lists), function(direction) {

            direction_genes <- direction_gene_lists[[direction]]

            # Build the 2x2 contingency table (bound x direction) and run Fisher's exact test
            n_overlap <- length(intersect(target_genes, direction_genes))
            contingency_table <- matrix(
                c(n_overlap,
                  length(target_genes) - n_overlap,
                  length(direction_genes) - n_overlap,
                  length(universe_genes) - length(union(target_genes, direction_genes))),
                nrow = 2
            )
            fisher_result <- fisher.test(contingency_table)

            data.table(lfc_threshold = lfc_threshold, dataset = dataset, direction = direction,
                       n_universe = length(universe_genes), n_direction = length(direction_genes),
                       n_target = length(target_genes), n_overlap = n_overlap,
                       odds_ratio = unname(fisher_result$estimate),
                       ci_lower = fisher_result$conf.int[1], ci_upper = fisher_result$conf.int[2],
                       p_value = fisher_result$p.value)
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Attach the TF gene name and adjust for multiple testing across all dataset x direction tests
    result_dataframe <- result_dataframe %>%
        left_join(dataset_tf_dataframe, by = 'dataset') %>%
        mutate(padj = p.adjust(p_value, method = 'BH')) %>%
        select(lfc_threshold, dataset, tf_gene_name, direction, n_universe, n_direction,
               n_target, n_overlap, odds_ratio, ci_lower, ci_upper, p_value, padj)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 4. ChIP TSS-binding enrichment/depletion vs the non-differential gene set only (log2FC sweep)
#############################################

# Same design as test_encode_chip_enrichment, but each direction (up/down) is tested against the
# non-differential genes only, with the OPPOSITE direction's genes excluded from that test's
# universe entirely - rather than against "everything else" (non-differential + opposite direction
# combined, as the whole-universe contingency table in test_encode_chip_enrichment implicitly does)
test_encode_chip_enrichment_vs_nonde <- function(infiles, outfile, additional_params) {

    lfc_threshold <- as.numeric(additional_params[1])

    # Split infiles
    de_file      <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    regulon_file <- infiles[grepl('encode_h1_chip_tss_window_regulons', basename(infiles))]

    # Read the per-dataset regulons and the DE table; universe = DE-tested genes that carry a
    # ChIP-bound TSS window
    regulon_dataframe <- fread(regulon_file)
    dataset_tf_dataframe <- regulon_dataframe %>% distinct(dataset, tf_gene_name)
    de_dataframe <- fread(de_file) %>%
        filter(!is.na(padj), gene_id %in% regulon_dataframe$gene_id)
    universe_genes <- de_dataframe %>% pull(gene_id)

    # In-universe bound-gene set per ENCODE dataset; drop datasets whose set is too small for a
    # stable odds ratio (<15 genes)
    min_regulon_size <- 15L
    regulon_gene_lists <- split(regulon_dataframe$gene_id, regulon_dataframe$dataset) %>%
        lapply(function(genes) intersect(unique(genes), universe_genes))
    regulon_gene_lists <- regulon_gene_lists[lengths(regulon_gene_lists) >= min_regulon_size]

    # dKO up/down/non-differential gene sets at this threshold
    up_genes     <- de_dataframe %>% filter(padj < 0.05, log2FoldChange > lfc_threshold) %>% pull(gene_id)
    down_genes   <- de_dataframe %>% filter(padj < 0.05, log2FoldChange < -lfc_threshold) %>% pull(gene_id)
    non_de_genes <- setdiff(universe_genes, union(up_genes, down_genes))
    direction_gene_lists <- list(up = up_genes, down = down_genes)

    # 2x2 Fisher of each dataset's bound genes against each dKO direction, vs the non-differential genes
    result_dataframe <- lapply(names(regulon_gene_lists), function(dataset) {

        target_genes_full <- regulon_gene_lists[[dataset]]

        lapply(names(direction_gene_lists), function(direction) {

            direction_genes <- direction_gene_lists[[direction]]

            # Restrict this test's universe to direction + non-differential genes only,
            # excluding the opposite direction's genes, then build the 2x2 and run Fisher's test
            restricted_universe <- union(direction_genes, non_de_genes)
            target_genes         <- intersect(target_genes_full, restricted_universe)

            n_overlap <- length(intersect(target_genes, direction_genes))
            contingency_table <- matrix(
                c(n_overlap,
                  length(target_genes) - n_overlap,
                  length(direction_genes) - n_overlap,
                  length(restricted_universe) - length(union(target_genes, direction_genes))),
                nrow = 2
            )
            fisher_result <- fisher.test(contingency_table)

            data.table(lfc_threshold = lfc_threshold, dataset = dataset, direction = direction,
                       n_universe = length(restricted_universe), n_direction = length(direction_genes),
                       n_target = length(target_genes), n_overlap = n_overlap,
                       odds_ratio = unname(fisher_result$estimate),
                       ci_lower = fisher_result$conf.int[1], ci_upper = fisher_result$conf.int[2],
                       p_value = fisher_result$p.value)
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Attach the TF gene name and adjust for multiple testing across all dataset x direction tests
    result_dataframe <- result_dataframe %>%
        left_join(dataset_tf_dataframe, by = 'dataset') %>%
        mutate(padj = p.adjust(p_value, method = 'BH')) %>%
        select(lfc_threshold, dataset, tf_gene_name, direction, n_universe, n_direction,
               n_target, n_overlap, odds_ratio, ci_lower, ci_upper, p_value, padj)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 5. Volcano chart per enrichment table (log2 odds ratio vs FDR, up-in-dKO)
#############################################

plot_encode_chip_enrichment_volcano <- function(infile, outfile) {

    # Library
    library(ggplot2)
    library(ggrepel)
    library(glue)

    # Window scope and background depend on which enrichment table this is (from the file name)
    window_label     <- if (grepl('-accessible-', basename(infile))) 'accessible ' else ''
    background_label <- if (grepl('_vs_nonde', basename(infile))) 'the non-differential genes' else 'the rest of the windowed universe'

    # Read this table's up-vs-background results and drop non-finite axis values
    plot_dataframe <- fread(infile) %>%
        filter(direction == 'up') %>%
        mutate(log2_odds_ratio = log2(odds_ratio), neg_log10_fdr = -log10(padj)) %>%
        filter(is.finite(log2_odds_ratio), is.finite(neg_log10_fdr))
    lfc_threshold <- plot_dataframe$lfc_threshold[1]

    # Choose labels: the four Polycomb datasets plus the strongest significant hits on each side
    forced_genes <- c('CBX8', 'SUZ12', 'EZH2', 'RNF2')
    top_genes <- plot_dataframe %>%
        filter(padj < 0.05) %>%
        mutate(side = ifelse(log2_odds_ratio > 0, 'enriched', 'depleted')) %>%
        group_by(side) %>%
        slice_max(abs(log2_odds_ratio), n = 8) %>%
        ungroup() %>%
        pull(tf_gene_name)
    label_dataframe <- plot_dataframe %>%
        filter(tf_gene_name %in% union(forced_genes, top_genes))

    # Plot
    gp <- ggplot(plot_dataframe, aes(x = log2_odds_ratio, y = neg_log10_fdr)) +
        geom_vline(xintercept = 0, colour = 'grey40', linewidth = 0.3) +
        geom_hline(yintercept = -log10(0.05), linetype = 'dashed', colour = 'grey40', linewidth = 0.3) +
        geom_point(colour = 'grey55', size = 1.8, alpha = 0.8) +
        geom_text_repel(data = label_dataframe, aes(label = tf_gene_name), size = 2.6, colour = 'grey15',
                        max.overlaps = Inf, min.segment.length = 0, seed = 1) +
        labs(x = 'log2(odds ratio)', y = '-log10(FDR)',
             title = 'ENCODE H1 ChIP-seq datasets enriched at genes\nupregulated in SOX4/SOX11 dKO',
             subtitle = glue('Fisher exact, {window_label}TSS +/-1kb bound genes among dKO-up genes\n(padj<0.05 & log2FC>{lfc_threshold}) vs {background_label}')) +
        theme_classic()

    # Write
    ggsave(outfile, gp, width = 7, height = 6, dpi = 300)
    png_outfile <- gsub('\\.pdf$', '.png', outfile)
    ggsave(png_outfile, gp, width = 7, height = 6, dpi = 300)
}

#############################################
########## 6. Collect ENCODE H1 hESC histone PTM ChIP-seq peaks
#############################################

collect_encode_h1_histone_chip_peaks <- function(infiles, outfile) {

    # Split infiles
    peak_file     <- infiles[grepl('encode_ptm_chipseq-peaks', infiles)]
    metadata_file <- infiles[grepl('sample_metadata', infiles)]

    # Read the ENCODE histone ChIP-seq sample metadata and keep the H1 hESC datasets
    metadata_dataframe <- fread(metadata_file) %>%
        filter(cell_type == 'H1') %>%
        select(dataset, histone_mark)

    # Read every ENCODE histone ChIP peak, recover the dataset accession from the peak name
    # (column 4 is '<accession>_peak<NNNNN>'), and keep only the H1 datasets' peaks
    result_dataframe <- fread(peak_file, select = 1:4, header = FALSE,
                              col.names = c('chr', 'start', 'end', 'peak_name')) %>%
        mutate(dataset = sub('_peak[0-9]+$', '', peak_name)) %>%
        filter(dataset %in% metadata_dataframe$dataset) %>%
        inner_join(metadata_dataframe, by = 'dataset') %>%
        select(chr, start, end, dataset, histone_mark)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 7. TSS-window histone regulons (bound-gene set per ENCODE dataset, +/-1kb around each canonical TSS)
#############################################

get_encode_histone_chip_tss_window_regulons <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    tss_range_file <- infiles[grepl('TSS_ranges-at_tss', infiles)]
    peak_file      <- infiles[grepl('encode_h1_histone_chip_peaks', infiles)]

    # Build +/-1kb windows around each canonical TSS
    window_bp <- 1000L
    tss_window_ranges <- import(tss_range_file, format = 'bed')
    start(tss_window_ranges) <- pmax(1L, start(tss_window_ranges) - window_bp)
    end(tss_window_ranges)   <- end(tss_window_ranges) + window_bp

    # Read the ENCODE H1 histone ChIP peaks and build ranges, 0-based -> 1-based
    peak_dataframe <- fread(peak_file)
    peak_ranges <- GRanges(seqnames = peak_dataframe$chr,
                           ranges = IRanges(start = peak_dataframe$start + 1L, end = peak_dataframe$end))

    # Overlap each window against the ChIP peaks (any overlap, >=1bp)
    overlap_hits <- findOverlaps(tss_window_ranges, peak_ranges, ignore.strand = TRUE)

    # Parse gene_id out of the window name (same convention as write_tss_window_geneset) and pair
    # each bound gene with the dataset and histone mark of the overlapping peak
    result_dataframe <- data.table(
        window_name  = tss_window_ranges$name[queryHits(overlap_hits)],
        dataset      = peak_dataframe$dataset[subjectHits(overlap_hits)],
        histone_mark = peak_dataframe$histone_mark[subjectHits(overlap_hits)]) %>%
        mutate(gene_id = sub('^([^_]+)_.*_promoter_[0-9]+$', '\\1', window_name)) %>%
        distinct(dataset, histone_mark, gene_id)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 8. Histone ChIP TSS-binding enrichment/depletion in ES dKO differential expression
#############################################

# Same design as test_encode_chip_enrichment, but keyed on histone_mark instead of tf_gene_name
test_encode_histone_chip_enrichment <- function(infiles, outfile, additional_params) {

    lfc_threshold <- as.numeric(additional_params[1])

    # Split infiles
    de_file      <- infiles[grepl('Ctrl_ES-vs-dKO_ES', basename(infiles))]
    regulon_file <- infiles[grepl('encode_h1_histone_chip_tss_window_regulons', basename(infiles))]

    # Read the per-dataset regulons and the DE table; universe = DE-tested genes that carry a
    # ChIP-bound TSS window
    regulon_dataframe <- fread(regulon_file)
    dataset_mark_dataframe <- regulon_dataframe %>% distinct(dataset, histone_mark)
    de_dataframe <- fread(de_file) %>%
        filter(!is.na(padj), gene_id %in% regulon_dataframe$gene_id)
    universe_genes <- de_dataframe %>% pull(gene_id)

    # In-universe bound-gene set per ENCODE dataset; drop datasets whose set is too small for a
    # stable odds ratio (<15 genes)
    min_regulon_size <- 15L
    regulon_gene_lists <- split(regulon_dataframe$gene_id, regulon_dataframe$dataset) %>%
        lapply(function(genes) intersect(unique(genes), universe_genes))
    regulon_gene_lists <- regulon_gene_lists[lengths(regulon_gene_lists) >= min_regulon_size]

    # dKO up/down gene sets at this threshold
    up_genes   <- de_dataframe %>% filter(padj < 0.05, log2FoldChange > lfc_threshold) %>% pull(gene_id)
    down_genes <- de_dataframe %>% filter(padj < 0.05, log2FoldChange < -lfc_threshold) %>% pull(gene_id)
    direction_gene_lists <- list(up = up_genes, down = down_genes)

    # 2x2 Fisher of each dataset's bound genes against each dKO direction, vs the rest of the universe
    result_dataframe <- lapply(names(regulon_gene_lists), function(dataset) {

        # This dataset's in-universe bound genes
        target_genes <- regulon_gene_lists[[dataset]]

        lapply(names(direction_gene_lists), function(direction) {

            direction_genes <- direction_gene_lists[[direction]]

            # Build the 2x2 contingency table (bound x direction) and run Fisher's exact test
            n_overlap <- length(intersect(target_genes, direction_genes))
            contingency_table <- matrix(
                c(n_overlap,
                  length(target_genes) - n_overlap,
                  length(direction_genes) - n_overlap,
                  length(universe_genes) - length(union(target_genes, direction_genes))),
                nrow = 2
            )
            fisher_result <- fisher.test(contingency_table)

            data.table(lfc_threshold = lfc_threshold, dataset = dataset, direction = direction,
                       n_universe = length(universe_genes), n_direction = length(direction_genes),
                       n_target = length(target_genes), n_overlap = n_overlap,
                       odds_ratio = unname(fisher_result$estimate),
                       ci_lower = fisher_result$conf.int[1], ci_upper = fisher_result$conf.int[2],
                       p_value = fisher_result$p.value)
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Attach the histone mark and adjust for multiple testing across all dataset x direction tests
    result_dataframe <- result_dataframe %>%
        left_join(dataset_mark_dataframe, by = 'dataset') %>%
        mutate(padj = p.adjust(p_value, method = 'BH')) %>%
        select(lfc_threshold, dataset, histone_mark, direction, n_universe, n_direction,
               n_target, n_overlap, odds_ratio, ci_lower, ci_upper, p_value, padj)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#######################################################
#######################################################
########## S6. deepTools ENCODE ChIP-seq signal at ES dKO gene groups
#######################################################
#######################################################

#############################################
########## 1. Gene group BEDs (protein-coding; up / down / invariant at padj<0.05 & |log2FC|>0.5)
#############################################

make_dko_gene_group_bed <- function(infiles, outfile, additional_params) {

    # Library
    library(glue)

    # Group
    group <- additional_params[1]

    # Split infiles
    de_file  <- infiles[grepl('Ctrl_ES-vs-SOX11_SOX4_dKO_ES', infiles)]
    gtf_file <- infiles[grepl('.gtf', infiles)]

    # Read protein-coding genes with a padj value and assign the DE group
    de_dataframe <- fread(de_file) %>%
        filter(gene_biotype == 'protein_coding', !is.na(padj)) %>%
        mutate(group = case_when(padj < 0.05 & log2FoldChange > 0.5 ~ 'up',
                                 padj < 0.05 & log2FoldChange < -0.5 ~ 'down',
                                 TRUE ~ 'invariant'))

    # Read Ensembl gene coordinates on the primary chromosomes, renamed to the UCSC style of the ENCODE bigWigs
    gene_dataframe <- fread(cmd = glue("awk -F'\\t' '$3 == \"gene\"' {gtf_file}"), header = FALSE, sep = '\t',
                            select = c(1, 4, 5, 7, 9), col.names = c('chr', 'start', 'end', 'strand', 'attributes')) %>%
        filter(chr %in% c(1:22, 'X', 'Y')) %>%
        mutate(chr = paste0('chr', chr),
               gene_id = sub('.*gene_id "([^"]+)".*', '\\1', attributes))

    # Build the BED (0-based start) for this group
    result_dataframe <- de_dataframe %>%
        filter(group == !!group) %>%
        inner_join(gene_dataframe, by = 'gene_id') %>%
        transmute(chr, start = start - 1L, end, gene_id, score = 0, strand) %>%
        arrange(chr, start)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t', col.names = FALSE)
}

#############################################
########## 2. Gene group BEDs at CAGE/ATAC TSSs (one TSS per gene: strongest CAGE, else closest to ATAC summit)
#############################################

make_dko_gene_group_tss_bed <- function(infiles, outfile, additional_params) {

    # Group
    group <- additional_params[1]

    # Split infiles
    de_file   <- infiles[grepl('Ctrl_ES-vs-SOX11_SOX4_dKO_ES', infiles)]
    cage_file <- infiles[grepl('cage_best_promoters', infiles)]
    atac_file <- infiles[grepl('accessible_promoters', infiles)]

    # Read protein-coding genes with a padj value and assign the DE group
    de_dataframe <- fread(de_file) %>%
        filter(gene_biotype == 'protein_coding', !is.na(padj)) %>%
        mutate(group = case_when(padj < 0.05 & log2FoldChange > 0.5 ~ 'up',
                                 padj < 0.05 & log2FoldChange < -0.5 ~ 'down',
                                 TRUE ~ 'invariant'))

    # Tier 1: strongest CAGE-supported promoter per gene (ties broken by distance to the CAGE peak), strip the Ensembl version suffix
    cage_dataframe <- fread(cage_file) %>%
        mutate(gene_id = gsub('\\..*', '', gene_id)) %>%
        arrange(gene_id, desc(cage_score), distance, promoter_start) %>%
        distinct(gene_id, .keep_all = TRUE) %>%
        select(gene_id, promoter_seqnames, promoter_start, promoter_strand)

    # Tier 2: ATAC-supported promoter closest to the summit, for genes CAGE didn't cover
    atac_dataframe <- fread(atac_file) %>%
        filter(!gene_id %in% cage_dataframe$gene_id) %>%
        arrange(gene_id, distance, promoter_start) %>%
        distinct(gene_id, .keep_all = TRUE) %>%
        select(gene_id, promoter_seqnames, promoter_start, promoter_strand)

    # Build the 1bp TSS BED (same coordinates as define_tss_regions) for this group, renamed to the UCSC style of the ENCODE bigWigs
    result_dataframe <- bind_rows(cage_dataframe, atac_dataframe) %>%
        filter(promoter_seqnames %in% c(1:22, 'X', 'Y')) %>%
        inner_join(de_dataframe %>% filter(group == !!group), by = 'gene_id') %>%
        transmute(chr = paste0('chr', promoter_seqnames), start = promoter_start - 1L, end = promoter_start, gene_id, score = 0, strand = promoter_strand) %>%
        arrange(chr, start)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t', col.names = FALSE)
}
