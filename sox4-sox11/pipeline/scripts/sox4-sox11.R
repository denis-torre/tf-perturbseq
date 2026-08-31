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
