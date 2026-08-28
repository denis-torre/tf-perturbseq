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
suppressPackageStartupMessages(require(tibble))
suppressPackageStartupMessages(require(glue))
suppressPackageStartupMessages(require(tidyr))

##### 2. Other libraries #####

#######################################################
#######################################################
########## S1. SOX4/Sox11 ES0h target genes and networks
#######################################################
#######################################################

#############################################
########## 1. SOX4/Sox11 ES0h motif-under-peak peaks
#############################################

get_es_peaks_with_sox4_sox11_motifs <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    sox11_bed_file    <- infiles[grepl('Sox11_MA0869', infiles)]
    sox4_bed_file     <- infiles[grepl('SOX4_MA0867', infiles)]
    genrich_peak_file <- infiles[grepl('genrich.narrowPeak', infiles)]

    # Read ES_0h Genrich peaks
    genrich_ranges <- import(genrich_peak_file, format = 'narrowPeak')

    # Read TOBIAS motif beds (bound + unbound) and keep hits fully within a Genrich peak
    motif_bed_files <- c(SOX11 = sox11_bed_file, SOX4 = sox4_bed_file)
    motif_col_names <- c('tfbs_chr', 'tfbs_start', 'tfbs_end', 'tfbs_name', 'tfbs_score', 'tfbs_strand',
                          'peak_chr', 'peak_start', 'peak_end', 'atac_peak_name', 'peak_score', 'peak_strand', 'footprint_score')
    peak_dataframe_list <- lapply(names(motif_bed_files), function(tf_name) {
        motif_dataframe <- fread(motif_bed_files[tf_name], col.names = motif_col_names)
        motif_ranges <- GRanges(seqnames = motif_dataframe$tfbs_chr,
                                 ranges = IRanges(start = motif_dataframe$tfbs_start + 1, end = motif_dataframe$tfbs_end))
        is_es_accessible <- overlapsAny(motif_ranges, genrich_ranges, type = 'within', ignore.strand = TRUE)
        accessible_peak_names <- motif_dataframe %>%
            filter(is_es_accessible) %>%
            distinct(atac_peak_name) %>%
            pull(atac_peak_name)
        data.table(tf = tf_name, atac_peak_name = accessible_peak_names)
    })

    # Merge
    result_dataframe <- rbindlist(peak_dataframe_list)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 1.2 ES0h motif-under-peak peaks, any TF (for a motif-matched gprofiler background)
#############################################

get_es_peaks_with_any_tf_motif <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    genrich_peak_file <- infiles[grepl('genrich.narrowPeak', infiles)]
    motif_bed_files    <- infiles[grepl('_all.bed$', infiles)]

    # Read ES_0h Genrich peaks
    genrich_ranges <- import(genrich_peak_file, format = 'narrowPeak')

    # For every TOBIAS TF footprint bed (all ~880 ES_0h TFs, not just SOX4/SOX11), keep ATAC peaks with
    # >=1 motif hit fully within a Genrich peak - union across TFs gives the motif-matched background universe
    accessible_peak_list <- lapply(motif_bed_files, function(bed_file) {
        motif_dataframe <- fread(bed_file, header = FALSE, select = c(1, 2, 3, 10),
                                  col.names = c('tfbs_chr', 'tfbs_start', 'tfbs_end', 'atac_peak_name'))
        motif_ranges <- GRanges(seqnames = motif_dataframe$tfbs_chr,
                                 ranges = IRanges(start = motif_dataframe$tfbs_start + 1, end = motif_dataframe$tfbs_end))
        is_es_accessible <- overlapsAny(motif_ranges, genrich_ranges, type = 'within', ignore.strand = TRUE)
        unique(motif_dataframe$atac_peak_name[is_es_accessible])
    })

    # Merge (union across TFs)
    result_dataframe <- data.table(atac_peak_name = unique(unlist(accessible_peak_list)))

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 1.3 ES0h CUT&RUN-under-peak peaks (real SOX4/SOX11 binding sites)
#############################################

get_es_peaks_with_sox4_sox11_cutrun_peaks <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    genrich_peak_file    <- infiles[grepl('genrich.narrowPeak', infiles)]
    atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
    sox4_bed_file        <- infiles[grepl('SOX4_clean_peaks', infiles)]
    sox11_bed_file       <- infiles[grepl('SOX11_clean_peaks', infiles)]

    # Read ES_0h Genrich peaks (ES-accessibility gate) and the ESC_DE atac peak set (source of atac_peak_name -
    # unlike the TOBIAS motif beds, CUT&RUN peaks carry no pre-embedded ESC_DE peak annotation, so we have to
    # derive atac_peak_name ourselves via overlap, same as ES-accessibility is derived for the motif branch)
    genrich_ranges <- import(genrich_peak_file, format = 'narrowPeak')
    atac_dataframe <- fread(atac_peak_table_file, select = c('chr', 'start', 'end', 'atac_peak_name'))
    atac_ranges <- GRanges(seqnames = atac_dataframe$chr,
                            ranges = IRanges(start = atac_dataframe$start + 1L, end = atac_dataframe$end),
                            atac_peak_name = atac_dataframe$atac_peak_name)
    es_accessible_atac_ranges <- atac_ranges[overlapsAny(atac_ranges, genrich_ranges, ignore.strand = TRUE)]

    # Read CUT&RUN peak beds (header row starting with '#chrom'; narrowPeak-like 10-column layout, but not
    # readable via rtracklayer::import(format='narrowPeak') because of that header row)
    cutrun_bed_files <- c(SOX4 = sox4_bed_file, SOX11 = sox11_bed_file)
    cutrun_col_names <- c('chrom', 'start', 'end', 'name', 'score', 'strand',
                           'signalValue', 'pValue', 'qValue', 'summit')
    peak_dataframe_list <- lapply(names(cutrun_bed_files), function(tf_name) {
        cutrun_dataframe <- fread(cutrun_bed_files[tf_name], skip = 1, header = FALSE, col.names = cutrun_col_names)
        # CUT&RUN beds use 'chr1' naming; this pipeline's ATAC/Genrich data use bare '1' - strip the prefix so
        # GRanges seqlevels actually line up (otherwise every overlap silently comes back empty)
        cutrun_ranges <- GRanges(seqnames = gsub('^chr', '', cutrun_dataframe$chrom),
                                  ranges = IRanges(start = cutrun_dataframe$start + 1L, end = cutrun_dataframe$end))
        # Any-overlap rule (not 'within' as in the motif branch): a CUT&RUN binding peak counts if it touches
        # an ES_0h-accessible ESC_DE ATAC peak at all
        overlap_hits <- findOverlaps(cutrun_ranges, es_accessible_atac_ranges, ignore.strand = TRUE)
        accessible_peak_names <- unique(es_accessible_atac_ranges$atac_peak_name[subjectHits(overlap_hits)])
        data.table(tf = tf_name, atac_peak_name = accessible_peak_names)
    })

    # Merge
    result_dataframe <- rbindlist(peak_dataframe_list)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. TF-resolved target edges (multiome linkage)
#############################################

get_sox4_sox11_target_edges_multiome <- function(infiles, outfile) {

    # Split infiles
    tf_to_peak_file       <- infiles[grepl('tf_to_peak', infiles)]
    atac_peak_table_file  <- infiles[grepl('atac_peak_table', infiles)]
    multiome_atac_file    <- infiles[grepl('multiome_atac_links', infiles)]
    multiome_links_file   <- infiles[grepl('multiome_links', basename(infiles)) & !grepl('atac', basename(infiles))]

    # Read
    tf_to_peak_dataframe       <- fread(tf_to_peak_file)
    atac_peak_table_dataframe  <- fread(atac_peak_table_file, select = c('atac_peak_id', 'atac_peak_name'))
    multiome_atac_dataframe    <- fread(multiome_atac_file, select = c('multiome_peak_id', 'atac_peak_id'))
    multiome_links_dataframe   <- fread(multiome_links_file, select = c('multiome_peak_id', 'gene_name', 'cell_type', 'beta', 'padj'))

    # Map surviving peaks to atac_peak_id, keeping tf
    peak_dataframe <- merge(tf_to_peak_dataframe, atac_peak_table_dataframe, by = 'atac_peak_name')

    # Link to multiome peaks and genes under those ATAC peaks
    edge_dataframe_all <- merge(peak_dataframe, multiome_atac_dataframe, by = 'atac_peak_id', allow.cartesian = TRUE)
    edge_dataframe_all <- merge(edge_dataframe_all, multiome_links_dataframe, by = 'multiome_peak_id', allow.cartesian = TRUE)

    # Filter to significant positive ES-stage links (as.data.table: dplyr::filter would drop the data.table class needed below)
    padj_threshold <- 0.1
    edge_dataframe <- edge_dataframe_all %>%
        filter(cell_type == 'ES', padj < padj_threshold, beta > 0) %>%
        as.data.table()

    # Collapse to one row per TF-enhancer-gene edge
    result_dataframe <- unique(edge_dataframe[, .(tf, atac_peak_id, atac_peak_name, gene_name, beta, padj)], by = c('tf', 'atac_peak_id', 'gene_name'))
    setorder(result_dataframe, tf, gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2.2 TF-resolved target edges (TSS-proximity linkage, +-1kb)
#############################################

get_sox4_sox11_target_edges_tss_proximity <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Split infiles
    tf_to_peak_file      <- infiles[grepl('tf_to_peak', infiles)]
    atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
    tss_bed_file         <- infiles[grepl('TSS_ranges-proximal', infiles)]
    gene_table_file      <- infiles[grepl('gene_table', infiles)]

    # Read
    tf_to_peak_dataframe      <- fread(tf_to_peak_file)
    atac_peak_table_dataframe <- fread(atac_peak_table_file, select = c('atac_peak_id', 'atac_peak_name', 'chr', 'start', 'end'))
    gene_table_dataframe      <- fread(gene_table_file, select = c('gene_id', 'gene_name'))

    # Map surviving (TF-bound) peaks to atac_peak_id + coordinates, keeping tf
    peak_dataframe <- merge(tf_to_peak_dataframe, atac_peak_table_dataframe, by = 'atac_peak_name')
    peak_ranges <- GRanges(seqnames = peak_dataframe$chr,
                            ranges = IRanges(start = peak_dataframe$start + 1L, end = peak_dataframe$end))

    # Read TSS +-1kb windows (already-built proximal windows from tf-gene-mapping, one row per gene promoter -
    # a gene can have multiple promoters, so multiple rows can map to the same gene_id)
    tss_dataframe <- fread(tss_bed_file, header = FALSE,
                            col.names = c('chr', 'start', 'end', 'name', 'score', 'strand'))
    tss_dataframe[, gene_id := sub('_.*', '', name)]
    tss_ranges <- GRanges(seqnames = tss_dataframe$chr,
                           ranges = IRanges(start = tss_dataframe$start + 1L, end = tss_dataframe$end))

    # Any-overlap rule: a TF-bound peak counts if it touches a gene's TSS +-1kb window at all
    overlap_hits <- findOverlaps(peak_ranges, tss_ranges, ignore.strand = TRUE)
    edge_dataframe <- data.table(peak_dataframe[queryHits(overlap_hits), .(tf, atac_peak_id, atac_peak_name)],
                                  gene_id = tss_dataframe$gene_id[subjectHits(overlap_hits)])

    # Map gene_id to gene_name; no per-edge multiome statistic exists for this linkage method
    edge_dataframe <- merge(edge_dataframe, gene_table_dataframe, by = 'gene_id')
    edge_dataframe[, `:=`(beta = NA_real_, padj = NA_real_)]

    # Collapse to one row per TF-enhancer-gene edge (also collapses multi-promoter hits on the same gene)
    result_dataframe <- unique(edge_dataframe[, .(tf, atac_peak_id, atac_peak_name, gene_name, beta, padj)], by = c('tf', 'atac_peak_id', 'gene_name'))
    setorder(result_dataframe, tf, gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2.5 Split target edges by regulon (SOX4-only / SOX11-only / union)
#############################################

split_sox4_sox11_regulons <- function(infile, outfileRoot) {

    # Read
    edge_dataframe <- fread(infile)

    # 'union' == the unfiltered edges, just relabeled/copied so the naming is uniform with sox4/sox11
    regulon_filters <- c('sox4' = 'SOX4', 'sox11' = 'SOX11', 'union' = NA_character_)
    for (regulon in names(regulon_filters)) {

        tf_filter <- regulon_filters[[regulon]]
        result_dataframe <- if (is.na(tf_filter)) copy(edge_dataframe) else edge_dataframe[tf == tf_filter]

        # Get outfile
        outfile <- glue(outfileRoot)

        # Write
        fwrite(result_dataframe, outfile, sep = '\t')

    }
}

#############################################
########## 3.1 Union gene set (SOX4/SOX11 targets)
#############################################

write_sox4_sox11_gene_set <- function(infile, outfile) {

    # Read
    edge_dataframe <- fread(infile, select = 'gene_name')

    # Collapse to one gene per row
    result_dataframe <- edge_dataframe %>% distinct(gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t', col.names = FALSE)
}

#############################################
########## 3.2 Background gene set (SOX4/SOX11 targets) - multiome linkage
#############################################

write_sox4_sox11_background_gene_set_multiome <- function(infile, outfile) {

    # Read
    multiome_links_dataframe <- fread(infile, select = c('gene_name', 'cell_type', 'beta', 'padj'))

    # Background: any gene with a significant, positive ES-stage multiome link, regardless of TF -
    # controls for the chromatin/multiome ascertainment bias rather than using a whole-genome background.
    # Source/regulon-agnostic - computed once, globally, and shared by every source x regulon combination.
    padj_threshold <- 0.1
    result_dataframe <- multiome_links_dataframe %>%
        filter(cell_type == 'ES', padj < padj_threshold, beta > 0) %>%
        distinct(gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t', col.names = FALSE)
}

#############################################
########## 3.2b Background gene set (SOX4/SOX11 targets) - TSS-proximity linkage
#############################################

write_sox4_sox11_background_gene_set_tss_proximity <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    genrich_peak_file    <- infiles[grepl('genrich.narrowPeak', infiles)]
    atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
    tss_bed_file         <- infiles[grepl('TSS_ranges-proximal', infiles)]
    gene_table_file      <- infiles[grepl('gene_table', infiles)]

    # Read ES_0h Genrich peaks (ES-accessibility gate) and the ESC_DE atac peak set, same pattern used to
    # derive ES-accessible peaks for the CUT&RUN branch
    genrich_ranges <- import(genrich_peak_file, format = 'narrowPeak')
    atac_dataframe <- fread(atac_peak_table_file, select = c('chr', 'start', 'end'))
    atac_ranges <- GRanges(seqnames = atac_dataframe$chr,
                            ranges = IRanges(start = atac_dataframe$start + 1L, end = atac_dataframe$end))
    es_accessible_atac_ranges <- atac_ranges[overlapsAny(atac_ranges, genrich_ranges, ignore.strand = TRUE)]

    # Read all gene TSS +-1kb windows (every gene, not just SOX4/SOX11-bound ones) and gene_id -> gene_name map
    tss_dataframe <- fread(tss_bed_file, header = FALSE,
                            col.names = c('chr', 'start', 'end', 'name', 'score', 'strand'))
    tss_dataframe[, gene_id := sub('_.*', '', name)]
    tss_ranges <- GRanges(seqnames = tss_dataframe$chr,
                           ranges = IRanges(start = tss_dataframe$start + 1L, end = tss_dataframe$end))
    gene_table_dataframe <- fread(gene_table_file, select = c('gene_id', 'gene_name'))

    # Background: any gene whose TSS +-1kb window overlaps ANY ES_0h-accessible ATAC peak, regardless of TF -
    # controls for chromatin-accessibility ascertainment bias, the TSS-proximity analog of the multiome background.
    # Source/regulon-agnostic - computed once, globally.
    overlap_hits <- findOverlaps(es_accessible_atac_ranges, tss_ranges, ignore.strand = TRUE)
    accessible_gene_ids <- unique(tss_dataframe$gene_id[subjectHits(overlap_hits)])
    result_dataframe <- gene_table_dataframe[gene_id %in% accessible_gene_ids, .(gene_name)] %>% distinct(gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t', col.names = FALSE)
}

#############################################
########## 3.3 Motif-matched background gene set (any TF, not just SOX4/SOX11) - multiome linkage
#############################################

write_sox4_sox11_motif_matched_background_gene_set_multiome <- function(infiles, outfile) {

    # Split infiles
    motif_peak_file      <- infiles[grepl('any_tf_motif_to_peak', infiles)]
    atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
    multiome_atac_file   <- infiles[grepl('multiome_atac_links', infiles)]
    multiome_links_file  <- infiles[grepl('multiome_links', basename(infiles)) & !grepl('atac', basename(infiles))]

    # Read
    motif_peak_dataframe      <- fread(motif_peak_file)
    atac_peak_table_dataframe <- fread(atac_peak_table_file, select = c('atac_peak_id', 'atac_peak_name'))
    multiome_atac_dataframe   <- fread(multiome_atac_file, select = c('multiome_peak_id', 'atac_peak_id'))
    multiome_links_dataframe  <- fread(multiome_links_file, select = c('multiome_peak_id', 'gene_name', 'cell_type', 'beta', 'padj'))

    # Map any-TF-motif-accessible peaks to atac_peak_id, then to multiome peaks and the genes under them
    peak_dataframe   <- merge(motif_peak_dataframe, atac_peak_table_dataframe, by = 'atac_peak_name')
    linked_dataframe <- merge(peak_dataframe, multiome_atac_dataframe, by = 'atac_peak_id', allow.cartesian = TRUE)
    linked_dataframe <- merge(linked_dataframe, multiome_links_dataframe, by = 'multiome_peak_id', allow.cartesian = TRUE)

    # Background: genes reachable through ANY TF-motif-matched, ES-accessible peak with a significant, positive
    # ES-stage multiome link - controls for motif-based-linking ascertainment, not just chromatin/multiome ascertainment.
    # Regulon-agnostic (motif-only concept, no CUT&RUN equivalent) - computed once, globally.
    padj_threshold <- 0.1
    result_dataframe <- linked_dataframe %>%
        filter(cell_type == 'ES', padj < padj_threshold, beta > 0) %>%
        distinct(gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t', col.names = FALSE)
}

#############################################
########## 3.3b Motif-matched background gene set (any TF, not just SOX4/SOX11) - TSS-proximity linkage
#############################################

write_sox4_sox11_motif_matched_background_gene_set_tss_proximity <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)

    # Split infiles
    motif_peak_file      <- infiles[grepl('any_tf_motif_to_peak', infiles)]
    atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
    tss_bed_file         <- infiles[grepl('TSS_ranges-proximal', infiles)]
    gene_table_file      <- infiles[grepl('gene_table', infiles)]

    # Read
    motif_peak_dataframe      <- fread(motif_peak_file)
    atac_peak_table_dataframe <- fread(atac_peak_table_file, select = c('atac_peak_id', 'atac_peak_name', 'chr', 'start', 'end'))
    gene_table_dataframe      <- fread(gene_table_file, select = c('gene_id', 'gene_name'))

    # Map any-TF-motif-accessible peaks to coordinates
    peak_dataframe <- merge(motif_peak_dataframe, atac_peak_table_dataframe, by = 'atac_peak_name')
    peak_ranges <- GRanges(seqnames = peak_dataframe$chr,
                            ranges = IRanges(start = peak_dataframe$start + 1L, end = peak_dataframe$end))

    # Read all gene TSS +-1kb windows
    tss_dataframe <- fread(tss_bed_file, header = FALSE,
                            col.names = c('chr', 'start', 'end', 'name', 'score', 'strand'))
    tss_dataframe[, gene_id := sub('_.*', '', name)]
    tss_ranges <- GRanges(seqnames = tss_dataframe$chr,
                           ranges = IRanges(start = tss_dataframe$start + 1L, end = tss_dataframe$end))

    # Background: genes reachable through ANY TF-motif-matched, ES-accessible peak via TSS-proximity -
    # controls for motif-based-linking ascertainment, not just chromatin-accessibility ascertainment.
    # Regulon-agnostic (motif-only concept, no CUT&RUN equivalent) - computed once, globally.
    overlap_hits <- findOverlaps(peak_ranges, tss_ranges, ignore.strand = TRUE)
    accessible_gene_ids <- unique(tss_dataframe$gene_id[subjectHits(overlap_hits)])
    result_dataframe <- gene_table_dataframe[gene_id %in% accessible_gene_ids, .(gene_name)] %>% distinct(gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t', col.names = FALSE)
}

#############################################
########## 4. Pathway enrichment (gprofiler)
#############################################

run_sox4_sox11_pathway_enrichment <- function(infiles, outfile) {

    # Library
    library(gprofiler2)

    # Split infiles
    gene_set_file    <- infiles[grepl('geneset', basename(infiles))]
    background_file  <- infiles[grepl('background', basename(infiles))]

    # Read (headerless: one gene per row)
    foreground_genes <- fread(gene_set_file, header = FALSE)$V1
    background_genes <- fread(background_file, header = FALSE)$V1

    # Run gprofiler (fdr rather than the default g:SCS - g:SCS is too conservative given how much
    # signal the matched multiome-linked background already shares with the SOX4/SOX11 foreground)
    gost_result <- gost(query = foreground_genes, organism = 'hsapiens', custom_bg = background_genes,
                        sources = c('GO:BP', 'GO:CC', 'GO:MF', 'KEGG', 'WP'), evcodes = TRUE,
                        correction_method = 'fdr')

    # Build result table (gost() returns NULL when nothing is significant)
    if (is.null(gost_result)) {
        result_dataframe <- data.table()
    } else {
        result_dataframe <- as.data.table(gost_result$result)
        if ('parents' %in% names(result_dataframe)) result_dataframe[, parents := NULL]
    }

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 5. Filter to ES dKO downregulated genes
#############################################

filter_dko_down_genes <- function(infiles, outfileRoot) {

    # Split infiles
    edge_file <- infiles[grepl('peak_to_gene', infiles)]
    de_file   <- infiles[grepl('Ctrl_ES-vs-dKO_ES', infiles)]

    # Read
    edge_dataframe <- fread(edge_file, select = 'gene_name')
    de_dataframe   <- fread(de_file, select = c('gene_name', 'log2FoldChange', 'padj'))

    # Loop over log2FC thresholds
    log2fc_thresholds <- c('0' = 0, '0_5' = -0.5, '1' = -1, '1_5' = -1.5)
    for (lfc_threshold in names(log2fc_thresholds)) {

        # Filter to significant, downregulated genes at this threshold
        down_gene_names <- de_dataframe %>%
            filter(!is.na(padj), padj < 0.05, log2FoldChange < log2fc_thresholds[[lfc_threshold]]) %>%
            pull(gene_name)
        result_genes <- intersect(edge_dataframe$gene_name, down_gene_names)

        # Get outfile
        outfile <- glue(outfileRoot)

        # Write
        writeLines(result_genes, outfile)

    }
}

#############################################
########## 6. TF-peak-gene Cytoscape network (no Venn/GO facets yet)
#############################################

export_sox4_sox11_cytoscape_network <- function(infiles, outfile) {

    # Library
    library(jsonlite)
    library(igraph)
    library(tidygraph)
    library(ggraph)

    # Split infiles
    edge_file <- infiles[grepl('peak_to_gene', infiles)]
    gene_file <- infiles[grepl('dko_down', infiles)]

    # Read
    edge_dataframe_all <- fread(edge_file)
    filtered_genes      <- readLines(gene_file)

    # Restrict to edges reaching one of the filtered (dKO-downregulated) genes
    edge_dataframe <- edge_dataframe_all[gene_name %in% filtered_genes]

    # Categorize peaks and genes by which TF(s) target them
    peak_category <- edge_dataframe[, .(n_tf = uniqueN(tf), has_sox4 = 'SOX4' %in% tf, has_sox11 = 'SOX11' %in% tf), by = atac_peak_id]
    peak_category[, category := fcase(n_tf == 2, 'Shared', has_sox4, 'SOX4-only', has_sox11, 'SOX11-only')]

    gene_category <- edge_dataframe[, .(n_tf = uniqueN(tf), has_sox4 = 'SOX4' %in% tf, has_sox11 = 'SOX11' %in% tf), by = gene_name]
    gene_category[, category := fcase(n_tf == 2, 'Shared', has_sox4, 'SOX4-only', has_sox11, 'SOX11-only')]

    # Colors: TF nodes solid, Peak/Gene nodes a lighter shade by which TF(s) they're linked to
    tf_colors       <- c('SOX4' = '#e41a1c', 'SOX11' = '#377eb8')
    category_colors <- c('SOX4-only' = '#fbb4ae', 'SOX11-only' = '#b3cde3', 'Shared' = '#decbe4')

    # Node tables: TF, peak (enhancer), gene
    tf_nodes <- data.table(
        id = paste0('TF:', unique(edge_dataframe$tf)),
        display_name = unique(edge_dataframe$tf),
        node_type = 'TF',
        category = NA_character_,
        fill_color = unname(tf_colors[unique(edge_dataframe$tf)])
    )
    peak_nodes <- unique(edge_dataframe[, .(atac_peak_id, display_name = atac_peak_name)])
    peak_nodes <- merge(peak_nodes, peak_category[, .(atac_peak_id, category)], by = 'atac_peak_id')
    peak_nodes <- peak_nodes[, .(id = paste0('Peak:', atac_peak_id), display_name, node_type = 'Peak',
                                  category, fill_color = unname(category_colors[category]))]
    gene_nodes <- unique(edge_dataframe[, .(gene_name, display_name = gene_name)])
    gene_nodes <- merge(gene_nodes, gene_category[, .(gene_name, category)], by = 'gene_name')
    gene_nodes <- gene_nodes[, .(id = paste0('Gene:', gene_name), display_name, node_type = 'Gene',
                                  category, fill_color = unname(category_colors[category]))]
    node_dataframe <- rbind(tf_nodes, peak_nodes, gene_nodes)

    # Edge tables: motif-to-peak, peak-to-gene
    motif_to_peak_edges <- unique(edge_dataframe[, .(source = paste0('TF:', tf), target = paste0('Peak:', atac_peak_id), edge_type = 'motif_to_peak')])
    peak_to_gene_edges   <- unique(edge_dataframe[, .(source = paste0('Peak:', atac_peak_id), target = paste0('Gene:', gene_name), edge_type = 'peak_to_gene', beta, padj)])
    edge_table <- rbind(motif_to_peak_edges, peak_to_gene_edges, fill = TRUE)

    # Write node and edge tables
    fwrite(node_dataframe, outfile, sep = '\t')
    edges_outfile <- gsub('nodes.tsv', 'edges.tsv', outfile)
    fwrite(edge_table, edges_outfile, sep = '\t')

    # Write Cytoscape.js JSON (.cyjs) - no preset layout positions yet
    cy_nodes <- lapply(seq_len(nrow(node_dataframe)), function(i) {
        r <- node_dataframe[i]
        list(data = list(id = r$id, name = r$id, display_name = r$display_name, node_type = r$node_type,
                         category = r$category, fill_color = r$fill_color))
    })
    cy_edges <- lapply(seq_len(nrow(edge_table)), function(i) {
        r <- edge_table[i]
        list(data = list(id = paste0('e', i), source = r$source, target = r$target, edge_type = r$edge_type, interaction = r$edge_type))
    })
    cy_json <- list(
        format_version = '1.0', generated_by = 'export_sox4_sox11_cytoscape_network',
        elements = list(nodes = cy_nodes, edges = cy_edges)
    )
    cyjs_outfile <- gsub('nodes.tsv', 'network.cyjs', outfile)
    write(toJSON(cy_json, auto_unbox = TRUE, null = 'null', digits = 6), cyjs_outfile)

    # Build the graph and compute a Kamada-Kawai layout
    graph <- graph_from_data_frame(d = edge_table[, .(source, target, edge_type)], vertices = node_dataframe, directed = TRUE)
    set.seed(42)
    layout_coords <- layout_with_kk(graph)
    graph_tbl <- as_tbl_graph(graph) %>%
        activate(nodes) %>%
        mutate(layout_x = layout_coords[, 1], layout_y = layout_coords[, 2])

    # Save the R network object (with the KK layout baked in)
    network_outfile <- gsub('nodes.tsv', 'network.rds', outfile)
    saveRDS(graph_tbl, network_outfile)

    # Plot and save the Kamada-Kawai layout
    title_text    <- file.path(basename(dirname(dirname(outfile))), basename(dirname(outfile)))
    subtitle_text <- glue('{sum(node_dataframe$node_type == "TF")} TFs, ',
                          '{sum(node_dataframe$node_type == "Peak")} peaks, ',
                          '{sum(node_dataframe$node_type == "Gene")} genes, ',
                          '{nrow(edge_table)} edges')
    network_plot <- ggraph(graph_tbl, layout = 'manual', x = layout_x, y = layout_y) +
        geom_edge_link(color = 'grey70', alpha = 0.4) +
        geom_node_point(aes(fill = fill_color, shape = node_type), color = 'grey10', stroke = 0.6, size = 3) +
        scale_fill_identity() +
        scale_shape_manual(values = c('TF' = 21, 'Peak' = 23, 'Gene' = 21), guide = 'none') +
        labs(title = title_text, subtitle = subtitle_text) +
        theme_void() +
        theme(plot.background = element_rect(fill = 'white', color = NA),
              panel.background = element_rect(fill = 'white', color = NA))
    png_outfile <- gsub('nodes.tsv', 'network.png', outfile)
    ggsave(png_outfile, network_plot, width = 8, height = 8, dpi = 300, bg = 'white')
}

#############################################
########## 7. Per-gene target table (with DE stats)
#############################################

get_sox4_sox11_target_genes <- function(infiles, outfile) {

    # Split infiles
    edge_file       <- infiles[grepl('peak_to_gene', infiles)]
    de_file         <- infiles[grepl('Ctrl_ES-vs-dKO_ES', infiles)]
    gene_table_file <- infiles[grepl('gene_table', infiles)]

    # Read
    edge_dataframe      <- fread(edge_file)
    de_dataframe        <- fread(de_file, select = c('gene_name', 'log2FoldChange', 'padj'))
    gene_table_dataframe <- unique(fread(gene_table_file, select = c('gene_id', 'gene_name', 'ensg_id')), by = 'gene_name')
    setnames(de_dataframe, 'padj', 'de_padj')

    # Build one row per TF-gene target call
    result_dataframe <- edge_dataframe[, .(n_enhancers = uniqueN(atac_peak_id), n_edges = .N), by = .(tf, gene_name)]
    result_dataframe <- merge(result_dataframe, gene_table_dataframe, by = 'gene_name', all.x = TRUE)
    result_dataframe <- merge(result_dataframe, de_dataframe, by = 'gene_name', all.x = TRUE)
    setorder(result_dataframe, tf, gene_name)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 8. dKO-down 2-way Venn Cytoscape export
#############################################

export_dko_down_venn_cytoscape <- function(infiles, outfile) {

    # Library
    library(igraph)
    library(tidygraph)
    library(ggraph)
    library(jsonlite)
    library(colorspace)

    # Split infiles
    target_file         <- infiles[grepl('tf_to_gene', infiles)]
    edge_file           <- infiles[grepl('peak_to_gene', infiles)]
    go_term_table_file  <- infiles[grepl('go_term_table', infiles)]
    go_gene_table_file  <- infiles[grepl('go_gene_table', infiles)]
    generif_file        <- infiles[grepl('generif', infiles)]

    # Read
    target_dataframe_all <- fread(target_file)
    edge_dataframe_all    <- fread(edge_file)

    # Filter to genes significantly downregulated in the ES dKO
    sig_down_genes <- target_dataframe_all %>%
        filter(!is.na(de_padj), de_padj < 0.05, log2FoldChange < 0) %>%
        distinct(gene_name) %>%
        pull(gene_name)
    # as.data.table: dplyr::filter would drop the data.table class needed below
    edge_dataframe   <- edge_dataframe_all %>% filter(gene_name %in% sig_down_genes) %>% as.data.table()
    target_dataframe <- target_dataframe_all %>% filter(gene_name %in% sig_down_genes) %>% as.data.table()

    # Categories: Shared / SOX4-only / Sox11-only, for both enhancer and gene nodes
    enh_tf <- unique(edge_dataframe[, .(tf, atac_peak_id)])
    enh_category <- enh_tf[, .(n_tf = uniqueN(tf), has_sox4 = 'SOX4' %in% tf, has_sox11 = 'Sox11' %in% tf), by = atac_peak_id]
    enh_category[, category := fcase(n_tf == 2, 'Shared', has_sox4, 'SOX4-only', has_sox11, 'Sox11-only')]

    gene_tf <- unique(edge_dataframe[, .(tf, gene_name)])
    gene_category <- gene_tf[, .(n_tf = uniqueN(tf), has_sox4 = 'SOX4' %in% tf, has_sox11 = 'Sox11' %in% tf), by = gene_name]
    gene_category[, category := fcase(n_tf == 2, 'Shared', has_sox4, 'SOX4-only', has_sox11, 'Sox11-only')]

    gene_ids <- unique(target_dataframe[, .(gene_name, gene_id, ensg_id)])
    gene_category <- merge(gene_category, gene_ids, by = 'gene_name', all.x = TRUE)

    # GO facet membership -> combo2 (Neural x Chromatin only; Signaling not used for grouping)
    facet_patterns <- list(
        neural = list(
            include = 'neur|axon|dendrit|synap|glia|myelin|cerebr|\\bbrain\\b|nervous system|ganglion|schwann|oligodendrocyte|astrocyte',
            exclude = 'dendritic cell|axoneme|synapsis|sphingomyelin'
        ),
        chromatin_transcription = list(
            include = 'histone|chromatin|nucleosome|epigenet|heterochromatin|euchromatin|chromodomain|bromodomain|dna methylation|polycomb|trithorax|transcription',
            exclude = 'reverse transcription|mitochondrial transcription|viral transcription'
        )
    )
    go_term_table <- fread(go_term_table_file) %>%
        filter(is_obsolete == 0) %>%
        select(go_id, go_name)
    go_gene_table <- fread(go_gene_table_file, select = c('gene_id', 'go_id', 'qualifier')) %>%
        filter(!grepl('^NOT', qualifier), gene_id %in% gene_category$gene_id)

    facet_gene_ids <- lapply(facet_patterns, function(p) {
        terms <- go_term_table %>%
            filter(grepl(p$include, go_name, ignore.case = TRUE), !grepl(p$exclude, go_name, ignore.case = TRUE))
        go_gene_table %>%
            filter(go_id %in% terms$go_id) %>%
            distinct(gene_id) %>%
            pull(gene_id)
    })
    gene_category[, `:=`(
        is_neural    = gene_id %in% facet_gene_ids$neural,
        is_chromatin = gene_id %in% facet_gene_ids$chromatin_transcription
    )]
    combo2_levels <- c('neural only', 'chromatin only', 'neural+chromatin', 'neither')
    gene_category[, combo2 := fcase(
        is_neural &  is_chromatin, 'neural+chromatin',
        is_neural & !is_chromatin, 'neural only',
       !is_neural &  is_chromatin, 'chromatin only',
        default = 'neither'
    )]
    gene_category[, combo2 := factor(combo2, levels = combo2_levels)]
    gene_n_by_cluster <- gene_category[, .N, by = combo2]; setkey(gene_n_by_cluster, combo2)

    # Famous/relevant labels, per combo2 group (skipped for "neither"/Other)
    LABELS_PER_CLUSTER <- 8
    generif_dataframe <- fread(generif_file, header = FALSE, col.names = c('gene_name', 'pmid'))
    citation_counts <- generif_dataframe[, .(n_citations = .N), by = gene_name]
    gene_category <- merge(gene_category, citation_counts, by = 'gene_name', all.x = TRUE)
    gene_category[is.na(n_citations), n_citations := 0L]

    gene_lfc <- unique(target_dataframe[, .(gene_name, log2FoldChange)])
    gene_category <- merge(gene_category, gene_lfc, by = 'gene_name', all.x = TRUE)

    venn2_region_order <- c('neural only', 'chromatin only', 'neural+chromatin')
    setorder(gene_category, combo2, -n_citations)
    gene_category[, label_famous := seq_len(.N) <= LABELS_PER_CLUSTER & combo2 %in% venn2_region_order, by = combo2]
    gene_category[, abs_log2fc := abs(log2FoldChange)]
    setorder(gene_category, combo2, -abs_log2fc, na.last = TRUE)
    gene_category[, label_relevant := seq_len(.N) <= LABELS_PER_CLUSTER & !is.na(log2FoldChange) & combo2 %in% venn2_region_order, by = combo2]
    gene_category[, abs_log2fc := NULL]
    setorder(gene_category, gene_name)
    gene_category[, label_reason := fcase(
        label_famous & label_relevant, 'both', label_famous, 'famous', label_relevant, 'relevant', default = 'none'
    )]

    # Packers - identical seeds/parameters to the figure this network mirrors
    pack_cloud <- function(n, r, a0, b0, pad = 0.015, batch = 400,
                            max_candidates_per_round = 200000, expand_factor = 1.03, seed) {
        set.seed(seed)
        min_sep <- 2 * r + pad
        xs <- numeric(n); ys <- numeric(n)
        placed <- 0; tried_since_expand <- 0
        while (placed < n) {
            rr <- sqrt(runif(batch)); th <- runif(batch, 0, 2 * pi)
            cx <- a0 * rr * cos(th); cy <- b0 * rr * sin(th)
            for (k in seq_len(batch)) {
                ok <- if (placed == 0) TRUE else all(sqrt((xs[seq_len(placed)] - cx[k])^2 + (ys[seq_len(placed)] - cy[k])^2) >= min_sep)
                if (ok) { placed <- placed + 1; xs[placed] <- cx[k]; ys[placed] <- cy[k]; if (placed == n) break }
            }
            tried_since_expand <- tried_since_expand + batch
            if (placed < n && tried_since_expand > max_candidates_per_round) {
                a0 <- a0 * expand_factor; b0 <- b0 * expand_factor; tried_since_expand <- 0
            }
        }
        list(x = xs, y = ys, half_width = diff(range(xs)) / 2, half_height = diff(range(ys)) / 2)
    }
    ellipse_axes <- function(n, r, aspect, density = 0.55) {
        area <- n * pi * r^2 / density
        b0 <- sqrt(area / (pi * aspect)); a0 <- aspect * b0
        list(a0 = a0, b0 = b0)
    }
    pack_region <- function(n, r, circles, include, exclude, center, density = 0.55, pad = 0.003,
                            batch = 400, max_candidates_per_round = 200000, expand_factor = 1.08, seed) {
        set.seed(seed)
        min_sep <- 2 * r + pad
        is_inside <- function(px, py) {
            ok <- rep(TRUE, length(px))
            for (cn in include) ok <- ok & ((px - circles[[cn]]$cx)^2 + (py - circles[[cn]]$cy)^2 <= circles[[cn]]$r^2)
            for (cn in exclude) ok <- ok & ((px - circles[[cn]]$cx)^2 + (py - circles[[cn]]$cy)^2 >  circles[[cn]]$r^2)
            ok
        }
        cand_r <- r * sqrt(n / density)
        xs <- numeric(n); ys <- numeric(n)
        placed <- 0; tried_since_expand <- 0
        while (placed < n) {
            rr <- sqrt(runif(batch)) * cand_r; th <- runif(batch, 0, 2 * pi)
            cx <- center[1] + rr * cos(th); cy <- center[2] + rr * sin(th)
            cand <- which(is_inside(cx, cy))
            for (k in cand) {
                ok <- if (placed == 0) TRUE else all(sqrt((xs[seq_len(placed)] - cx[k])^2 + (ys[seq_len(placed)] - cy[k])^2) >= min_sep)
                if (ok) { placed <- placed + 1; xs[placed] <- cx[k]; ys[placed] <- cy[k]; if (placed == n) break }
            }
            tried_since_expand <- tried_since_expand + batch
            if (placed < n && tried_since_expand > max_candidates_per_round) {
                cand_r <- cand_r * expand_factor; tried_since_expand <- 0
            }
        }
        list(x = xs, y = ys, half_width = diff(range(xs)) / 2, half_height = diff(range(ys)) / 2)
    }

    MM_PER_UNIT <- 4
    SIZE_ENH  <- 8
    SIZE_TF   <- 45
    SIZE_GENE <- 11
    size_to_r <- function(size_mm) (size_mm / 2) / MM_PER_UNIT
    R_ENH  <- size_to_r(SIZE_ENH)
    R_GENE <- size_to_r(SIZE_GENE)
    R_TF   <- size_to_r(SIZE_TF)

    # Enhancer tier
    enh_n <- enh_category[, .N, by = category]
    n_sox4_only  <- enh_n[category == 'SOX4-only', N]
    n_shared     <- enh_n[category == 'Shared', N]
    n_sox11_only <- enh_n[category == 'Sox11-only', N]

    ax_sox4_only  <- ellipse_axes(n_sox4_only,  R_ENH, aspect = 1)
    ax_shared     <- ellipse_axes(n_shared,     R_ENH, aspect = 1)
    ax_sox11_only <- ellipse_axes(n_sox11_only, R_ENH, aspect = 1)
    cloud_sox4_only  <- pack_cloud(n = n_sox4_only,  r = R_ENH, a0 = ax_sox4_only$a0,  b0 = ax_sox4_only$b0,  pad = 0.005, seed = 42)
    cloud_shared     <- pack_cloud(n = n_shared,     r = R_ENH, a0 = ax_shared$a0,     b0 = ax_shared$b0,     pad = 0.005, seed = 43)
    cloud_sox11_only <- pack_cloud(n = n_sox11_only, r = R_ENH, a0 = ax_sox11_only$a0, b0 = ax_sox11_only$b0, pad = 0.005, seed = 44)

    enh_gap <- 3 * R_ENH
    x_shared_center <- 0
    x_sox4_only_center  <- x_shared_center - cloud_shared$half_width - enh_gap - cloud_sox4_only$half_width
    x_sox11_only_center <- x_shared_center + cloud_shared$half_width + enh_gap + cloud_sox11_only$half_width

    enh_xy <- rbindlist(list(
        data.table(atac_peak_id = enh_category[category == 'SOX4-only',  atac_peak_id],
                   x = cloud_sox4_only$x  + x_sox4_only_center,  y = cloud_sox4_only$y),
        data.table(atac_peak_id = enh_category[category == 'Shared',     atac_peak_id],
                   x = cloud_shared$x     + x_shared_center,     y = cloud_shared$y),
        data.table(atac_peak_id = enh_category[category == 'Sox11-only', atac_peak_id],
                   x = cloud_sox11_only$x + x_sox11_only_center, y = cloud_sox11_only$y)
    ))
    enh_max_half_height <- max(cloud_sox4_only$half_height, cloud_shared$half_height, cloud_sox11_only$half_height)

    # Venn geometry: 2 equal circles, side by side
    VENN_D_RATIO <- 0.8
    venn_angles <- c(0, 180) * pi / 180
    venn_circle_names <- c('neural', 'chromatin')
    venn_region_defs <- list(
        `neural only`      = list(include = 'neural',                exclude = 'chromatin'),
        `chromatin only`   = list(include = 'chromatin',              exclude = 'neural'),
        `neural+chromatin` = list(include = c('neural', 'chromatin'), exclude = character(0))
    )
    venn_region_order <- names(venn_region_defs)

    set.seed(1)
    unit_circles <- setNames(lapply(seq_along(venn_circle_names), function(i)
        list(cx = VENN_D_RATIO * cos(venn_angles[i]), cy = VENN_D_RATIO * sin(venn_angles[i]), r = 1)), venn_circle_names)
    n_mc <- 2e6
    mc_xmin <- min(sapply(unit_circles, function(c) c$cx - c$r)); mc_xmax <- max(sapply(unit_circles, function(c) c$cx + c$r))
    mc_ymin <- min(sapply(unit_circles, function(c) c$cy - c$r)); mc_ymax <- max(sapply(unit_circles, function(c) c$cy + c$r))
    mc_px <- runif(n_mc, mc_xmin, mc_xmax); mc_py <- runif(n_mc, mc_ymin, mc_ymax)
    mc_box_area <- (mc_xmax - mc_xmin) * (mc_ymax - mc_ymin)
    region_area_frac <- numeric(length(venn_region_order)); names(region_area_frac) <- venn_region_order
    region_centroid_unit <- list()
    for (rn in venn_region_order) {
        d <- venn_region_defs[[rn]]
        ok <- rep(TRUE, n_mc)
        for (cn in d$include) ok <- ok & ((mc_px - unit_circles[[cn]]$cx)^2 + (mc_py - unit_circles[[cn]]$cy)^2 <= 1)
        for (cn in d$exclude) ok <- ok & ((mc_px - unit_circles[[cn]]$cx)^2 + (mc_py - unit_circles[[cn]]$cy)^2 >  1)
        region_area_frac[rn] <- sum(ok) / n_mc * mc_box_area
        region_centroid_unit[[rn]] <- c(mean(mc_px[ok]), mean(mc_py[ok]))
    }
    region_n <- sapply(venn_region_order, function(rn) gene_n_by_cluster[rn, N])
    DENSITY <- 0.55
    worst_ratio <- max(region_n / region_area_frac)
    HEADROOM_FACTOR <- 1.4
    VENN_R <- sqrt(worst_ratio * pi * R_GENE^2 / DENSITY) * HEADROOM_FACTOR

    circles <- setNames(lapply(seq_along(venn_circle_names), function(i)
        list(cx = VENN_D_RATIO * VENN_R * cos(venn_angles[i]), cy = VENN_D_RATIO * VENN_R * sin(venn_angles[i]), r = VENN_R)),
        venn_circle_names)

    venn_clouds <- lapply(seq_along(venn_region_order), function(i) {
        rn <- venn_region_order[i]; d <- venn_region_defs[[rn]]
        region_center <- region_centroid_unit[[rn]] * VENN_R
        pack_region(n = region_n[rn], r = R_GENE, circles = circles, include = d$include, exclude = d$exclude,
                   center = region_center, seed = 45 + i)
    })
    names(venn_clouds) <- venn_region_order

    venn_xy <- rbindlist(lapply(venn_region_order, function(rn) {
        genes_in_region <- gene_category[combo2 == rn, gene_name]
        cloud <- venn_clouds[[rn]]
        data.table(gene_name = genes_in_region, x = cloud$x, y = cloud$y)
    }))

    venn_xmin <- min(sapply(circles, function(c) c$cx - c$r)); venn_xmax <- max(sapply(circles, function(c) c$cx + c$r))
    venn_ymin <- min(sapply(circles, function(c) c$cy - c$r)); venn_ymax <- max(sapply(circles, function(c) c$cy + c$r))
    venn_half_height <- (venn_ymax - venn_ymin) / 2

    # "Other" cluster: everyone matching neither Neural nor Chromatin - set apart to the right
    n_other <- gene_n_by_cluster['neither', N]
    other_ax <- ellipse_axes(n_other, R_GENE, aspect = 1)
    other_cloud <- pack_cloud(n = n_other, r = R_GENE, a0 = other_ax$a0, b0 = other_ax$b0, pad = 0.003, seed = 53)
    gene_gap <- 6 * R_GENE
    other_center_x <- venn_xmax + gene_gap + other_cloud$half_width
    other_xy <- data.table(gene_name = gene_category[combo2 == 'neither', gene_name],
                           x = other_cloud$x + other_center_x, y = other_cloud$y)

    gene_xy_raw <- rbind(venn_xy, other_xy)
    gene_half_height <- max(venn_half_height, other_cloud$half_height)

    recenter_shift <- -mean(range(gene_xy_raw$x))
    gene_xy_raw[, x := x + recenter_shift]
    circles <- lapply(circles, function(c) { c$cx <- c$cx + recenter_shift; c })
    gene_xy <- gene_xy_raw

    # Tier y-positions
    tier_margin <- 8 * R_ENH
    Y_GENE <- 0
    Y_ENH  <- gene_half_height + tier_margin + enh_max_half_height
    Y_TF   <- Y_ENH + enh_max_half_height + tier_margin + R_TF
    enh_xy[, y := y + Y_ENH]
    gene_xy[, y := y + Y_GENE]

    enh_xy_lookup <- copy(enh_xy); setnames(enh_xy_lookup, 'atac_peak_id', 'to_peak')
    tf_enh_x <- merge(edge_dataframe[, .(tf, atac_peak_id)], enh_xy_lookup, by.x = 'atac_peak_id', by.y = 'to_peak')
    tf_x <- tf_enh_x[, .(x = mean(x)), by = tf]

    # Node table with precomputed hex colors + layout_x/layout_y
    NODE_BORDER <- 'grey60'
    UNANNOTATED <- 'grey80'
    enh_category_colors <- c('Shared' = '#decbe4', 'SOX4-only' = '#fbb4ae', 'Sox11-only' = '#b3cde3')
    tf_category_colors  <- c('SOX4-only' = '#D55E00', 'Sox11-only' = '#E69F00')
    blend_hex <- function(hex_colors, weights = NULL) {
        n <- length(hex_colors)
        if (is.null(weights)) weights <- rep(1, n)
        weights <- weights / sum(weights)
        lab_coords <- t(sapply(hex_colors, function(h) coords(as(hex2RGB(h), 'LAB'))))
        blended <- colSums(lab_coords * weights)
        hex(LAB(blended[1], blended[2], blended[3]))
    }
    NEURAL_HUE <- '#c93f55'; CHROMATIN_HUE <- '#3c4b99'   # klimt triad, same default as the figure this mirrors
    combo2_colors <- c('neural only' = NEURAL_HUE, 'chromatin only' = CHROMATIN_HUE,
                       'neural+chromatin' = blend_hex(c(NEURAL_HUE, CHROMATIN_HUE)), 'neither' = UNANNOTATED)

    tf_nodes <- data.table(
        id = c('TF:SOX4', 'TF:Sox11'), display_name = c('SOX4', 'Sox11'), node_type = 'TF', tier = 1L,
        category = c('SOX4-only', 'Sox11-only'), combo2 = NA_character_,
        is_neural = NA, is_chromatin = NA,
        ensg_id = NA_character_, log2FoldChange = NA_real_, n_citations = NA_integer_,
        label_reason = NA_character_, fill_color = unname(tf_category_colors[c('SOX4-only', 'Sox11-only')]),
        border_color = NODE_BORDER, node_size_mm = SIZE_TF, x = tf_x[match(c('SOX4', 'Sox11'), tf), x], y = Y_TF
    )
    enh_nodes <- data.table(
        id = paste0('ENH:', enh_category$atac_peak_id), display_name = NA_character_, node_type = 'Enhancer', tier = 2L,
        category = enh_category$category, combo2 = NA_character_,
        is_neural = NA, is_chromatin = NA,
        ensg_id = NA_character_, log2FoldChange = NA_real_, n_citations = NA_integer_,
        label_reason = NA_character_, fill_color = enh_category_colors[enh_category$category],
        border_color = NODE_BORDER, node_size_mm = SIZE_ENH,
        x = enh_xy$x[match(enh_category$atac_peak_id, enh_xy$atac_peak_id)],
        y = enh_xy$y[match(enh_category$atac_peak_id, enh_xy$atac_peak_id)]
    )
    gene_nodes <- data.table(
        id = paste0('GENE:', gene_category$gene_name), display_name = gene_category$gene_name, node_type = 'Gene', tier = 3L,
        category = gene_category$category, combo2 = as.character(gene_category$combo2),
        is_neural = gene_category$is_neural, is_chromatin = gene_category$is_chromatin,
        ensg_id = gene_category$ensg_id, log2FoldChange = gene_category$log2FoldChange, n_citations = gene_category$n_citations,
        label_reason = gene_category$label_reason, fill_color = combo2_colors[as.character(gene_category$combo2)],
        border_color = NODE_BORDER, node_size_mm = SIZE_GENE,
        x = gene_xy$x[match(gene_category$gene_name, gene_xy$gene_name)],
        y = gene_xy$y[match(gene_category$gene_name, gene_xy$gene_name)]
    )
    node_dataframe <- rbind(tf_nodes, enh_nodes, gene_nodes)
    setnames(node_dataframe, c('x', 'y'), c('layout_x', 'layout_y'))

    # Edge table - tf is NOT part of the dedup key
    tf_enh_edges <- unique(edge_dataframe[, .(source = paste0('TF:', tf), target = paste0('ENH:', atac_peak_id), edge_type = 'TF_to_enhancer', tf)])
    enh_gene_edges <- edge_dataframe[, .(source = paste0('ENH:', atac_peak_id), target = paste0('GENE:', gene_name), tf)]
    enh_gene_edges <- unique(enh_gene_edges)[, .(edge_type = 'enhancer_to_gene', tf = paste(sort(unique(tf)), collapse = ',')), by = .(source, target)]
    edge_table <- rbind(tf_enh_edges, enh_gene_edges, use.names = TRUE)

    # Write node and edge tables
    fwrite(node_dataframe, outfile, sep = '\t', na = 'NA', quote = FALSE)
    edges_outfile <- gsub('_nodes.tsv', '_edges.tsv', outfile)
    fwrite(edge_table, edges_outfile, sep = '\t', na = 'NA', quote = FALSE)

    # Write Venn circle reference table (for manual Annotation overlay - not auto-imported)
    circle_dataframe <- rbindlist(lapply(names(circles), function(cn) {
        data.table(set_name = cn, x0 = circles[[cn]]$cx, y0 = circles[[cn]]$cy, r = circles[[cn]]$r)
    }))
    circles_outfile <- gsub('_nodes.tsv', '_circles.tsv', outfile)
    fwrite(circle_dataframe, circles_outfile, sep = '\t', quote = FALSE)

    # Write Cytoscape.js JSON (.cyjs) - embeds position directly
    cy_nodes <- lapply(seq_len(nrow(node_dataframe)), function(i) {
        r <- node_dataframe[i]
        list(data = list(
            id = r$id, name = r$id, display_name = r$display_name, node_type = r$node_type, tier = r$tier,
            category = r$category, combo2 = r$combo2, is_neural = r$is_neural, is_chromatin = r$is_chromatin,
            ensg_id = r$ensg_id, log2FoldChange = r$log2FoldChange,
            n_citations = r$n_citations, label_reason = r$label_reason, fill_color = r$fill_color,
            border_color = r$border_color, node_size_mm = r$node_size_mm
        ), position = list(x = r$layout_x * 10, y = -r$layout_y * 10))
    })
    cy_edges <- lapply(seq_len(nrow(edge_table)), function(i) {
        r <- edge_table[i]
        list(data = list(id = paste0('e', i), source = r$source, target = r$target,
                         edge_type = r$edge_type, tf = r$tf, interaction = r$edge_type))
    })
    cy_json <- list(
        format_version = '1.0', generated_by = 'export_dko_down_venn_cytoscape',
        elements = list(nodes = cy_nodes, edges = cy_edges)
    )
    cyjs_outfile <- gsub('_nodes.tsv', '.cyjs', outfile)
    write(toJSON(cy_json, auto_unbox = TRUE, null = 'null', digits = 6), cyjs_outfile)
}