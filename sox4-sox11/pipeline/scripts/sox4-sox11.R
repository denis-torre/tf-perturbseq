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
########## S1. TSS windows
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
########## 4. Gene sets (one gene name per line)
#############################################

write_tss_window_geneset <- function(infile, outfile) {

    # Read and parse gene_name out of the window name
    gene_names <- fread(infile, select = 'window_name') %>%
        mutate(gene_name = sub('^[^_]+_(.*)_promoter_[0-9]+$', '\\1', window_name)) %>%
        distinct(gene_name) %>%
        pull(gene_name)

    # Write
    writeLines(gene_names, outfile)
}

#############################################
########## 5. Merged gene sets (SOX4+SOX11 union, per binding type)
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

    # Parse gene_name out of the window name
    gene_names <- sub('^[^_]+_(.*)_promoter_[0-9]+$', '\\1', background_ranges$name) %>% unique()

    # Write
    writeLines(gene_names, outfile)
}

#############################################
########## 7. GO Biological Process enrichment (gprofiler)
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
