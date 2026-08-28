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
