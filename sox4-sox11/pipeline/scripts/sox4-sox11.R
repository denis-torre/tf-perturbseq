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
