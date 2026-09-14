#################################################################
#################################################################
############### TF-PerturbSeq ChIP-Seq - R Support #################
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
########## 1. 
#############################################


#######################################################
#######################################################
########## S8. CUT&RUN
#######################################################
#######################################################

#############################################
########## 1. Summarize CUT&RUN QC
#############################################

# Collates the per-sample CUT&RUN QC sidecars produced by the s06-cutrun.dir tasks
# (samtools flagstat, Picard MarkDuplicates metrics, hg38 + dm6 fragment counts, the
# fragment-length histogram, MACS peak files, FRiP tables) into one table plus a
# multi-panel overview figure. Sample id is '{sample_name}_{replicate}', recovered as
# basename(dirname()) of every sidecar. The samplesheet arrives as the last element of
# infiles (resolved by the ruffus generator) - nothing is hardcoded here.

summarize_cutrun_qc <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(ggplot2))

    # Split infiles
    samplesheet_file    <- infiles[grepl('samplesheet\\.csv$', infiles)]
    raw_flagstat_files  <- infiles[grepl('\\.raw\\.flagstat$', infiles)]
    markdup_files       <- infiles[grepl('\\.markdup_metrics\\.txt$', infiles)]
    frag_files          <- infiles[grepl('\\.frag_count\\.txt$', infiles) & !grepl('\\.dm6\\.', infiles)]
    dm6_frag_files      <- infiles[grepl('\\.dm6\\.frag_count\\.txt$', infiles)]
    fraglen_files       <- infiles[grepl('\\.fragment_lengths\\.txt$', infiles)]
    peak_files          <- infiles[grepl('_peaks\\.(narrow|broad)Peak$', infiles)]
    frip_files          <- infiles[grepl('_frip\\.tsv$', infiles)]

    # Sample id from a sidecar path
    get_sample <- function(x) basename(dirname(x))

    # Samplesheet - one row per sample
    sample_metadata <- fread(samplesheet_file) %>%
        mutate(sample = paste(sample_name, replicate, sep = '_')) %>%
        dplyr::select(sample, target, genotype, antibody, replicate) %>%
        distinct()

    # Total reads + mapped % from the raw flagstat
    parse_flagstat <- function(f) {
        flagstat_lines <- readLines(f)
        total_reads <- as.numeric(sub(' .*', '', flagstat_lines[grepl('in total', flagstat_lines)][1]))
        mapped_pct <- as.numeric(sub('.*\\(([0-9.]+)%.*', '\\1', flagstat_lines[grepl(' mapped \\(', flagstat_lines)][1]))
        tibble(sample = get_sample(f), total_reads = total_reads, mapped_pct = mapped_pct)
    }
    align_dataframe <- bind_rows(lapply(raw_flagstat_files, parse_flagstat))

    # Duplication % from the Picard MarkDuplicates metrics
    parse_markdup <- function(f) {
        markdup_metrics <- fread(f, sep = '\t', skip = 'LIBRARY', nrows = 1)
        tibble(sample = get_sample(f), dup_pct = 100 * as.numeric(markdup_metrics[['PERCENT_DUPLICATION']]))
    }
    dup_dataframe <- bind_rows(lapply(markdup_files, parse_markdup))

    # Fragment counts (hg38 and dm6 spike-in)
    read_count <- function(f) as.numeric(readLines(f)[1])
    nfrag_dataframe <- tibble(sample = sapply(frag_files, get_sample), n_frag = sapply(frag_files, read_count))
    dm6_dataframe   <- tibble(sample = sapply(dm6_frag_files, get_sample), dm6_frag = sapply(dm6_frag_files, read_count))

    # Peak counts
    peak_dataframe <- tibble(
        sample  = sapply(peak_files, get_sample),
        n_peaks = sapply(peak_files, function(f) length(readLines(f)))
    )

    # FRiP
    frip_dataframe <- bind_rows(lapply(frip_files, function(f) {
        frip_row <- fread(f, sep = '\t')
        tibble(sample = get_sample(f), frip = as.numeric(frip_row[['frip']][1]))
    }))

    # Median fragment length - weighted median of the "<count> <length>" histogram
    weighted_median_length <- function(f) {
        hist_dataframe <- fread(f, header = FALSE) %>% arrange(V2)
        cumulative <- cumsum(hist_dataframe$V1)
        hist_dataframe$V2[which(cumulative >= cumulative[length(cumulative)] / 2)[1]]
    }
    fraglen_dataframe <- tibble(
        sample          = sapply(fraglen_files, get_sample),
        median_frag_len = sapply(fraglen_files, weighted_median_length)
    )

    # Assemble
    result_dataframe <- sample_metadata %>%
        left_join(align_dataframe, by = 'sample') %>%
        left_join(dup_dataframe, by = 'sample') %>%
        left_join(nfrag_dataframe, by = 'sample') %>%
        left_join(dm6_dataframe, by = 'sample') %>%
        left_join(peak_dataframe, by = 'sample') %>%
        left_join(frip_dataframe, by = 'sample') %>%
        left_join(fraglen_dataframe, by = 'sample') %>%
        mutate(spikein_pct = 100 * dm6_frag / (dm6_frag + n_frag)) %>%
        dplyr::select(sample, target, genotype, replicate, total_reads, mapped_pct,
                      dup_pct, n_frag, dm6_frag, spikein_pct, n_peaks, frip, median_frag_len) %>%
        arrange(sample)

    message(glue('{nrow(result_dataframe)} CUT&RUN samples summarized'))

    # Write table
    fwrite(result_dataframe, outfile, sep = '\t')

    # Overview figure
    plot_dataframe <- result_dataframe %>%
        dplyr::select(sample, total_reads, mapped_pct, dup_pct, spikein_pct,
                      n_peaks, frip, median_frag_len) %>%
        pivot_longer(-sample, names_to = 'metric', values_to = 'value') %>%
        mutate(metric = factor(metric, levels = c('total_reads', 'mapped_pct', 'dup_pct', 'spikein_pct',
                                                  'n_peaks', 'frip', 'median_frag_len')))

    qc_plot <- ggplot(plot_dataframe, aes(x = sample, y = value)) +
        geom_col(fill = '#4C72B0') +
        facet_wrap(~ metric, scales = 'free_y', ncol = 3) +
        theme_classic(base_size = 13) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(x = NULL, y = NULL, title = 'SOX CUT&RUN QC summary')

    ggsave(sub('\\.tsv$', '.png', outfile), qc_plot, width = 13, height = 8, dpi = 200)
    ggsave(sub('\\.tsv$', '.pdf', outfile), qc_plot, width = 13, height = 8)

}