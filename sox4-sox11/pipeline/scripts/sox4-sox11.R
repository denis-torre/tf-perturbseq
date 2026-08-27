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
########## S1. Motif-under-peak target genes
#######################################################
#######################################################

#############################################
########## 1. SOX4/Sox11 ES0h motif-under-peak peaks
#############################################

get_sox4_sox11_es0h_motif_under_peak_peaks <- function(infiles, outfile) {

    # Library
    library(GenomicRanges)
    library(rtracklayer)

    # Split infiles
    sox11_bed_file    <- infiles[grepl('Sox11_MA0869', infiles)]
    sox4_bed_file     <- infiles[grepl('SOX4_MA0867', infiles)]
    genrich_peak_file <- infiles[grepl('genrich.narrowPeak', infiles)]

    # Read ES_0h Genrich peaks
    genrich_ranges <- import(genrich_peak_file, format = 'narrowPeak')

    # Read TOBIAS motif beds (bound + unbound) and keep hits under a Genrich peak
    motif_bed_files <- c(Sox11 = sox11_bed_file, SOX4 = sox4_bed_file)
    motif_col_names <- c('tfbs_chr', 'tfbs_start', 'tfbs_end', 'tfbs_name', 'tfbs_score', 'tfbs_strand',
                          'peak_chr', 'peak_start', 'peak_end', 'atac_peak_name', 'peak_score', 'peak_strand', 'footprint_score')
    peak_dataframe_list <- lapply(names(motif_bed_files), function(tf_name) {
        motif_dataframe <- fread(motif_bed_files[tf_name], col.names = motif_col_names)
        motif_ranges <- GRanges(seqnames = motif_dataframe$tfbs_chr,
                                 ranges = IRanges(start = motif_dataframe$tfbs_start + 1, end = motif_dataframe$tfbs_end))
        is_es_accessible <- overlapsAny(motif_ranges, genrich_ranges, ignore.strand = TRUE)
        data.table(tf = tf_name, atac_peak_name = unique(motif_dataframe[is_es_accessible, atac_peak_name]))
    })

    # Merge
    result_dataframe <- rbindlist(peak_dataframe_list)

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 2. Multiome-linked target genes
#############################################

get_sox4_sox11_es0h_multiome_linked_peak_genes <- function(infiles, outfile) {

    # Split infiles
    motif_peak_file      <- infiles[grepl('motif_under_peak_peaks', infiles)]
    atac_peak_table_file <- infiles[grepl('atac_peak_table', infiles)]
    multiome_atac_file   <- infiles[grepl('multiome_atac_links', infiles)]
    multiome_links_file  <- infiles[grepl('multiome_links', infiles) & !grepl('atac', infiles)]

    # Read
    motif_peak_dataframe      <- fread(motif_peak_file)
    atac_peak_table_dataframe <- fread(atac_peak_table_file, select = c('atac_peak_id', 'atac_peak_name'))
    multiome_atac_dataframe   <- fread(multiome_atac_file, select = c('multiome_peak_id', 'atac_peak_id'))
    multiome_links_dataframe  <- fread(multiome_links_file, select = c('multiome_peak_id', 'gene_name', 'cell_type', 'beta', 'padj'))

    # Map surviving peak names to atac_peak_id
    union_peak_ids <- unique(atac_peak_table_dataframe[atac_peak_name %in% unique(motif_peak_dataframe$atac_peak_name), atac_peak_id])

    # Link to multiome peaks under those ATAC peaks
    linked_multiome_peak_ids <- unique(multiome_atac_dataframe[atac_peak_id %in% union_peak_ids, multiome_peak_id])

    # Filter to significant positive ES-stage links
    result_dataframe <- unique(multiome_links_dataframe[
        multiome_peak_id %in% linked_multiome_peak_ids & cell_type == 'ES' & padj < 0.05 & beta > 0,
        .(gene_name)
    ])

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 3. Write gene set
#############################################

write_sox4_sox11_es0h_motif_target_gene_set <- function(infile, outfile) {

    # Read
    linked_gene_dataframe <- fread(infile)

    # Build
    result_dataframe <- data.table(
        gene_name = unique(linked_gene_dataframe$gene_name),
        gene_set  = 'SOX4_SOX11_ES0h_motif_under_peak_multiome_sig_pos_ES'
    )

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
}

#############################################
########## 4. Filter to ES dKO downregulated genes
#############################################

filter_sox4_sox11_es0h_motif_target_gene_set_dko_down <- function(infiles, outfileRoot) {

    # Split infiles
    gene_set_file <- infiles[grepl('gene_sets', infiles)]
    de_file       <- infiles[grepl('Ctrl_ES-vs-dKO_ES', infiles)]

    # Read
    gene_set_dataframe <- fread(gene_set_file)
    de_dataframe       <- fread(de_file, select = c('gene_name', 'log2FoldChange', 'padj'))

    # Loop over log2FC thresholds
    log2fc_thresholds <- c('0' = 0, '0p5' = -0.5, '1' = -1, '1p5' = -1.5)
    for (lfc_threshold in names(log2fc_thresholds)) {

        # Filter to significant, downregulated genes at this threshold
        down_gene_names <- de_dataframe[!is.na(padj) & padj < 0.05 & log2FoldChange < log2fc_thresholds[[lfc_threshold]], gene_name]
        result_genes <- intersect(gene_set_dataframe$gene_name, down_gene_names)

        # Get outfile
        outfile <- glue(outfileRoot)

        # Write
        writeLines(result_genes, outfile)

    }
}


#######################################################
#######################################################
########## S.
#######################################################
#######################################################

#############################################
########## . 
#############################################