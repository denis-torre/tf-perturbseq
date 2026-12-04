#################################################################
#################################################################
############### GSEA scores - R Support #################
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

##### 3. Settings #####
# DESeq2, as in archs4-census
ALPHA           <- 0.05
DESEQ_MIN_COUNT <- 10

# fgsea, shared by every comparison. sampleSize and nPermSimple raised over the defaults so
# p-values do not depend on the seed (benchmarked 2026-11-25)
GSEA_SEED        <- 42
GSEA_MIN_SIZE    <- 9
GSEA_MAX_SIZE    <- 5000
GSEA_SAMPLE_SIZE <- 2001
GSEA_NPERM       <- 100000

#######################################################
#######################################################
########## S1. Differential expression
#######################################################
#######################################################

#############################################
########## 1. DESeq2 - SOX4/SOX11 KO, ARCHS4 build
#############################################
run_deseq2 <- function(infiles, outfile, additional_params) {

    # Library
    library(DESeq2)

    # Split infiles
    counts_file <- infiles[grepl('counts', infiles)]
    gene_file   <- infiles[grepl('gene_annotations', infiles)]

    # Split additional_params
    control      <- additional_params[1]
    perturbation <- additional_params[2]

    # Read
    counts_dataframe <- fread(counts_file)
    gene_dataframe   <- fread(gene_file)

    # Get samples, controls first so the reference level sorts first
    control_samples      <- grep(glue('^{control}_rep'), colnames(counts_dataframe), value=TRUE)
    perturbation_samples <- grep(glue('^{perturbation}_rep'), colnames(counts_dataframe), value=TRUE)
    sample_order <- c(control_samples, perturbation_samples)

    # Build count matrix
    count_matrix <- as.matrix(counts_dataframe[, sample_order, with=FALSE])
    rownames(count_matrix) <- counts_dataframe$gene_id
    storage.mode(count_matrix) <- 'integer'

    # Build sample table
    sample_dataframe <- data.frame(
        condition = factor(c(rep('control', length(control_samples)), rep('perturbation', length(perturbation_samples))), levels=c('control', 'perturbation')),
        row.names = sample_order
    )
    arm_sizes <- table(sample_dataframe$condition)

    # Filter, then fit
    dds <- DESeqDataSetFromMatrix(countData=count_matrix, colData=sample_dataframe, design=~condition)
    dds <- dds[rowSums(counts(dds) >= DESEQ_MIN_COUNT) >= min(arm_sizes), ]
    dds <- DESeq(dds, quiet=TRUE)
    res <- results(dds, contrast=c('condition', 'perturbation', 'control'), alpha=ALPHA)

    # Shrink
    shrunk <- lfcShrink(dds, coef='condition_perturbation_vs_control', type='apeglm', quiet=TRUE)

    # Build
    result_dataframe <- data.table(
        gene_id        = rownames(res),
        baseMean       = res$baseMean,
        log2FoldChange = res$log2FoldChange,
        lfcShrunk      = shrunk[rownames(res), 'log2FoldChange'],
        lfcSE          = res$lfcSE,
        stat           = res$stat,
        pvalue         = res$pvalue,
        padj           = res$padj
    )
    result_dataframe <- merge(gene_dataframe, result_dataframe, by='gene_id')[order(pvalue)]

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#######################################################
#######################################################
########## S2. GSEA
#######################################################
#######################################################

#############################################
########## 1. fgsea
#############################################
# Shrunken log2 fold change by gene name, highest-baseMean row kept per name
get_ranking <- function(de_file, lfc_column) {
    fread(de_file) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(.data[[lfc_column]])) %>%
        arrange(desc(baseMean)) %>%
        distinct(gene_name, .keep_all=TRUE) %>%
        dplyr::select(gene_name, all_of(lfc_column)) %>%
        deframe()
}

run_gsea <- function(infiles, outfile, additional_params) {

    # Library
    library(fgsea)
    library(BiocParallel)

    # Split infiles
    de_file       <- infiles[1]
    geneset_files <- infiles[-1]

    # Split additional_params
    lfc_column <- additional_params[1]

    # Get source and comparison from the outfile path
    source_name   <- basename(dirname(dirname(outfile)))
    comparison_id <- basename(dirname(outfile))

    # Read ranking
    ranking <- get_ranking(de_file, lfc_column)

    # Run each collection, reseeding so results do not depend on collection order.
    # fgsea's padj is BH within the call, i.e. within comparison x collection
    result_dataframe <- lapply(geneset_files, function(geneset_file) {
        geneset_dataframe <- fread(geneset_file) %>%
            dplyr::rename(any_of(c(gene_set='set_name', gene_name='gene'))) %>%
            dplyr::select(gene_set, gene_name)
        genesets <- split(geneset_dataframe$gene_name, geneset_dataframe$gene_set)
        set.seed(GSEA_SEED)
        fgsea(pathways=genesets, stats=ranking, minSize=GSEA_MIN_SIZE, maxSize=GSEA_MAX_SIZE, eps=0,
              sampleSize=GSEA_SAMPLE_SIZE, nPermSimple=GSEA_NPERM, BPPARAM=SerialParam()) %>%
            mutate(collection=gsub('.tsv', '', basename(geneset_file)), leadingEdge=sapply(leadingEdge, paste, collapse=','))
    }) %>%
        bind_rows() %>%
        mutate(source=source_name, comparison_id=comparison_id, nr_ranked_genes=length(ranking)) %>%
        dplyr::select(source, comparison_id, collection, gene_set=pathway, size, ES, NES, pval, padj, log2err, nr_ranked_genes, leadingEdge) %>%
        arrange(collection, pval)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#######################################################
#######################################################
########## S3. Merge
#######################################################
#######################################################

#############################################
########## 1. Merge GSEA
#############################################
merge_gsea <- function(infiles, outfile) {

    # Read
    result_dataframe <- lapply(infiles, fread, select=c('source', 'comparison_id', 'collection', 'gene_set', 'size', 'NES', 'pval', 'padj', 'log2err')) %>%
        rbindlist()

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################