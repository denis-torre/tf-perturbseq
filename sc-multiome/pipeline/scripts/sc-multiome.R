#################################################################
#################################################################
############### TF-PerturbSeq - sc-multiome - R Support #################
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
suppressPackageStartupMessages(require(ggplot2))

##### 2. Other libraries #####

#######################################################
#######################################################
########## S1. CellRanger-ARC
#######################################################
#######################################################

#############################################
########## 1. 
#############################################

#######################################################
#######################################################
########## S2. Seurat QC
#######################################################
#######################################################

# #############################################
# ########## 1. Create Seurat object and QC plots
# #############################################

# create_seurat_qc_plots <- function(infiles, outfile) {

#     # Load libraries
#     require(Seurat)
#     require(Signac)
#     require(patchwork)
#     require(EnsDb.Hsapiens.v86)

#     # Parse sample name
#     sample_name <- basename(dirname(dirname(infiles)))

#     # Define cellranger-arc output paths
#     cellranger_outs_dir <- dirname(infiles)

#     # Read 10x multiome data
#     counts <- Read10X_h5(file.path(cellranger_outs_dir, 'filtered_feature_bc_matrix.h5'))
#     fragpath <- file.path(cellranger_outs_dir, 'atac_fragments.tsv.gz')

#     # Get gene annotations for ATAC
#     annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
#     seqlevelsStyle(annotations) <- 'UCSC'

#     # Create ATAC assay
#     atac_assay <- CreateChromatinAssay(
#         counts   = counts$Peaks,
#         sep      = c(':', '-'),
#         fragments = fragpath,
#         annotation = annotations
#     )

#     # Create Seurat object with RNA
#     seurat_object <- CreateSeuratObject(
#         counts   = counts$`Gene Expression`,
#         assay    = 'RNA',
#         project  = sample_name
#     )

#     # Add ATAC assay
#     seurat_object[['ATAC']] <- atac_assay

#     # Compute per-cell QC metrics — RNA
#     seurat_object[['percent_mt']] <- PercentageFeatureSet(seurat_object, pattern = '^MT-')
#     seurat_object[['percent_ribo']] <- PercentageFeatureSet(seurat_object, pattern = '^RP[SL]')

#     # Compute per-cell QC metrics — ATAC
#     DefaultAssay(seurat_object) <- 'ATAC'
#     seurat_object <- NucleosomeSignal(seurat_object)
#     seurat_object <- TSSEnrichment(seurat_object, fast = FALSE)

#     # Extract metadata for plotting
#     metadata_dataframe <- seurat_object@meta.data %>%
#         tibble::rownames_to_column('barcode')

#     # Set up output directory
#     outdir <- dirname(outfile)
#     dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

#     ############################################
#     # Plot 1. RNA: nCount vs nFeature scatter
#     ############################################
#     p1 <- ggplot(metadata_dataframe, aes(x = nCount_RNA, y = nFeature_RNA)) +
#         geom_point(alpha = 0.1, size = 0.3, color = 'steelblue') +
#         scale_x_log10() +
#         scale_y_log10() +
#         labs(title = glue('{sample_name} — RNA: UMI counts vs genes detected'),
#              x = 'nCount_RNA (UMIs)', y = 'nFeature_RNA (genes)') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_rna_counts_vs_features.png')),
#            p1, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 2. RNA: nCount distribution
#     ############################################
#     p2 <- ggplot(metadata_dataframe, aes(x = nCount_RNA)) +
#         geom_histogram(bins = 100, fill = 'steelblue', color = 'black', linewidth = 0.1) +
#         scale_x_log10() +
#         labs(title = glue('{sample_name} — RNA: UMI count distribution'),
#              x = 'nCount_RNA (log10)', y = 'Cells') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_rna_ncount_hist.png')),
#            p2, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 3. RNA: nFeature distribution
#     ############################################
#     p3 <- ggplot(metadata_dataframe, aes(x = nFeature_RNA)) +
#         geom_histogram(bins = 100, fill = 'steelblue', color = 'black', linewidth = 0.1) +
#         scale_x_log10() +
#         labs(title = glue('{sample_name} — RNA: gene count distribution'),
#              x = 'nFeature_RNA (log10)', y = 'Cells') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_rna_nfeature_hist.png')),
#            p3, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 4. RNA: percent mitochondrial
#     ############################################
#     p4 <- ggplot(metadata_dataframe, aes(x = nCount_RNA, y = percent_mt)) +
#         geom_point(alpha = 0.1, size = 0.3, color = 'firebrick') +
#         scale_x_log10() +
#         labs(title = glue('{sample_name} — RNA: percent mitochondrial vs UMI'),
#              x = 'nCount_RNA', y = '% Mitochondrial') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_rna_percent_mt.png')),
#            p4, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 5. RNA: percent ribosomal
#     ############################################
#     p5 <- ggplot(metadata_dataframe, aes(x = nCount_RNA, y = percent_ribo)) +
#         geom_point(alpha = 0.1, size = 0.3, color = 'darkgreen') +
#         scale_x_log10() +
#         labs(title = glue('{sample_name} — RNA: percent ribosomal vs UMI'),
#              x = 'nCount_RNA', y = '% Ribosomal') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_rna_percent_ribo.png')),
#            p5, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 6. ATAC: nCount vs nFeature scatter
#     ############################################
#     p6 <- ggplot(metadata_dataframe, aes(x = nCount_ATAC, y = nFeature_ATAC)) +
#         geom_point(alpha = 0.1, size = 0.3, color = 'darkorange') +
#         scale_x_log10() +
#         scale_y_log10() +
#         labs(title = glue('{sample_name} — ATAC: fragment counts vs peaks detected'),
#              x = 'nCount_ATAC (fragments)', y = 'nFeature_ATAC (peaks)') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_atac_counts_vs_features.png')),
#            p6, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 7. ATAC: nCount distribution
#     ############################################
#     p7 <- ggplot(metadata_dataframe, aes(x = nCount_ATAC)) +
#         geom_histogram(bins = 100, fill = 'darkorange', color = 'black', linewidth = 0.1) +
#         scale_x_log10() +
#         labs(title = glue('{sample_name} — ATAC: fragment count distribution'),
#              x = 'nCount_ATAC (log10)', y = 'Cells') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_atac_ncount_hist.png')),
#            p7, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 8. ATAC: TSS enrichment vs nCount
#     ############################################
#     p8 <- ggplot(metadata_dataframe, aes(x = nCount_ATAC, y = TSS.enrichment)) +
#         geom_point(alpha = 0.1, size = 0.3, color = 'darkorange') +
#         scale_x_log10() +
#         labs(title = glue('{sample_name} — ATAC: TSS enrichment vs fragment count'),
#              x = 'nCount_ATAC', y = 'TSS enrichment score') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_atac_tss_enrichment.png')),
#            p8, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 9. ATAC: TSS enrichment distribution
#     ############################################
#     p9 <- ggplot(metadata_dataframe, aes(x = TSS.enrichment)) +
#         geom_histogram(bins = 100, fill = 'darkorange', color = 'black', linewidth = 0.1) +
#         labs(title = glue('{sample_name} — ATAC: TSS enrichment distribution'),
#              x = 'TSS enrichment score', y = 'Cells') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_atac_tss_enrichment_hist.png')),
#            p9, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 10. ATAC: nucleosome signal vs nCount
#     ############################################
#     p10 <- ggplot(metadata_dataframe, aes(x = nCount_ATAC, y = nucleosome_signal)) +
#         geom_point(alpha = 0.1, size = 0.3, color = 'purple4') +
#         scale_x_log10() +
#         labs(title = glue('{sample_name} — ATAC: nucleosome signal vs fragment count'),
#              x = 'nCount_ATAC', y = 'Nucleosome signal') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_atac_nucleosome_signal.png')),
#            p10, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 11. ATAC: nucleosome signal distribution
#     ############################################
#     p11 <- ggplot(metadata_dataframe, aes(x = nucleosome_signal)) +
#         geom_histogram(bins = 100, fill = 'purple4', color = 'black', linewidth = 0.1) +
#         xlim(0, 5) +
#         labs(title = glue('{sample_name} — ATAC: nucleosome signal distribution'),
#              x = 'Nucleosome signal', y = 'Cells') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_atac_nucleosome_signal_hist.png')),
#            p11, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 12. Joint: RNA nCount vs ATAC nCount
#     ############################################
#     p12 <- ggplot(metadata_dataframe, aes(x = nCount_RNA, y = nCount_ATAC)) +
#         geom_point(alpha = 0.1, size = 0.3, color = 'grey30') +
#         scale_x_log10() +
#         scale_y_log10() +
#         labs(title = glue('{sample_name} — RNA vs ATAC UMI counts'),
#              x = 'nCount_RNA', y = 'nCount_ATAC') +
#         theme_classic()
#     ggsave(file.path(outdir, glue('{sample_name}-qc_joint_rna_vs_atac.png')),
#            p12, width = 7, height = 5, dpi = 200)

#     ############################################
#     # Plot 13. Summary violin panel
#     ############################################
#     violin_dataframe <- metadata_dataframe %>%
#         dplyr::select(barcode, nCount_RNA, nFeature_RNA, percent_mt,
#                       nCount_ATAC, nFeature_ATAC, TSS.enrichment, nucleosome_signal) %>%
#         pivot_longer(-barcode, names_to = 'metric', values_to = 'value')

#     p13 <- ggplot(violin_dataframe, aes(x = metric, y = value)) +
#         geom_violin(fill = 'grey80', scale = 'width') +
#         facet_wrap(~ metric, scales = 'free', ncol = 4) +
#         labs(title = glue('{sample_name} — QC metric violins')) +
#         theme_classic() +
#         theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
#     ggsave(file.path(outdir, glue('{sample_name}-qc_violin_summary.png')),
#            p13, width = 14, height = 7, dpi = 200)

#     # Save Seurat object
#     saveRDS(seurat_object, outfile)

# }

# #######################################################
# #######################################################
# ########## S3. SCARlink preprocessing — Seurat + ArchR
# #######################################################
# #######################################################

# #############################################
# ########## 1. Build Seurat + ArchR objects for SCARlink
# #############################################

# runSeurat <- function(infile, outfile) {

#     # Load libraries
#     require(Seurat)
#     require(ArchR)
#     require(rtracklayer)

#     #############################################
#     # Set up paths
#     #############################################

#     # Derive paths from infile (cellranger summary.csv)
#     # Derive paths — remap data/sc-multiome/... to /mnt/data/... inside Singularity
#     outs_dir    <- sub('^data/sc-multiome', '/mnt/data', dirname(infile))
#     sample_name <- basename(dirname(outs_dir))
#     fragment_file <- file.path(outs_dir, 'atac_fragments.tsv.gz')
#     outdir      <- sub('^data/sc-multiome', '/mnt/data', dirname(outfile))
#     archr_dir   <- file.path(outdir, glue('{sample_name}-archr'))
#     dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

#     # Matrix directory (MEX format — no hdf5r needed)
#     matrix_dir <- file.path(outs_dir, 'filtered_feature_bc_matrix')

#     # Reference files — mounted at /mnt/ref inside the Singularity container
#     fai_file <- '/mnt/ref/fasta/genome.fa.fai'
#     gtf_file <- '/mnt/ref/genes/genes.gtf.gz'

#     # Build chrom sizes from FASTA index (col1=chrom, col2=length)
#     chrom_sizes_dataframe <- data.table::fread(fai_file, sep='\t', header=FALSE,
#         select=1:2, col.names=c('chr', 'size')) %>%
#         dplyr::filter(grepl('^chr([0-9]+|X|Y)$', chr))
#     chrom_sizes_ranges <- GenomicRanges::GRanges(
#         seqnames = chrom_sizes_dataframe$chr,
#         ranges   = IRanges::IRanges(start=1, end=chrom_sizes_dataframe$size)
#     )
#     GenomeInfoDb::seqlengths(chrom_sizes_ranges) <- chrom_sizes_dataframe$size

#     # Build genome annotation directly as a SimpleList (bypasses BSgenome requirement)
#     genome_annotation <- S4Vectors::SimpleList(
#         genome     = 'hg38',
#         chromSizes = chrom_sizes_ranges,
#         blacklist  = GenomicRanges::GRanges()
#     )

#     # Parse GTF with rtracklayer and extract genes/exons/TSS for gene annotation
#     gtf_ranges <- rtracklayer::import(gtf_file)
#     gene_ranges <- gtf_ranges[gtf_ranges$type == 'gene']
#     exon_ranges <- gtf_ranges[gtf_ranges$type == 'exon']
#     tss_ranges  <- GenomicRanges::resize(gene_ranges, width=1, fix='start')
#     gene_annotation <- createGeneAnnotation(
#         genes = gene_ranges,
#         exons = exon_ranges,
#         TSS   = tss_ranges
#     )

#     # Set ArchR threads (skip addArchRGenome — using custom annotations above)
#     addArchRThreads(threads=4)

#     #############################################
#     # Build Seurat scRNA object
#     #############################################

#     # Read filtered GEX counts manually — Read10X fails on cellranger-arc features.tsv.gz
#     # because it contains blank lines between every data row
#     features_dataframe <- data.table::fread(
#         file.path(matrix_dir, 'features.tsv.gz'), sep='\t', header=FALSE, fill=TRUE,
#         col.names=c('id', 'name', 'type', 'chr', 'start', 'end')
#     ) %>% dplyr::filter(!is.na(id) & id != '')

#     barcodes_dataframe <- data.table::fread(
#         file.path(matrix_dir, 'barcodes.tsv.gz'), sep='\t', header=FALSE,
#         col.names='barcode'
#     )

#     # Read full sparse matrix (rows = all features, cols = barcodes)
#     full_matrix <- Matrix::readMM(file.path(matrix_dir, 'matrix.mtx.gz'))

#     # Subset rows to Gene Expression features only
#     gex_idx <- which(features_dataframe$type == 'Gene Expression')
#     rna_counts <- full_matrix[gex_idx, ]
#     rownames(rna_counts) <- features_dataframe$name[gex_idx]
#     colnames(rna_counts) <- barcodes_dataframe$barcode

#     # Create Seurat object
#     seurat_object <- CreateSeuratObject(
#         counts  = rna_counts,
#         project = sample_name,
#         min.cells = 3,
#         min.features = 200
#     )

#     # Normalise using relative counts (as required by SCARlink)
#     seurat_object <- NormalizeData(seurat_object, normalization.method='RC')

#     # Rename cells to match ArchR format: sample#barcode-1
#     seurat_object <- RenameCells(
#         seurat_object,
#         new.names = paste0(sample_name, '#', colnames(seurat_object))
#     )

#     # Save Seurat object (remap outfile path to /mnt/data)
#     saveRDS(seurat_object, sub('^data/sc-multiome', '/mnt/data', outfile))

#     #############################################
#     # Build ArchR scATAC object with tile matrix
#     #############################################

#     # Create Arrow file from cellranger fragment file
#     arrow_files <- createArrowFiles(
#         inputFiles        = fragment_file,
#         sampleNames       = sample_name,
#         outputDirectory   = outdir,
#         geneAnnotation    = gene_annotation,
#         genomeAnnotation  = genome_annotation,
#         minTSS            = 4,
#         minFrags          = 1000,
#         addTileMat        = TRUE,
#         addGeneScoreMat   = FALSE,
#         force             = TRUE
#     )

#     # Create ArchR project
#     archr_object <- ArchRProject(
#         ArrowFiles       = arrow_files,
#         outputDirectory  = archr_dir,
#         geneAnnotation   = gene_annotation,
#         genomeAnnotation = genome_annotation,
#         copyArrows       = FALSE
#     )

#     # Ensure tile matrix is non-binarized (required by SCARlink)
#     archr_object <- addTileMatrix(
#         input    = archr_object,
#         tileSize = 500,
#         binarize = FALSE,
#         force    = TRUE
#     )

#     # Subset ArchR to cells present in the Seurat object
#     seurat_barcodes <- colnames(seurat_object)
#     archr_object <- archr_object[archr_object$cellNames %in% seurat_barcodes, ]

#     # Save ArchR project
#     saveArchRProject(ArchRProj=archr_object, outputDirectory=archr_dir, load=FALSE)

# }

#############################################
########## . 
#############################################

preprocess_data <- function(infile, outfile) {

    # Library
    suppressPackageStartupMessages(require(Seurat))
    suppressPackageStartupMessages(require(ArchR))
    sessionInfo()

    # Paths
    cellranger_outs <- file.path(infile, 'outs')
    project_name <- basename(infile)
    outdir <- dirname(outfile)

    # Setwd to output directory (ArchR creates relative paths to Arrow files)
    setwd(outdir)

    # Read filtered feature-barcode matrix from CellRanger ARC output
    scrna_dataframe_h5 <- file.path(cellranger_outs, 'filtered_feature_bc_matrix.h5')
    scrna_counts <- Read10X_h5(scrna_dataframe_h5)$`Gene Expression`
    scrna_object <- CreateSeuratObject(counts = scrna_counts, project = project_name)

    # Rename cells so they match ArchR format (sample#barcode-1)
    scrna_object <- RenameCells(scrna_object, new.names = paste0(project_name, '#', colnames(scrna_object)))

    # QC metrics — compute mitochondrial and ribosomal percentages
    scrna_object[['pct_mt']]   <- PercentageFeatureSet(scrna_object, pattern = '^MT-')
    scrna_object[['pct_ribo']] <- PercentageFeatureSet(scrna_object, pattern = '^RP[SL]')

    # Set ArchR genome and threads
    addArchRGenome('hg38')
    addArchRThreads(threads = 1)

    # Create ArchR project from CellRanger ARC fragments file
    fragments_file <- file.path(cellranger_outs, 'atac_fragments.tsv.gz')
    arrow_files <- createArrowFiles(
        inputFiles = fragments_file,
        sampleNames = project_name,
        minTSS = 4,
        minFrags = 1000,
        addTileMat = TRUE,
        TileMatParams = list(tileSize = 500, binarize = FALSE)
    )

    # Create ArchR project (copies Arrow files to project directory)
    scatac_object <- ArchRProject(
        ArrowFiles = arrow_files,
        outputDirectory = outdir,
        copyArrows = TRUE
    )

    # Save ArchR project
    saveArchRProject(ArchRProj = scatac_object, outputDirectory = outdir, load = FALSE)

    # Save Seurat object
    saveRDS(scrna_object, outfile)

}

#######################################################
#######################################################
########## S3. QC plots
#######################################################
#######################################################

#############################################
########## 1. Generate per-sample QC plots and metrics table
#############################################

qc_plots <- function(infile, outfile) {

    require(Seurat)

    # infile is the preprocessed Seurat RDS: s02-preprocessed.dir/<sample>/<sample>-preprocessed.rds
    sample_name <- basename(dirname(infile))
    outdir      <- dirname(outfile)
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

    # Cellranger outs path — parallel to the preprocessed dir
    cellranger_outs <- glue(
        '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/s01-cellranger_arc.dir/',
        '{sample_name}/{sample_name}/{sample_name}/outs'
    )

    #############################################
    # Build RNA QC metrics from Seurat object
    #############################################

    # Load preprocessed Seurat object
    seurat_object <- readRDS(infile)

    # Extract RNA QC metrics from Seurat metadata
    rna_qc_dataframe <- seurat_object@meta.data %>%
        tibble::rownames_to_column('barcode') %>%
        dplyr::rename(
            nCount_RNA   = nCount_RNA,
            nFeature_RNA = nFeature_RNA
        ) %>%
        dplyr::select(barcode, nCount_RNA, nFeature_RNA, pct_mt, pct_ribo)

    # Strip the sample# prefix ArchR adds so barcodes match CellRanger format
    rna_qc_dataframe <- rna_qc_dataframe %>%
        dplyr::mutate(barcode = sub(glue('^{sample_name}#'), '', barcode))

    #############################################
    # Join ATAC metrics from per_barcode_metrics
    #############################################

    # Read CellRanger per-barcode metrics (already computed by CellRanger)
    per_barcode_dataframe <- data.table::fread(
        file.path(cellranger_outs, 'per_barcode_metrics.csv'), sep = ','
    ) %>%
        dplyr::filter(is_cell == 1) %>%
        dplyr::select(barcode, atac_fragments, atac_TSS_fragments,
                      atac_peak_region_fragments, atac_mitochondrial_reads)

    # Join RNA and ATAC metrics
    qc_dataframe <- rna_qc_dataframe %>%
        dplyr::left_join(per_barcode_dataframe, by = 'barcode') %>%
        dplyr::mutate(
            atac_frac_in_peak = atac_peak_region_fragments / pmax(atac_fragments, 1),
            atac_frac_mito    = atac_mitochondrial_reads   / pmax(atac_fragments, 1)
        )

    # Write metrics table
    data.table::fwrite(qc_dataframe, outfile, sep = '\t')

    #############################################
    # RNA plots
    #############################################

    # UMI count vs genes detected, coloured by mt%
    p_rna_scatter <- ggplot(qc_dataframe, aes(x = nCount_RNA, y = nFeature_RNA, colour = pct_mt)) +
        geom_point(alpha = 0.3, size = 0.5) +
        scale_x_log10() + scale_y_log10() +
        scale_colour_viridis_c(option = 'magma', name = '% MT') +
        labs(title = glue('{sample_name} — RNA: UMI vs genes (colour = % MT)'),
             x = 'log10(UMI count)', y = 'log10(genes detected)') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_rna_umi_vs_genes.png')),
           p_rna_scatter, width = 7, height = 5, dpi = 200)

    # UMI count histogram
    p_rna_umi_hist <- ggplot(qc_dataframe, aes(x = nCount_RNA)) +
        geom_histogram(bins = 80, fill = 'steelblue', colour = 'black', linewidth = 0.1) +
        scale_x_log10() +
        labs(title = glue('{sample_name} — RNA: UMI count distribution'),
             x = 'log10(UMI count)', y = 'Cells') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_rna_umi_hist.png')),
           p_rna_umi_hist, width = 7, height = 4, dpi = 200)

    # Gene count histogram
    p_rna_gene_hist <- ggplot(qc_dataframe, aes(x = nFeature_RNA)) +
        geom_histogram(bins = 80, fill = 'steelblue', colour = 'black', linewidth = 0.1) +
        scale_x_log10() +
        labs(title = glue('{sample_name} — RNA: genes detected distribution'),
             x = 'log10(genes detected)', y = 'Cells') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_rna_genes_hist.png')),
           p_rna_gene_hist, width = 7, height = 4, dpi = 200)

    # Mitochondrial % histogram
    p_mt_hist <- ggplot(qc_dataframe, aes(x = pct_mt)) +
        geom_histogram(bins = 80, fill = 'firebrick', colour = 'black', linewidth = 0.1) +
        labs(title = glue('{sample_name} — RNA: % mitochondrial distribution'),
             x = '% Mitochondrial reads', y = 'Cells') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_rna_pct_mt_hist.png')),
           p_mt_hist, width = 7, height = 4, dpi = 200)

    # UMI count vs mt%
    p_umi_mt <- ggplot(qc_dataframe, aes(x = nCount_RNA, y = pct_mt)) +
        geom_point(alpha = 0.3, size = 0.5, colour = 'firebrick') +
        scale_x_log10() +
        labs(title = glue('{sample_name} — RNA: UMI count vs % mitochondrial'),
             x = 'log10(UMI count)', y = '% Mitochondrial') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_rna_umi_vs_mt.png')),
           p_umi_mt, width = 7, height = 5, dpi = 200)

    # Ribosomal % histogram
    p_ribo_hist <- ggplot(qc_dataframe, aes(x = pct_ribo)) +
        geom_histogram(bins = 80, fill = 'darkgreen', colour = 'black', linewidth = 0.1) +
        labs(title = glue('{sample_name} — RNA: % ribosomal distribution'),
             x = '% Ribosomal reads', y = 'Cells') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_rna_pct_ribo_hist.png')),
           p_ribo_hist, width = 7, height = 4, dpi = 200)

    #############################################
    # ATAC plots
    #############################################

    # ATAC fragment count histogram
    p_atac_frag_hist <- ggplot(qc_dataframe %>% dplyr::filter(atac_fragments > 0),
                               aes(x = atac_fragments)) +
        geom_histogram(bins = 80, fill = 'darkorange', colour = 'black', linewidth = 0.1) +
        scale_x_log10() +
        labs(title = glue('{sample_name} — ATAC: fragment count distribution'),
             x = 'log10(ATAC fragments)', y = 'Cells') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_atac_frags_hist.png')),
           p_atac_frag_hist, width = 7, height = 4, dpi = 200)

    # Fraction in peaks histogram
    p_fip_hist <- ggplot(qc_dataframe, aes(x = atac_frac_in_peak)) +
        geom_histogram(bins = 80, fill = 'darkorange', colour = 'black', linewidth = 0.1) +
        labs(title = glue('{sample_name} — ATAC: fraction of fragments in peaks'),
             x = 'Fraction in peaks', y = 'Cells') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_atac_frac_in_peaks_hist.png')),
           p_fip_hist, width = 7, height = 4, dpi = 200)

    # ATAC mitochondrial fraction histogram
    p_atac_mito_hist <- ggplot(qc_dataframe, aes(x = atac_frac_mito)) +
        geom_histogram(bins = 80, fill = 'darkorange', colour = 'black', linewidth = 0.1) +
        labs(title = glue('{sample_name} — ATAC: fraction of mitochondrial fragments'),
             x = 'Fraction mitochondrial', y = 'Cells') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_atac_frac_mito_hist.png')),
           p_atac_mito_hist, width = 7, height = 4, dpi = 200)

    # ATAC fragments vs fraction in peaks (scatter)
    p_atac_scatter <- ggplot(qc_dataframe %>% dplyr::filter(atac_fragments > 0),
                             aes(x = atac_fragments, y = atac_frac_in_peak)) +
        geom_point(alpha = 0.3, size = 0.5, colour = 'darkorange') +
        scale_x_log10() +
        labs(title = glue('{sample_name} — ATAC: fragments vs fraction in peaks'),
             x = 'log10(ATAC fragments)', y = 'Fraction in peaks') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_atac_frags_vs_fip.png')),
           p_atac_scatter, width = 7, height = 5, dpi = 200)

    #############################################
    # Joint RNA + ATAC scatter
    #############################################

    # RNA UMI vs ATAC fragments, coloured by mt%
    p_joint <- ggplot(qc_dataframe %>% dplyr::filter(atac_fragments > 0),
                      aes(x = nCount_RNA, y = atac_fragments, colour = pct_mt)) +
        geom_point(alpha = 0.3, size = 0.5) +
        scale_x_log10() + scale_y_log10() +
        scale_colour_viridis_c(option = 'magma', name = '% MT') +
        labs(title = glue('{sample_name} — RNA UMI vs ATAC fragments (colour = % MT)'),
             x = 'log10(UMI count)', y = 'log10(ATAC fragments)') +
        theme_bw()
    ggsave(file.path(outdir, glue('{sample_name}-qc_joint_rna_vs_atac.png')),
           p_joint, width = 7, height = 5, dpi = 200)

}

#######################################################
#######################################################
########## S4. Filter cells
#######################################################
#######################################################

#############################################
########## 1. Apply QC thresholds to Seurat and ArchR objects
#############################################

filter_cells <- function(infiles, outfile) {

    # Library
    require(Seurat)
    require(ArchR)

    # Sort infiles by extension
    rds_file  <- infiles[grepl('\\.rds$',  infiles)]
    tsv_file  <- infiles[grepl('\\.tsv$',  infiles)]
    json_file <- infiles[grepl('\\.json$', infiles)]

    sample_name  <- basename(dirname(rds_file))
    outdir       <- dirname(outfile)
    archr_indir  <- dirname(rds_file)
    archr_outdir <- file.path(outdir, glue('{sample_name}-archr'))
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

    # Load per-sample thresholds from JSON
    thresholds <- jsonlite::fromJSON(json_file)[[sample_name]]

    #############################################
    # Filter Seurat object
    #############################################

    # Load preprocessed Seurat object
    seurat_object <- readRDS(rds_file)

    # Compute mt% if not already present
    if (!'pct_mt' %in% colnames(seurat_object@meta.data)) {
        seurat_object[['pct_mt']] <- PercentageFeatureSet(seurat_object, pattern = '^MT-')
    }

    # Apply RNA filters
    rna_pass <- with(seurat_object@meta.data,
        nCount_RNA   >= thresholds$rna$min_nCount_RNA   &
        nCount_RNA   <= thresholds$rna$max_nCount_RNA   &
        nFeature_RNA >= thresholds$rna$min_nFeature_RNA &
        nFeature_RNA <= thresholds$rna$max_nFeature_RNA &
        pct_mt       <= thresholds$rna$max_pct_mt
    )
    seurat_filtered <- seurat_object[, rna_pass]

    #############################################
    # Filter ArchR project
    #############################################

    # Load ArchR project
    scatac_object <- loadArchRProject(path = archr_indir, showLogo = FALSE)

    # Read pre-computed ATAC metrics from the QC TSV (atac_frac_in_peak computed
    # from CellRanger per_barcode_metrics — ReadsInPeaks is not yet in ArchR at this stage)
    qc_metrics_dataframe <- data.table::fread(tsv_file, sep = '\t')

    # ArchR cell names are sample#barcode; strip prefix to match QC TSV barcodes
    atac_cell_dataframe <- data.frame(
        cell_name = scatac_object$cellNames,
        barcode   = sub(glue('^{sample_name}#'), '', scatac_object$cellNames),
        nFrags    = scatac_object$nFrags,
        stringsAsFactors = FALSE
    ) %>%
        dplyr::left_join(
            qc_metrics_dataframe %>% dplyr::select(barcode, atac_frac_in_peak),
            by = 'barcode'
        )

    # Apply ATAC filters using nFrags from ArchR and atac_frac_in_peak from QC TSV
    atac_pass <- atac_cell_dataframe %>%
        dplyr::filter(
            nFrags           >= thresholds$atac$min_atac_fragments,
            nFrags           <= thresholds$atac$max_atac_fragments,
            atac_frac_in_peak >= thresholds$atac$min_atac_frac_in_peak
        ) %>%
        dplyr::pull(cell_name)


    #############################################
    # Subset both objects to shared set of passing cells
    #############################################

    # Also restrict to cells retained in the RNA filter
    rna_cells    <- colnames(seurat_filtered)
    shared_cells <- intersect(atac_pass, rna_cells)

    # Subset to joint cell set
    scatac_filtered <- scatac_object[scatac_object$cellNames %in% shared_cells, ]
    seurat_filtered <- seurat_filtered[, colnames(seurat_filtered) %in% shared_cells]

    # Add dummy cell type to both objects
    seurat_filtered$celltype <- "all_cells"
    scatac_filtered$celltype <- "all_cells"

    #############################################
    # Save filtered objects
    #############################################

    # Save Seurat
    saveRDS(seurat_filtered, outfile)

    # Save filtered ArchR project
    saveArchRProject(ArchRProj = scatac_filtered, outputDirectory = archr_outdir, load = FALSE)

}

#############################################
########## . 
#############################################

prepare_data <- function(infiles, outfile) {

    # Library
    require(Seurat)
    require(ArchR)

    # Parameters
    sample_name  <- basename(dirname(infiles[1]))
    outdir       <- dirname(outfile)

    #############################################
    # Seurat - just normalization and HVG selection (for SCARlink)
    #############################################

    # Load seurat
    seurat_object <- readRDS(infiles[1])

    # Normalize counts
    seurat_object <- NormalizeData(seurat_object, normalization.method = 'LogNormalize', scale.factor = 1e4)

    # Find highly variable features
    seurat_object <- FindVariableFeatures(seurat_object, selection.method = 'vst', nfeatures = 10000)
    
    # Save
    saveRDS(seurat_object, outfile)

    #############################################
    # Seurat - extend to scaling, PCA, clustering, UMAP (for separate analysis)
    #############################################

    # Find highly variable features
    seurat_object <- FindVariableFeatures(seurat_object, selection.method = 'vst', nfeatures = 3000)

    # Scale data across all variable features
    seurat_object <- ScaleData(seurat_object, features = VariableFeatures(seurat_object))

    # PCA
    seurat_object <- RunPCA(seurat_object, features = VariableFeatures(seurat_object), npcs = 50)

    # Nearest-neighbour graph on PCA embeddings
    seurat_object <- FindNeighbors(seurat_object, dims = 1:30)

    # Leiden/Louvain clustering
    seurat_object <- FindClusters(seurat_object, resolution = 0.5)

    # UMAP embedding
    seurat_object <- RunUMAP(seurat_object, dims = 1:30)

    # Cell cycle phases
    s_genes <- cc.genes$s.genes
    g2m_genes <- cc.genes$g2m.genes
    seurat_object <- CellCycleScoring(seurat_object, s.features = s_genes, g2m.features = g2m_genes)

    # Save processed Seurat object (separate from the SCARlink-normalised one)
    seurat_processed_outfile <- gsub('for_scarlink.rds', 'standard_analysis.rds', outfile)
    saveRDS(seurat_object, seurat_processed_outfile)

    # Create plots subdirectory
    plots_dir <- file.path(outdir, 'plots')
    dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

    # UMAP colored by Seurat clusters
    p_umap_clusters <- DimPlot(seurat_object, reduction = 'umap', group.by = 'seurat_clusters') +
        labs(title = glue('{sample_name} — RNA: UMAP coloured by Seurat clusters')) +
        theme_classic()
    ggsave(file.path(plots_dir, glue('{sample_name}-umap_clusters.png')), p_umap_clusters, width = 7, height = 5, dpi = 200)

    # UMAP colored by cell cycle phase
    p_umap_cellcycle <- DimPlot(seurat_object, reduction = 'umap', group.by = 'Phase') +
        labs(title = glue('{sample_name} — RNA: UMAP coloured by cell cycle phase')) +
        theme_classic()
    ggsave(file.path(plots_dir, glue('{sample_name}-umap_cellcycle.png')), p_umap_cellcycle, width = 7, height = 5, dpi = 200)

    # Feature plots for marker genes
    marker_genes <- c('POU5F1', 'NANOG', 'SOX2', 'CXCR4', 'SOX17', 'FOXA2', 'EOMES')
    lapply(marker_genes, function(gene) {
        if (gene %in% rownames(seurat_object)) {
            p_marker <- FeaturePlot(seurat_object, features = gene, reduction = 'umap') +
                labs(title = glue('{sample_name} — RNA: UMAP coloured by {gene} expression')) +
                theme_classic()
            ggsave(file.path(plots_dir, glue('{sample_name}-umap_{gene}.png')), p_marker, width = 7, height = 5, dpi = 200)
        }
    })
    
    #############################################
    # ArchR - add LSI and UMAP embeddings (for SCARlink)
    #############################################

    # Load ArchR project
    scatac_object <- loadArchRProject(path = infiles[2], showLogo = FALSE)

    # Add iterative LSI dimensionality reduction on the tile matrix (required by SCARlink)
    scatac_object <- addIterativeLSI(
        ArchRProj = scatac_object,
        useMatrix = "TileMatrix",
        name = "IterativeLSI",
        iterations = 3,
        clusterParams = list(
            resolution = c(0.2),
            sampleCells = 10000,
            n.start = 10
        ),
        varFeatures = 25000,
        dimsToUse = 1:30
    )

    # Add UMAP embedding (required by SCARlink)
    scatac_object <- addUMAP(
        ArchRProj = scatac_object,
        reducedDims = "IterativeLSI",
        name = "UMAP",
        nNeighbors = 30,
        minDist = 0.5,
        metric = "cosine"
    )

    # Make a simple plot
    p_umap <- plotEmbedding(scatac_object, colorBy = 'cellColData', name = 'nFrags') +
        labs(title = glue('{sample_name} — ATAC: UMAP coloured by nFrags')) +
        theme_classic()
    ggsave(file.path(outdir, glue('{sample_name}-qc_atac_umap_nFrags.png')), p_umap, width = 7, height = 5, dpi = 200)
    
    # Save filtered ArchR project
    archr_outdir <- file.path(outdir, glue('{sample_name}-archr'))
    saveArchRProject(ArchRProj = scatac_object, outputDirectory = archr_outdir, load = FALSE)

}

#######################################################
#######################################################
########## S3b. Seurat standard analysis
#######################################################
#######################################################

#############################################
########## 1. Process Seurat object
#############################################

process_seurat <- function(infile, outfile) {

    require(Seurat)

    sample_name <- basename(dirname(infile))
    outdir      <- dirname(outfile)
    plots_dir   <- file.path(outdir, 'plots')
    dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

    # Load filtered Seurat object
    seurat_object <- readRDS(infile)

    # Normalize, find HVGs, scale, PCA
    seurat_object <- NormalizeData(seurat_object, normalization.method = 'LogNormalize', scale.factor = 1e4) %>%
        FindVariableFeatures(selection.method = 'vst', nfeatures = 3000) %>%
        ScaleData(features = VariableFeatures(.)) %>%
        RunPCA(features = VariableFeatures(.), npcs = 50)

    # Nearest-neighbour graph, clustering, UMAP
    seurat_object <- FindNeighbors(seurat_object, dims = 1:30) %>%
        FindClusters(resolution = 0.5) %>%
        RunUMAP(dims = 1:30)

    # Cell cycle scoring
    seurat_object <- CellCycleScoring(seurat_object, s.features = cc.genes$s.genes, g2m.features = cc.genes$g2m.genes)

    # Save processed Seurat object
    saveRDS(seurat_object, outfile)

    # Extract UMAP embedding + metadata for plotting
    umap_dataframe <- as.data.frame(Embeddings(seurat_object, 'umap')) %>%
        tibble::rownames_to_column('cell') %>%
        dplyr::left_join(
            seurat_object@meta.data %>% tibble::rownames_to_column('cell'),
            by = 'cell'
        )

    # Helper to make a UMAP plot
    plot_umap <- function(colour_var, colour_label, is_continuous = TRUE) {
        p <- ggplot(umap_dataframe, aes(x = umap_1, y = umap_2, colour = .data[[colour_var]])) +
            geom_point(alpha = 0.4, size = 0.4) +
            labs(title = glue('{sample_name} — UMAP: {colour_label}'), colour = colour_label) +
            theme_classic() +
            theme(legend.key.size = unit(0.4, 'cm'))
        if (is_continuous) {
            p <- p + scale_colour_viridis_c(option = 'magma')
        }
        ggsave(file.path(plots_dir, glue('{sample_name}-umap_{colour_var}.png')), p, width = 7, height = 5, dpi = 200)
    }

    # UMAP plots
    plot_umap('seurat_clusters',  'Seurat clusters',    is_continuous = FALSE)
    plot_umap('Phase',            'Cell cycle phase',   is_continuous = FALSE)
    plot_umap('nCount_RNA',       'nCount RNA',         is_continuous = TRUE)
    plot_umap('nFeature_RNA',     'nFeature RNA',       is_continuous = TRUE)
    plot_umap('pct_mt',           '% mitochondrial',    is_continuous = TRUE)
    plot_umap('S.Score',          'S score',            is_continuous = TRUE)
    plot_umap('G2M.Score',        'G2M score',          is_continuous = TRUE)

}

#######################################################
#######################################################
########## S4. SCENT
#######################################################
#######################################################

#############################################
########## 1. Prepare data
#############################################

prepare_scent_data <- function(infile, outfile) {

    # Library
    suppressPackageStartupMessages(require(Seurat))
    suppressPackageStartupMessages(require(ArchR))
    sessionInfo()

    # Paths
    cellranger_outs <- file.path(infile, 'outs')
    project_name <- basename(infile)
    outdir <- dirname(outfile)

    # Setwd to output directory (ArchR creates relative paths to Arrow files)
    setwd(outdir)

    ##########################################
    # Seurat
    ##########################################
    # Read filtered feature-barcode matrix from CellRanger ARC output
    scrna_dataframe_h5 <- file.path(cellranger_outs, 'filtered_feature_bc_matrix.h5')
    scrna_counts <- Read10X_h5(scrna_dataframe_h5)$`Gene Expression`
    scrna_object <- CreateSeuratObject(counts = scrna_counts, project = project_name)

    # Rename cells so they match ArchR format (sample#barcode-1)
    scrna_object <- RenameCells(scrna_object, new.names = paste0(project_name, '#', colnames(scrna_object)))

    # QC metrics — compute mitochondrial and ribosomal percentages
    scrna_object[['pct_mt']]   <- PercentageFeatureSet(scrna_object, pattern = '^MT-')
    scrna_object[['pct_ribo']] <- PercentageFeatureSet(scrna_object, pattern = '^RP[SL]')

    # Save Seurat object
    saveRDS(scrna_object, outfile)

    ##########################################
    # ArchR
    ##########################################
    # Set ArchR genome and threads
    addArchRGenome('hg38')
    addArchRThreads(threads = 1)

    # Create ArchR project from CellRanger ARC fragments file
    fragments_file <- file.path(cellranger_outs, 'atac_fragments.tsv.gz')
    arrow_files <- createArrowFiles(
        inputFiles = fragments_file,
        sampleNames = project_name,
        minTSS = 4,
        minFrags = 1000,
        addTileMat = FALSE
    )

    # outdir <- '/home/torred1/pipelines/tf-perturbseq/data/test'
    # Create ArchR project (copies Arrow files to project directory)
    scatac_object <- ArchRProject(
        ArrowFiles = arrow_files,
        outputDirectory = outdir,
        copyArrows = TRUE
    )
    
    # Load cellranger-arc peak set
    peaks_file <- file.path(cellranger_outs, 'atac_peaks.bed')
    peak_set <- rtracklayer::import(peaks_file, format = 'BED')
    genome(peak_set) <- 'hg38'
    canonical_chrs <- paste0('chr', c(1:22, 'X', 'Y'))
    peak_set <- peak_set[seqnames(peak_set) %in% canonical_chrs]
    seqlevels(peak_set) <- canonical_chrs

    # Add peak matrix from the cellranger-arc peak set
    scatac_object <- addPeakSet(scatac_object, peakSet = peak_set, force = TRUE)
    scatac_object <- addPeakMatrix(scatac_object, binarize = FALSE)

    # Save ArchR project
    saveArchRProject(ArchRProj = scatac_object, outputDirectory = outdir, load = FALSE)

    #####################################
    # QC plots
    #####################################

    # Create QC subdirectory
    qc_dir <- file.path(outdir, 'qc')
    dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

    # Extract metadata for plotting
    metadata_df <- scrna_object@meta.data %>%
        tibble::rownames_to_column('barcode')

    # Save RNA metadata as TSV
    write.table(metadata_df, 
                file = file.path(qc_dir, glue('{project_name}-rna_metadata.tsv')),
                sep = '\t', quote = FALSE, row.names = FALSE)

    # Plot 1. RNA: nCount vs nFeature scatter
    p1 <- ggplot(metadata_df, aes(x = nCount_RNA, y = nFeature_RNA)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'steelblue') +
        scale_x_log10() +
        scale_y_log10() +
        labs(title = glue('{project_name} — RNA: UMI counts vs genes detected'),
             x = 'nCount_RNA (UMIs)', y = 'nFeature_RNA (genes)') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{project_name}-qc_rna_counts_vs_features.png')),
           p1, width = 7, height = 5, dpi = 200)

    # Plot 2. RNA: nCount distribution
    p2 <- ggplot(metadata_df, aes(x = nCount_RNA)) +
        geom_histogram(bins = 50, fill = 'steelblue', color = 'black', linewidth = 0.2) +
        scale_x_log10() +
        labs(title = glue('{project_name} — RNA: UMI count distribution'),
             x = 'nCount_RNA (log10)', y = 'Cells') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{project_name}-qc_rna_ncount_hist.png')),
           p2, width = 7, height = 5, dpi = 200)

    # Plot 3. RNA: percent mitochondrial
    p3 <- ggplot(metadata_df, aes(x = nCount_RNA, y = pct_mt)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'firebrick') +
        scale_x_log10() +
        labs(title = glue('{project_name} — RNA: percent mitochondrial vs UMI'),
             x = 'nCount_RNA (log10)', y = '% Mitochondrial') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{project_name}-qc_rna_percent_mt.png')),
           p3, width = 7, height = 5, dpi = 200)

    # Plot 4. RNA: percent ribosomal
    p4 <- ggplot(metadata_df, aes(x = nCount_RNA, y = pct_ribo)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'darkgreen') +
        scale_x_log10() +
        labs(title = glue('{project_name} — RNA: percent ribosomal vs UMI'),
             x = 'nCount_RNA (log10)', y = '% Ribosomal') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{project_name}-qc_rna_percent_ribo.png')),
           p4, width = 7, height = 5, dpi = 200)

    # ArchR QC plots
    # Extract ArchR metadata for plotting
    archr_metadata <- scatac_object@cellColData %>%
        as.data.frame() %>%
        tibble::rownames_to_column('barcode')

    # Save ArchR metadata as TSV
    write.table(archr_metadata,
                file = file.path(qc_dir, glue('{project_name}-atac_metadata.tsv')),
                sep = '\t', quote = FALSE, row.names = FALSE)

    # Plot 5. ATAC: nCount distribution
    p5 <- ggplot(archr_metadata, aes(x = nFrags)) +
        geom_histogram(bins = 50, fill = 'coral', color = 'black', linewidth = 0.2) +
        scale_x_log10() +
        labs(title = glue('{project_name} — ATAC: Fragment count distribution'),
             x = 'nFrags (log10)', y = 'Cells') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{project_name}-qc_atac_nfrag_hist.png')),
           p5, width = 7, height = 5, dpi = 200)

    # Plot 6. ATAC: TSS enrichment
    p6 <- ggplot(archr_metadata, aes(x = TSSEnrichment)) +
        geom_histogram(bins = 50, fill = 'purple', color = 'black', linewidth = 0.2) +
        labs(title = glue('{project_name} — ATAC: TSS enrichment distribution'),
             x = 'TSS Enrichment', y = 'Cells') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{project_name}-qc_atac_tss_hist.png')),
           p6, width = 7, height = 5, dpi = 200)

    # Plot 7. ATAC: nFrags vs TSS enrichment
    p7 <- ggplot(archr_metadata, aes(x = nFrags, y = TSSEnrichment)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'purple') +
        scale_x_log10() +
        labs(title = glue('{project_name} — ATAC: Fragment count vs TSS enrichment'),
             x = 'nFrags (log10)', y = 'TSS Enrichment') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{project_name}-qc_atac_frags_vs_tss.png')),
           p7, width = 7, height = 5, dpi = 200)

}



#############################################
########## 2. Filter cells based on QC thresholds
#############################################

filter_scent_cells <- function(infiles, outfile) {

    # example_infiles <- c('/home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir3/1-load_data/ESC/ESC-preprocessed.rds', '/home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir3/1-load_data/ESC/qc/ESC-rna_metadata.tsv', '/home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir3/1-load_data/ESC/qc/ESC-atac_metadata.tsv', 'pipeline/qc_thresholds.json')

    # Library
    require(Seurat)
    require(ArchR)

    # Sort infiles by pattern
    rds_file           <- infiles[grepl('\\.rds$',               infiles)]
    rna_metadata_file  <- infiles[grepl('rna_metadata\\.tsv$',  infiles)]
    atac_metadata_file <- infiles[grepl('atac_metadata\\.tsv$', infiles)]
    json_file          <- infiles[grepl('\\.json$',              infiles)]

    sample_name  <- basename(dirname(rds_file))
    outdir       <- dirname(outfile)
    archr_indir  <- dirname(rds_file)
    archr_outdir <- file.path(outdir, glue('{sample_name}-archr'))
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

    # Load per-sample thresholds from JSON
    thresholds <- jsonlite::fromJSON(json_file)[[sample_name]]

    #############################################
    # Filter RNA cells
    #############################################

    # Read RNA metadata
    rna_metadata_dataframe <- data.table::fread(rna_metadata_file, sep = '\t')

    # Apply RNA filters
    rna_pass <- rna_metadata_dataframe %>%
        dplyr::filter(
            nCount_RNA   >= thresholds$rna$min_nCount_RNA,
            nCount_RNA   <= thresholds$rna$max_nCount_RNA,
            nFeature_RNA >= thresholds$rna$min_nFeature_RNA,
            nFeature_RNA <= thresholds$rna$max_nFeature_RNA,
            pct_mt       <= thresholds$rna$max_pct_mt
        ) %>%
        dplyr::pull(barcode)

    #############################################
    # Filter ATAC cells
    #############################################

    # Read ATAC metadata (ArchR cellColData — contains nFrags and TSSEnrichment)
    atac_metadata_dataframe <- data.table::fread(atac_metadata_file, sep = '\t')

    # Apply ATAC filters using nFrags from ArchR metadata
    atac_pass <- atac_metadata_dataframe %>%
        dplyr::filter(
            nFrags >= thresholds$atac$min_atac_fragments,
            nFrags <= thresholds$atac$max_atac_fragments
        ) %>%
        dplyr::pull(barcode)

    #############################################
    # Subset both objects to shared set of passing cells
    #############################################

    # Intersect RNA and ATAC passing cells
    shared_cells <- intersect(rna_pass, atac_pass)

    #############################################
    # QC plots — filtered cells
    #############################################

    # Create QC subdirectory
    qc_dir <- file.path(outdir, 'qc')
    dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

    # Subset metadata to passing cells for plotting
    rna_filtered_dataframe  <- rna_metadata_dataframe  %>% dplyr::filter(barcode %in% shared_cells)
    atac_filtered_dataframe <- atac_metadata_dataframe %>% dplyr::filter(barcode %in% shared_cells)

    # Plot 1. RNA: nCount vs nFeature scatter
    p1 <- ggplot(rna_filtered_dataframe, aes(x = nCount_RNA, y = nFeature_RNA)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'steelblue') +
        scale_x_log10() +
        scale_y_log10() +
        labs(title = glue('{sample_name} — RNA: UMI counts vs genes detected (filtered)'),
             x = 'nCount_RNA (UMIs)', y = 'nFeature_RNA (genes)') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{sample_name}-filtered_rna_counts_vs_features.png')),
           p1, width = 7, height = 5, dpi = 200)

    # Plot 2. RNA: nCount distribution
    p2 <- ggplot(rna_filtered_dataframe, aes(x = nCount_RNA)) +
        geom_histogram(bins = 50, fill = 'steelblue', color = 'black', linewidth = 0.2) +
        scale_x_log10() +
        labs(title = glue('{sample_name} — RNA: UMI count distribution (filtered)'),
             x = 'nCount_RNA (log10)', y = 'Cells') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{sample_name}-filtered_rna_ncount_hist.png')),
           p2, width = 7, height = 5, dpi = 200)

    # Plot 3. RNA: percent mitochondrial
    p3 <- ggplot(rna_filtered_dataframe, aes(x = nCount_RNA, y = pct_mt)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'firebrick') +
        scale_x_log10() +
        labs(title = glue('{sample_name} — RNA: percent mitochondrial vs UMI (filtered)'),
             x = 'nCount_RNA (log10)', y = '% Mitochondrial') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{sample_name}-filtered_rna_percent_mt.png')),
           p3, width = 7, height = 5, dpi = 200)

    # Plot 4. RNA: percent ribosomal
    p4 <- ggplot(rna_filtered_dataframe, aes(x = nCount_RNA, y = pct_ribo)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'darkgreen') +
        scale_x_log10() +
        labs(title = glue('{sample_name} — RNA: percent ribosomal vs UMI (filtered)'),
             x = 'nCount_RNA (log10)', y = '% Ribosomal') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{sample_name}-filtered_rna_percent_ribo.png')),
           p4, width = 7, height = 5, dpi = 200)

    # Plot 5. ATAC: nFrags distribution
    p5 <- ggplot(atac_filtered_dataframe, aes(x = nFrags)) +
        geom_histogram(bins = 50, fill = 'coral', color = 'black', linewidth = 0.2) +
        scale_x_log10() +
        labs(title = glue('{sample_name} — ATAC: Fragment count distribution (filtered)'),
             x = 'nFrags (log10)', y = 'Cells') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{sample_name}-filtered_atac_nfrag_hist.png')),
           p5, width = 7, height = 5, dpi = 200)

    # Plot 6. ATAC: TSS enrichment
    p6 <- ggplot(atac_filtered_dataframe, aes(x = TSSEnrichment)) +
        geom_histogram(bins = 50, fill = 'purple', color = 'black', linewidth = 0.2) +
        labs(title = glue('{sample_name} — ATAC: TSS enrichment distribution (filtered)'),
             x = 'TSS Enrichment', y = 'Cells') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{sample_name}-filtered_atac_tss_hist.png')),
           p6, width = 7, height = 5, dpi = 200)

    # Plot 7. ATAC: nFrags vs TSS enrichment
    p7 <- ggplot(atac_filtered_dataframe, aes(x = nFrags, y = TSSEnrichment)) +
        geom_point(alpha = 0.2, size = 0.5, color = 'purple') +
        scale_x_log10() +
        labs(title = glue('{sample_name} — ATAC: Fragment count vs TSS enrichment (filtered)'),
             x = 'nFrags (log10)', y = 'TSS Enrichment') +
        theme_classic()
    ggsave(file.path(qc_dir, glue('{sample_name}-filtered_atac_frags_vs_tss.png')),
           p7, width = 7, height = 5, dpi = 200)

    # Load and subset Seurat object
    seurat_object   <- readRDS(rds_file)
    seurat_filtered <- seurat_object[, colnames(seurat_object) %in% shared_cells]

    # Load and subset ArchR project
    scatac_object   <- loadArchRProject(path = archr_indir, showLogo = FALSE)
    scatac_filtered <- scatac_object[scatac_object$cellNames %in% shared_cells, ]

    #############################################
    # Save filtered objects
    #############################################

    # Save Seurat
    saveRDS(seurat_filtered, outfile)

    # Save filtered ArchR project
    saveArchRProject(ArchRProj = scatac_filtered, outputDirectory = archr_outdir, load = FALSE)

    #############################################
    # Export SCENT input matrices
    #############################################

    # Create matrices subdirectory
    matrices_dir <- file.path(outdir, 'matrices')
    dir.create(matrices_dir, recursive = TRUE, showWarnings = FALSE)

    # Extract RNA count matrix (genes x cells, dgCMatrix)
    rna_matrix <- GetAssayData(seurat_filtered, assay = 'RNA', slot = 'counts')
    saveRDS(rna_matrix, file.path(matrices_dir, glue('{sample_name}-rna_counts.rds')))

    # Extract ATAC peak matrix from ArchR (peaks x cells, dgCMatrix)
    peak_se     <- getMatrixFromProject(scatac_filtered, useMatrix = 'PeakMatrix')
    atac_matrix <- assay(peak_se, 'PeakMatrix')
    peak_ranges <- rowRanges(peak_se)
    rownames(atac_matrix) <- paste0(seqnames(peak_ranges), ':', start(peak_ranges), '-', end(peak_ranges))
    saveRDS(atac_matrix, file.path(matrices_dir, glue('{sample_name}-atac_peaks.rds')))

    # Build metadata dataframe with required 'cell' column for SCENT
    # Join Seurat metadata with ArchR cellColData
    atac_coldata_dataframe <- scatac_filtered@cellColData %>%
        as.data.frame() %>%
        tibble::rownames_to_column('cell') %>%
        dplyr::select(cell, nFrags, TSSEnrichment, ReadsInTSS, ReadsInPromoter, ReadsInBlacklist, PromoterRatio, NucleosomeRatio)
    meta_dataframe <- seurat_filtered@meta.data %>%
        tibble::rownames_to_column('cell') %>%
        dplyr::mutate(log_nCount_RNA = log1p(nCount_RNA)) %>%
        dplyr::left_join(atac_coldata_dataframe, by = 'cell') %>%
        dplyr::mutate(log_nFrags = log1p(nFrags))
    saveRDS(meta_dataframe, file.path(matrices_dir, glue('{sample_name}-meta.rds')))



}

#############################################
########## 3. Prepare gene-peak files for SCENT
#############################################

# infiles <- c('data/sc-multiome/s04-scent.dir/2-filtered/DED2/DED2-archr', 'data/sc-multiome/s04-scent.dir/2-filtered/DED2/seurat_processed/DED2-processed.rds', '/home/torred1/pipelines/esc-differentiation/data/s13-promoters.dir/Homo_sapiens.GRCh38.112-merged_promoters.tsv', '/home/torred1/pipelines/tf-perturbseq-model/data/s01-processed_data.dir/hicar/DE-hicar_ranges-distal.bed', '/data1/huangfud/torred1/genome-indices/human/hg38/Homo_sapiens.GRCh38.112-gene_names.tsv')

prepare_peak_gene_files <- function(infiles, outfile) {

    # Library
    require(ArchR)
    require(GenomicRanges)
    require(Seurat)

    #########################
    ##### Set parameters
    #########################
    min_cell_frac <- 0.05 # Sparsity threshold for peaks and genes
    tss_window <- 300000 # TSS window range for enhancer search
    # nr_hvgs <- 10000 # Number of HVGs to search

    #########################
    ##### Load data
    #########################
    # Load ArchR project (for peak locations and sparsity filtering)
    archr_object <- loadArchRProject(path = infiles[1], showLogo = FALSE)

    # Load Seurat object to get genes
    seurat_object <- readRDS(infiles[2])

    # Read gene ID-name dataframe
    gene_dataframe <- fread(infiles[5]) %>% select(gene_id, gene_name)

    #########################
    ##### Build shared TSS+loop object
    #########################

    # Read TSS positions
    tss_ranges <- fread(infiles[3]) %>% 
        left_join(gene_dataframe, by = 'gene_id') %>%
        mutate(gene_name=ifelse(is.na(gene_name) | gene_name == '', gene_id, gene_name)) %>%
        select(seqnames=promoter_seqnames, start=promoter_start, end=promoter_start, gene_name) %>%
        mutate(range_source='TSS') %>%
        makeGRangesFromDataFrame(keep.extra.columns=TRUE)

    # Build TSS lookup dataframe before flanking (gene_name → tss_coords), one row per gene
    tss_lookup_dataframe <- data.frame(
        gene_name    = tss_ranges$gene_name,
        tss_seqnames = as.character(seqnames(tss_ranges)),
        tss_position = start(tss_ranges),
        stringsAsFactors = FALSE
    ) %>%
        dplyr::mutate(tss_coords = paste0('chr', tss_seqnames, ':', tss_position)) %>%
        dplyr::select(gene_name, tss_coords, tss_position) %>%
        dplyr::distinct(gene_name, .keep_all = TRUE)

    # Store original TSS coordinate before flanking (flank moves start to TSS - window)
    tss_ranges$anchor_position <- start(tss_ranges)
    # tss_ranges$range_id        <- paste0('TSS_', tss_ranges$gene_name, '_', as.character(seqnames(tss_ranges)), ':', tss_ranges$anchor_position)

    # Extend TSS ranges ± tss_window, clamped to hg38 chromosome boundaries
    hg38_chrom_sizes <- GenomeInfoDb::getChromInfoFromUCSC('hg38') %>%
        dplyr::filter(grepl('^chr([0-9]+|X|Y)$', chrom)) %>%
        dplyr::mutate(chrom = sub('^chr', '', chrom))
    chrom_lengths <- setNames(hg38_chrom_sizes$size, hg38_chrom_sizes$chrom)
    tss_ranges    <- GenomicRanges::flank(tss_ranges, width = tss_window, both = TRUE, ignore.strand = TRUE)
    present_seqlevels <- intersect(seqlevels(tss_ranges), names(chrom_lengths))
    tss_ranges    <- GenomeInfoDb::keepSeqlevels(tss_ranges, present_seqlevels, pruning.mode = 'coarse')
    GenomeInfoDb::seqlengths(tss_ranges) <- chrom_lengths[seqlevels(tss_ranges)]
    tss_ranges    <- GenomicRanges::trim(tss_ranges)

    # Read HiCAR distal loops
    hicar_ranges <- fread(infiles[4]) %>% 
        mutate(gene_name=gsub('.*?_(.*?)_.*', '\\1', V4), range_source='HiCAR') %>%
        select(seqnames=V1, start=V2, end=V3, gene_name, range_source) %>%
        makeGRangesFromDataFrame(keep.extra.columns=TRUE)

    # Store anchor midpoint for distance calculation
    hicar_ranges$anchor_position <- as.integer((start(hicar_ranges) + end(hicar_ranges)) / 2)
    # hicar_ranges$range_id        <- paste0('HiCAR_', hicar_ranges$gene_name, '_', as.character(seqnames(hicar_ranges)), ':', start(hicar_ranges), '-', end(hicar_ranges))

    # Merge TSS and HiCAR ranges
    gene_ranges <- c(tss_ranges, hicar_ranges)

    #########################
    ##### Filter peaks and genes by sparsity
    #########################
    # Sparsity filter — keep peaks accessible in >= min_cell_frac of cells
    peak_se     <- getMatrixFromProject(archr_object, useMatrix = 'PeakMatrix')
    atac_matrix <- assay(peak_se, 'PeakMatrix')

    # Derive peak_ranges from the matrix SE to guarantee row order matches
    peak_ranges <- rowRanges(peak_se)
    seqlevels(peak_ranges) <- sub('^chr', '', seqlevels(peak_ranges))
    peak_frac   <- Matrix::rowMeans(atac_matrix > 0)
    peak_ranges <- peak_ranges[peak_frac >= min_cell_frac]

    # Get all genes above sparsity threshold
    rna_matrix   <- GetAssayData(seurat_object, layer = 'counts')
    gene_frac    <- Matrix::rowMeans(rna_matrix > 0)
    target_genes <- names(gene_frac[gene_frac >= min_cell_frac])

    # Subset gene ranges to target genes before findOverlaps
    gene_ranges <- gene_ranges[gene_ranges$gene_name %in% target_genes]

    #########################
    ##### Build gene-peak pair dataframe
    #########################
    # Find overlaps between peaks and gene ranges
    overlaps <- GenomicRanges::findOverlaps(
        query         = peak_ranges,
        subject       = gene_ranges,
        type          = 'any',
        select        = 'all',
        ignore.strand = TRUE
    ) %>% as.data.frame()

    # # Calculate distance from peak midpoint to TSS/anchor position
    # peak_midpoints <- start(peak_ranges)[overlaps$queryHits] + 
    #     (width(peak_ranges)[overlaps$queryHits] - 1) / 2
    # tss_positions <- gene_ranges$anchor_position[overlaps$subjectHits]
    # distances <- abs(peak_midpoints - tss_positions)

    # Build gene-peak pair dataframe with distances and coordinates
    gene_peak_dataframe <- overlaps %>%
        dplyr::transmute(
            gene                 = gene_ranges$gene_name[subjectHits],
            peak_seqnames        = paste0('chr', as.character(seqnames(peak_ranges)[queryHits])),
            peak_start           = start(peak_ranges)[queryHits],
            peak_end             = end(peak_ranges)[queryHits],
            peak                 = paste0(peak_seqnames, ':', peak_start, '-', peak_end),
            peak_midpoint        = as.integer((peak_start + peak_end) / 2),
            peak_midpoint_coords = paste0(peak_seqnames, ':', peak_midpoint),
            range_source         = gene_ranges$range_source[subjectHits]
        ) %>%
        dplyr::filter(!is.na(gene)) %>%
        dplyr::distinct() %>%
        dplyr::group_by(gene, peak) %>%
        dplyr::summarise(
            peak_midpoint        = dplyr::first(peak_midpoint),
            peak_midpoint_coords = dplyr::first(peak_midpoint_coords),
            range_source         = paste(sort(unique(range_source)), collapse = '+'),
            .groups              = 'drop'
        ) %>%
        dplyr::left_join(tss_lookup_dataframe, by = c('gene' = 'gene_name')) %>%
        dplyr::mutate(distance_bp = as.integer(abs(peak_midpoint - tss_position))) %>%
        dplyr::select(gene, peak, range_source, tss_coords, peak_midpoint_coords, distance_bp)
    
    # Write
    data.table::fwrite(gene_peak_dataframe, outfile, sep = '\t')

}

#############################################
########## 4. Create SCENT object
#############################################

create_scent_object <- function(infiles, outfile) {

    # Library
    require(SCENT)

    # Coerce nr_batches to integer (arrives as character string from additional_params)
    nr_batches <- as.integer(gsub('.*-(.*?)_batches.rds', '\\1', outfile))

    # Sort infiles by pattern
    matrix_files <- Sys.glob(glue('{infiles}/*'))
    rna_file       <- matrix_files[grepl('rna_counts\\.rds$', matrix_files)]
    atac_file      <- matrix_files[grepl('atac_peaks\\.rds$', matrix_files)]
    meta_file      <- matrix_files[grepl('meta\\.rds$',       matrix_files)]
    gene_peak_file <- infiles[2]    

    outdir <- dirname(outfile)
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

    # Read matrices and metadata
    rna_matrix     <- readRDS(rna_file)
    atac_matrix    <- readRDS(atac_file)
    meta_dataframe <- readRDS(meta_file)

    # Read gene-peak pairs
    gene_peak_dataframe <- data.table::fread(gene_peak_file, sep = '\t') %>%
        as.data.frame() %>%
        dplyr::select(gene, peak)# %>%
        # dplyr::filter(!grepl('MT-|RP[SL]', gene))

    # Shuffle the rows of the gene-peak file to ensure random distribution of pairs across batches (important if the file is sorted by gene or peak)
    set.seed(123) # For reproducibility
    gene_peak_dataframe <- gene_peak_dataframe[sample(nrow(gene_peak_dataframe)), ]

    # Ensure matrices are dgCMatrix
    rna_matrix  <- methods::as(rna_matrix,  'dgCMatrix')
    atac_matrix <- methods::as(atac_matrix, 'dgCMatrix')

    # Align cells across all three inputs
    shared_cells <- Reduce(intersect, list(
        colnames(rna_matrix),
        colnames(atac_matrix),
        meta_dataframe$cell
    ))
    rna_matrix     <- rna_matrix[,  shared_cells]
    atac_matrix    <- atac_matrix[, shared_cells]
    meta_dataframe <- meta_dataframe %>% dplyr::filter(cell %in% shared_cells)

    # Restrict gene-peak pairs to features present in the matrices
    gene_peak_dataframe <- gene_peak_dataframe %>%
        dplyr::filter(
            gene %in% rownames(rna_matrix),
            peak %in% rownames(atac_matrix)
        )

    # Set cell type
    meta_dataframe$selected_cell_type <- 'all_cells'

    # Create SCENT object
    scent_object <- CreateSCENTObj(
        rna       = rna_matrix,
        atac      = atac_matrix,
        meta.data = meta_dataframe,
        peak.info = gene_peak_dataframe,
        covariates = c('log_nCount_RNA'),
        celltypes = 'selected_cell_type'
    )

    # Split gene-peak pairs into batches
    nr_pairs       <- nrow(gene_peak_dataframe)
    actual_batches <- min(nr_batches, nr_pairs)
    batch_labels   <- rep(seq_len(actual_batches), each = ceiling(nr_pairs / actual_batches))[seq_len(nr_pairs)]
    gene_peak_dataframe$batch <- batch_labels
    scent_object@peak.info.list <- lapply(
        split(gene_peak_dataframe, gene_peak_dataframe$batch),
        function(batch_dataframe) {
            batch_dataframe %>% dplyr::select(gene, peak)
        }
    )
    # names(scent_object@peak.info.list) <- as.character(seq_len(actual_batches))
    names(scent_object@peak.info.list) <- as.character(seq_len(length(scent_object@peak.info.list)))

    # Write
    saveRDS(scent_object, outfile)

}

#############################################
########## 5. Run SCENT
#############################################

run_scent <- function(infile, outfile, batch_index) {

    # Library
    require(SCENT)

    # Sort infiles by pattern
    rds_file    <- infile
    batch_index <- as.integer(batch_index)
    message(glue::glue('Running SCENT batch {batch_index}...'))

    # Read SCENT object and set batch peak.info
    scent_object <- readRDS(rds_file)
    scent_object@peak.info <- scent_object@peak.info.list[[batch_index]]

    # Get number of cores
    nr_cores <- 6 #parallel::detectCores() - 1

    # Run SCENT
    nr_pairs <- nrow(scent_object@peak.info)
    message(glue::glue('Running SCENT batch {batch_index} with {nr_cores} cores ({nr_pairs} gene-peak pairs)...'))
    start_time <- Sys.time()
    scent_object <- SCENT_algorithm(
        scent_object,
        celltype = 'all_cells',
        ncores   = nr_cores,
        regr     = 'poisson'
    )
    runtime <- as.numeric(Sys.time() - start_time, units = 'secs')
    message(glue::glue('Batch {batch_index} completed in {round(runtime, 1)}s ({nrow(scent_object@SCENT.result)} pairs tested)'))

    # Write
    data.table::fwrite(scent_object@SCENT.result, outfile, sep = '\t')

}

# #############################################
# ########## 4. Run SCENT
# #############################################


# run_scent <- function(infiles, outfile) {

#     # infiles <- c(
#     #   'data/sc-multiome/s04-scent.dir/2-filtered/ESC/matrices/ESC-atac_peaks.rds',
#     #   'data/sc-multiome/s04-scent.dir/2-filtered/ESC/matrices/ESC-meta.rds',
#     #   'data/sc-multiome/s04-scent.dir/2-filtered/ESC/matrices/ESC-rna_counts.rds',
#     #   '/home/torred1/pipelines/tf-perturbseq/sc-multiome/data/sc-multiome/s04-scent.dir/3-gene_peak_files/gene_peak_file_test.tsv'
#     # )

#     # Library
#     require(SCENT)

#     # Sort infiles by pattern
#     rna_file       <- infiles[grepl('rna_counts\\.rds$',    infiles)]
#     atac_file      <- infiles[grepl('atac_peaks\\.rds$',    infiles)]
#     meta_file      <- infiles[grepl('meta\\.rds$',          infiles)]
#     gene_peak_file <- infiles[grepl('\\.tsv$',              infiles)]

#     sample_name <- sub('-rna_counts\\.rds$', '', basename(rna_file))
#     outdir      <- dirname(outfile)
#     # dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

#     # Read matrices and metadata
#     rna_matrix     <- readRDS(rna_file)
#     atac_matrix    <- readRDS(atac_file)
#     meta_dataframe <- readRDS(meta_file)

#     # Read gene-peak pairs
#     gene_peak_dataframe <- data.table::fread(gene_peak_file, sep = '\t') %>%
#         as.data.frame() %>%
#         dplyr::select(gene, peak) %>%
#         filter(!grepl('MT-|RP[SL]', gene))
#     # head(gene_peak_dataframe)

#     # Restrict gene-peak pairs to features present in the matrices
#     gene_peak_dataframe <- gene_peak_dataframe %>%
#         dplyr::filter(
#             gene %in% rownames(rna_matrix),
#             peak %in% rownames(atac_matrix)
#         )

#     # Ensure atac and rna matrices are dgCMatrix
#     rna_matrix  <- methods::as(rna_matrix,  'dgCMatrix')
#     atac_matrix <- methods::as(atac_matrix, 'dgCMatrix')

#     # Align cells across all three inputs
#     shared_cells <- Reduce(intersect, list(
#         colnames(rna_matrix),
#         colnames(atac_matrix),
#         meta_dataframe$cell
#     ))
#     rna_matrix     <- rna_matrix[,  shared_cells]
#     atac_matrix    <- atac_matrix[, shared_cells]
#     meta_dataframe <- meta_dataframe %>% dplyr::filter(cell %in% shared_cells)

#     # Set cell type to all
#     selected_cell_type <- 'all_cells'
#     meta_dataframe$selected_cell_type <- selected_cell_type

#     # Create SCENT object
#     scent_object <- CreateSCENTObj(
#         rna       = rna_matrix,
#         atac      = atac_matrix,
#         meta.data = meta_dataframe,
#         peak.info = gene_peak_dataframe,
#         celltypes  = 'selected_cell_type'
#     )
#         # covariates = c('log_nFrags', 'log_nCount_RNA', 'pct_mt'),

#     #  [1] "cell"             "orig.ident"       "nCount_RNA"       "nFeature_RNA"    
#     #  [5] "pct_mt"           "pct_ribo"         "log_nCount_RNA"   "nFrags"          
#     #  [9] "TSSEnrichment"    "ReadsInTSS"       "ReadsInPromoter"  "ReadsInBlacklist"
#     # [13] "PromoterRatio"    "NucleosomeRatio"  "log_nFrags"   
    
#     # Get cores
#     nr_cores <- parallel::detectCores() - 1
#     # Print
#     print(glue::glue('Running SCENT for {sample_name} with {nr_cores} cores...'))
#     print(glue::glue('  Cells: {ncol(rna_matrix)}'))
#     print(glue::glue('  Gene-peak pairs: {nrow(gene_peak_dataframe)}'))

#     # Run SCENT algorithm and record runtime
#     start_time <- Sys.time()
#     scent_object <- SCENT_algorithm(
#         scent_object,
#         celltype = selected_cell_type,
#         ncores = nr_cores,
#         regr = "poisson"
#     )
#     end_time <- Sys.time()
#     runtime <- end_time - start_time
#     print(glue::glue('SCENT completed in {format(runtime)}'))

#     # Write results
#     data.table::fwrite(scent_object@SCENT.result, outfile, sep = '\t')

# }

# # run_scent <- function(infiles, outfile) {

#     # Library
#     require(SCENT)

#     # Sort infiles by pattern
#     rna_file       <- infiles[grepl('rna_counts\\.rds$',    infiles)]
#     atac_file      <- infiles[grepl('atac_peaks\\.rds$',    infiles)]
#     meta_file      <- infiles[grepl('meta\\.rds$',          infiles)]
#     gene_peak_file <- infiles[grepl('\\.tsv$',              infiles)]

#     sample_name <- sub('-rna_counts\\.rds$', '', basename(rna_file))
#     outdir      <- dirname(outfile)

#     # Read matrices and metadata
#     rna_matrix     <- readRDS(rna_file)
#     atac_matrix    <- readRDS(atac_file)
#     meta_dataframe <- readRDS(meta_file)

#     # Read gene-peak pairs
#     gene_peak_dataframe <- data.table::fread(gene_peak_file, sep = '\t') %>%
#         as.data.frame() %>%
#         dplyr::select(gene, peak) %>%
#         dplyr::filter(!grepl('MT-|RP[SL]', gene))

#     # Restrict gene-peak pairs to features present in the matrices
#     gene_peak_dataframe <- gene_peak_dataframe %>%
#         dplyr::filter(
#             gene %in% rownames(rna_matrix),
#             peak %in% rownames(atac_matrix)
#         )

#     # Ensure matrices are dgCMatrix
#     rna_matrix  <- methods::as(rna_matrix,  'dgCMatrix')
#     atac_matrix <- methods::as(atac_matrix, 'dgCMatrix')

#     # Align cells across all three inputs
#     shared_cells <- Reduce(intersect, list(
#         colnames(rna_matrix),
#         colnames(atac_matrix),
#         meta_dataframe$cell
#     ))
#     rna_matrix     <- rna_matrix[,  shared_cells]
#     atac_matrix    <- atac_matrix[, shared_cells]
#     meta_dataframe <- meta_dataframe %>% dplyr::filter(cell %in% shared_cells)

#     # Set cell type
#     selected_cell_type <- 'all_cells'
#     meta_dataframe$selected_cell_type <- selected_cell_type

#     # Select first gene-peak pair for benchmarking
#     test_gene_peak_dataframe <- gene_peak_dataframe[1, ]
#     nr_cores <- 1#parallel::detectCores() - 1
#     # Benchmark with increasing cell numbers
#     cell_counts <- seq(100, 1500, by=100)#c(100, 200, 300, 400, 500, 1000, 1)
#     runtime_results_dataframe <- lapply(cell_counts, function(n_cells) {

#         # Subset to n_cells (or all available cells if fewer requested)
#         test_cells <- shared_cells[seq_len(min(n_cells, length(shared_cells)))]
#         actual_n_cells <- length(test_cells)

#         # Subset matrices and metadata
#         test_rna_matrix     <- rna_matrix[, test_cells]
#         test_atac_matrix    <- atac_matrix[, test_cells]
#         test_meta_dataframe <- meta_dataframe %>% dplyr::filter(cell %in% test_cells)

#         # Create SCENT object
#         test_scent_object <- CreateSCENTObj(
#             rna       = test_rna_matrix,
#             atac      = test_atac_matrix,
#             meta.data = test_meta_dataframe,
#             peak.info = test_gene_peak_dataframe,
#             celltypes = 'selected_cell_type'
#         )

#         # Run SCENT and time it
#         start_time <- Sys.time()
#         test_scent_object <- SCENT_algorithm(
#             test_scent_object,
#             celltype = selected_cell_type,
#             ncores = nr_cores,
#             regr = "poisson"
#         )
#         end_time <- Sys.time()
#         runtime <- as.numeric(end_time - start_time, units = 'secs')

#         # Print intermediate result
#         cat(glue::glue('Cells: {actual_n_cells}, Runtime: {round(runtime, 2)} seconds'), '\n')

#         # Return benchmark result
#         data.frame(
#             requested_cells = n_cells,
#             actual_cells = actual_n_cells,
#             runtime_seconds = runtime,
#             stringsAsFactors = FALSE
#         )

#     }) %>% dplyr::bind_rows()

#     # Print results
#     print(glue::glue('SCENT runtime benchmarking for {sample_name}'))
#     print(glue::glue('Gene: {test_gene_peak_dataframe$gene}'))
#     print(glue::glue('Peak: {test_gene_peak_dataframe$peak}'))
#     print(glue::glue('Using {nr_cores} cores'))
#     print('')
#     print(runtime_results_dataframe)

#     # Write results
#     data.table::fwrite(runtime_results_dataframe, outfile, sep = '\t')

# }

# rna_matrix  <- readRDS('data/sc-multiome/s04-scent.dir/2-filtered/ESC/matrices/ESC-rna_counts.rds')
# atac_matrix <- readRDS('data/sc-multiome/s04-scent.dir/2-filtered/ESC/matrices/ESC-atac_peaks.rds')

# # Top 50 genes by mean expression across cells
# top_genes <- sort(Matrix::rowMeans(rna_matrix), decreasing = TRUE) %>%
#     head(50) %>%
#     names()

# # Top 50 peaks by mean accessibility across cells
# top_peaks <- sort(Matrix::rowMeans(atac_matrix), decreasing = TRUE) %>%
#     head(50) %>%
#     names()

# # All pairwise combinations (2500 pairs)
# gene_peak_test_dataframe <- expand.grid(gene = top_genes, peak = top_peaks, stringsAsFactors = FALSE)

# data.table::fwrite(gene_peak_test_dataframe,
#     'data/sc-multiome/s04-scent.dir/3-gene_peak_files/gene_peak_file_test.tsv',
#     sep = '\t')
    
# #######################################################
# ########## S5. Peak-to-gene links
# #######################################################
# #######################################################

# #############################################
# ########## 1. Calculate peak-to-gene links with ArchR
# #############################################

# peak_to_gene_links <- function(infiles, outfile) {

#     # Library
#     require(ArchR)
#     require(Seurat)

#     # infiles[1] = filtered Seurat RDS  (s03-filtered.dir/<sample>/<sample>-filtered.rds)
#     # infiles[2] = filtered ArchR project directory (s03-filtered.dir/<sample>/<sample>-archr)
#     rds_file    <- infiles[grepl('\\.rds$', infiles)]
#     archr_indir <- infiles[!grepl('\\.rds$', infiles)]

#     # Derive names and output paths
#     sample_name <- basename(dirname(rds_file))
#     outdir      <- dirname(outfile)
#     dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

#     # Set ArchR genome and threads
#     addArchRGenome('hg38')
#     addArchRThreads(threads = 1)

#     #############################################
#     # Load objects
#     #############################################

#     # Load filtered Seurat object
#     seurat_object <- readRDS(rds_file)

#     # Load filtered ArchR project
#     scatac_object <- loadArchRProject(path = archr_indir, showLogo = FALSE)

#     #############################################
#     # Dimensionality reduction, clustering, UMAP
#     #############################################

#     # Run IterativeLSI + clustering + UMAP if not already present in the project
#     if (!'IterativeLSI' %in% names(scatac_object@reducedDims)) {
#         # resolution = 0 makes ArchR treat all cells as one cluster during the
#         # intermediate LSI iteration, which skips the Seurat::FindNeighbors call
#         # that fails with Matrix >= 1.6 / SeuratObject >= 5 (invalid "Graph" class ABI)
#         scatac_object <- addIterativeLSI(
#             ArchRProj     = scatac_object,
#             useMatrix     = 'TileMatrix',
#             name          = 'IterativeLSI',
#             clusterParams = list(resolution = 0, sampleCells = 10000, n.start = 10),
#             force         = TRUE
#         )
#     }

#     if (!'Clusters' %in% colnames(scatac_object@cellColData)) {
#         # Use scran-based clustering which does not go through the broken Seurat Graph class
#         scatac_object <- addClusters(
#             input       = scatac_object,
#             reducedDims = 'IterativeLSI',
#             method      = 'scran',
#             force       = TRUE
#         )
#     }

#     if (!'UMAP' %in% names(scatac_object@embeddings)) {
#         scatac_object <- addUMAP(
#             ArchRProj   = scatac_object,
#             reducedDims = 'IterativeLSI',
#             force       = TRUE
#         )
#     }

#     #############################################
#     # Add gene expression matrix to ArchR project
#     #############################################

#     # addGeneExpressionMatrix requires a SummarizedExperiment whose rowRanges carry
#     # valid genomic coordinates — as.SingleCellExperiment() leaves rowRanges empty
#     # (gene symbols only), causing ArchR's seqnames-vs-chromSizes check to fail.
#     # Instead, build a RangedSummarizedExperiment manually using ArchR's own gene
#     # annotation GRanges so the seqnames are guaranteed to match chromSizes.

#     # Get ArchR gene annotation GRanges and restrict to genes present in the RNA matrix
#     gene_annotation_ranges <- getGenes(scatac_object)
#     rna_matrix <- GetAssayData(seurat_object, assay = 'RNA', slot = 'counts')
#     shared_genes <- intersect(rownames(rna_matrix), gene_annotation_ranges$symbol)
#     rna_matrix <- rna_matrix[shared_genes, ]
#     gene_ranges <- gene_annotation_ranges[match(shared_genes, gene_annotation_ranges$symbol)]

#     # Build RangedSummarizedExperiment with counts assay and genomic row ranges
#     sce_object <- SummarizedExperiment::SummarizedExperiment(
#         assays   = list(counts = rna_matrix),
#         rowRanges = gene_ranges
#     )

#     # Add gene expression matrix to ArchR project (links cells by shared names)
#     scatac_object <- addGeneExpressionMatrix(
#         input        = scatac_object,
#         seRNA        = sce_object,
#         verbose      = TRUE,
#         force        = TRUE
#     )

#     #############################################
#     # Call peaks
#     #############################################

#     # Add group coverage tracks (required before peak calling)
#     scatac_object <- addGroupCoverages(
#         ArchRProj   = scatac_object,
#         groupBy     = 'Clusters',
#         force       = TRUE
#     )

#     # Call peaks with MACS2
#     scatac_object <- addReproduciblePeakSet(
#         ArchRProj    = scatac_object,
#         groupBy      = 'Clusters',
#         force        = TRUE
#     )

#     # Add peak matrix
#     scatac_object <- addPeakMatrix(
#         ArchRProj = scatac_object,
#         force     = TRUE
#     )

#     #############################################
#     # Calculate peak-to-gene links
#     #############################################

#     # Compute peak-to-gene correlations (uses GeneExpressionMatrix + PeakMatrix)
#     scatac_object <- addPeak2GeneLinks(
#         ArchRProj         = scatac_object,
#         reducedDims       = 'IterativeLSI',
#         useMatrix         = 'GeneExpressionMatrix',
#         k                 = 100,
#         knnIteration      = 500,
#         overlapCutoff     = 0.8,
#         maxDist           = 250000,
#         scaleDims         = NULL,
#         corCutOff         = 0.75,
#         log2Norm          = TRUE,
#         verbose           = TRUE
#     )

#     #############################################
#     # Extract and write results
#     #############################################

#     # Extract peak-to-gene link dataframe
#     p2g_dataframe <- getPeak2GeneLinks(
#         ArchRProj   = scatac_object,
#         corCutOff   = 0,
#         resolution  = 1,
#         returnLoops = FALSE
#     ) %>%
#         as.data.frame() %>%
#         dplyr::rename(
#             peak_idx        = idxATAC,
#             gene_idx        = idxRNA,
#             correlation     = Correlation,
#             fdr             = FDR,
#             var_quantile    = VarQuantileATAC
#         ) %>%
#         dplyr::mutate(sample = sample_name)

#     # Retrieve peak and gene metadata to annotate links
#     peak_metadata_dataframe <- as.data.frame(scatac_object@peakSet) %>%
#         dplyr::mutate(peak_idx = seq_len(n())) %>%
#         dplyr::mutate(peak_id = glue('{seqnames}:{start}-{end}'))

#     gene_metadata_dataframe <- as.data.frame(
#         getFeatures(scatac_object, useMatrix = 'GeneExpressionMatrix')
#     ) %>%
#         dplyr::mutate(gene_idx = seq_len(n())) %>%
#         dplyr::rename(gene_name = 1)

#     # Join peak and gene annotations onto link table
#     p2g_annotated_dataframe <- p2g_dataframe %>%
#         dplyr::left_join(peak_metadata_dataframe %>% dplyr::select(peak_idx, peak_id),
#                          by = 'peak_idx') %>%
#         dplyr::left_join(gene_metadata_dataframe %>% dplyr::select(gene_idx, gene_name),
#                          by = 'gene_idx') %>%
#         dplyr::select(sample, peak_id, gene_name, correlation, fdr, var_quantile) %>%
#         dplyr::arrange(dplyr::desc(abs(correlation)))

#     # Write results
#     data.table::fwrite(p2g_annotated_dataframe, outfile, sep = '\t')

#     # Save updated ArchR project with peak-to-gene links embedded
#     archr_outdir <- file.path(outdir, glue('{sample_name}-archr_p2g'))
#     saveArchRProject(ArchRProj = scatac_object, outputDirectory = archr_outdir, load = FALSE)

# }

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################

#######################################################
#######################################################
########## S5. SCENT - Merge results
#######################################################
#######################################################

#############################################
########## 1. Merge SCENT batch results
#############################################

merge_scent_results <- function(infiles, outfile) {

    # Read and merge all batch TSV files, adding cell_type from directory name
    merged_dataframe <- lapply(infiles, function(f) {
        cell_type <- gsub('.*/(..)(.*?).tsv', '\\1', f)
        data.table::fread(f, sep = '\t') %>% dplyr::mutate(cell_type = cell_type)
    }) %>% bind_rows() %>% arrange(boot_basic_p) %>% mutate(
        padj = p.adjust(p, method = 'BH'),
        boot_basic_padj = p.adjust(boot_basic_p, method = 'BH')
    )

    # Write
    data.table::fwrite(merged_dataframe, outfile, sep = '\t')

}
