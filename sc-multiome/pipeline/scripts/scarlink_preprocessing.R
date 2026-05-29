suppressPackageStartupMessages(require(Seurat))
suppressPackageStartupMessages(require(ArchR))

#######################################################
#######################################################
########## S1. Load scRNA-seq and scATAC-seq data
#######################################################
#######################################################

#############################################
########## 1. Parameters
#############################################

# Paths
cellranger_directory <- '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/s01-cellranger_arc.dir/ESC/ESC/ESC'
cellranger_outs <- file.path(cellranger_directory, 'outs')
archr_project_directory <- '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/s02-archr.dir/ESC'

#############################################
########## 2. Load scRNA-seq (Seurat)
#############################################

# Read filtered feature-barcode matrix from CellRanger ARC output
scrna_dataframe_h5 <- file.path(cellranger_outs, 'filtered_feature_bc_matrix.h5')
scrna_counts <- Read10X_h5(scrna_dataframe_h5)$`Gene Expression`
scrna_object <- CreateSeuratObject(counts = scrna_counts, project = 'ESC')

#############################################
########## 3. Load scATAC-seq (ArchR)
#############################################

# Set ArchR genome and threads
addArchRGenome('hg38')
addArchRThreads(threads = 1)

# Create ArchR project from CellRanger ARC fragments file
fragments_file <- file.path(cellranger_outs, 'atac_fragments.tsv.gz')
arrow_files <- createArrowFiles(
    inputFiles = fragments_file,
    sampleNames = 'ESC',
    minTSS = 4,
    minFrags = 1000,
    addTileMat = TRUE,
    TileMatParams = list(tileSize = 500, binarize = FALSE)
)

# Create ArchR project (copies Arrow files to project directory)
scatac_object <- ArchRProject(
    ArrowFiles = arrow_files,
    outputDirectory = archr_project_directory,
    copyArrows = TRUE
)

#######################################################
#######################################################
########## S2. Harmonize cell names
#######################################################
#######################################################

# RNA barcodes are plain 'BARCODE-1'; ArchR prefixes 'ESC#' -> 'ESC#BARCODE-1'
# Rename Seurat cells to match ArchR format
scrna_object <- RenameCells(scrna_object, new.names = glue::glue('ESC#{colnames(scrna_object)}'))

# Keep only cells present in both objects
shared_cells <- intersect(colnames(scrna_object), scatac_object$cellNames)
scrna_object <- scrna_object[, shared_cells]
scatac_object <- scatac_object[scatac_object$cellNames %in% shared_cells, ]

#######################################################
#######################################################
########## S3. Normalize scRNA-seq
#######################################################
#######################################################

# Relative counts normalization required by SCARlink
scrna_object <- NormalizeData(scrna_object, normalization.method = 'RC')

#######################################################
#######################################################
########## S4. Verify tile matrix is non-binarized
#######################################################
#######################################################

# Check available matrices in ArchR project
getAvailableMatrices(ArchRProj = scatac_object)

# This should run without error if TileMatrix is non-binarized
tile_matrix <- getMatrixFromProject(
    ArchRProj = scatac_object,
    useMatrix = 'TileMatrix',
    binarize = FALSE
)

#######################################################
#######################################################
########## S5. Save objects
#######################################################
#######################################################

# Save Seurat object
scrna_outfile <- '/home/torred1/pipelines/tf-perturbseq/data/sc-multiome/s02-archr.dir/ESC_scrna.rds'
saveRDS(scrna_object, file = scrna_outfile)

# Save ArchR project
saveArchRProject(ArchRProj = scatac_object, outputDirectory = archr_project_directory, load = FALSE)