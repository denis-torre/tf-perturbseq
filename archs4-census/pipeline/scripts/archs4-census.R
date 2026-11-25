#################################################################
#################################################################
############### ARCHS4 census - R Support #################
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

#############################################
########## 2. General Setup
#############################################
##### 1. Variables #####
# Sample PCA recipe. These are the only knobs: change them here, bump pca_recipe in
# Archs4Census.py so the stamps go stale, and re-run. The sample threshold is enforced
# by the PCA job generators in the pipeline file (min_pca_samples); the copy below is
# a guard for a hand-invoked call. A gene is kept when at least PCA_MIN_COUNT_SAMPLES
# samples reach DESEQ_MIN_COUNT raw counts, before the vst.
MIN_PCA_SAMPLES       <- 3
PCA_MIN_COUNT_SAMPLES <- 2
VST_MIN_GENES         <- 1000
N_HVG                 <- 2000
N_PCS                 <- 10
N_LOADING_GENES       <- 15

# Plot geometry, fixed across all series so the PNGs can be tiled or flipped through
PLOT_WIDTH  <- 6
PLOT_HEIGHT <- 5
PLOT_DPI    <- 300

# Label every point with its GSM accession. Off by default: the larger series run
# to 63 samples and the labels bury the plot. Samples are identified from the
# coordinates CSV instead, and flipping this back on only re-runs plot_series_pca.
LABEL_POINTS <- FALSE

# NCBI E-utilities recipe for read_metrics. Unkeyed eutils traffic is capped at
# ~3 requests/second; two calls per batch with this gap stays well clear of it.
SRA_BATCH_SIZE     <- 150
SRA_SLEEP_SECONDS  <- 0.4
SRA_ESEARCH_URL    <- 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
SRA_ESUMMARY_URL   <- 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi'

# DESeq2 recipe. A gene is tested when at least MIN_ARM_SAMPLES samples reach
# DESEQ_MIN_COUNT raw counts, where MIN_ARM_SAMPLES is the size of the smaller arm
# (the filter the DESeq2 vignette recommends). ALPHA is the padj level passed to
# results(), which decides the independent filtering, and the one the summary line
# counts against.
DESEQ_MIN_COUNT <- 10
ALPHA           <- 0.05

# Volcano recipe, adapted from plot_volcano_extra in tf-perturbseq/bulk-rnaseq. A gene
# is coloured when it passes ALPHA and its shrunken log2 fold change is at least
# VOLCANO_MIN_LFC in size. Mesendoderm markers are ringed and labelled, once per symbol,
# together with the perturbed gene, which doubles as a check that the knockout took.
VOLCANO_MIN_LFC <- 1
VOLCANO_MARKERS <- c('T', 'MIXL1', 'EOMES', 'GSC', 'FOXA2', 'SOX17', 'GATA4', 'GATA6', 'CER1', 'NODAL', 'LHX1', 'CXCR4')

# GSEA recipe, adapted from run_gsea_clusterprofiler_extra in tf-perturbseq/bulk-rnaseq.
# Genes are ranked by shrunken log2 fold change. run_gsea tests 7 collections: GO
# Biological Process, WikiPathways, and KEGG are Enrichr-style gene-set libraries; the
# DE-hotspot submodules and the two mfuzz clusterings (ESC_DE, NE_differentiation) are
# also file-backed, all from tf-perturbseq's perturbseq-regression pipeline; only the
# pluripotency collection (GSEA_PLURIPOTENCY_SETS) is pulled live via msigdbr. Each collection is tested on its
# own, so p.adjust is corrected within a collection, not across them. Sets are only
# tested when they keep GSEA_MIN_SIZE to GSEA_MAX_SIZE genes among the ranked genes, so
# the tested sets are fewer than the sets in each collection.
# The files themselves are gsea_geneset_files in pipeline-archs4-census.py, passed in as
# infiles; `pattern` picks each one out of them by basename (see resolve_geneset_files)
GSEA_GENESET_PATTERNS <- c(
    go                       = '^GO_Biological_Process_',
    wp                       = '^WikiPathways_',
    kegg                     = '^KEGG_',
    hotspot                  = '^DE-hotspot_modules_',
    mfuzz_esc_de             = '^ESC_DE-gene_clustering_',
    mfuzz_ne_differentiation = '^NE_differentiation-gene_clustering_')
# The hotspot file holds the 12 parent modules (DE-1) and their submodules (DE-1.1); only
# the submodules are tested
GSEA_SUBMODULE_PATTERN <- '^DE-[0-9]+\\.[0-9]+$'
# MSigDB C2 gene sets bundled into one pluripotency collection: Bhattacharya (human ESC
# stemness signature), Wong (core ESC-like module), Mueller (PluriNet protein network)
GSEA_PLURIPOTENCY_SETS <- c('BHATTACHARYA_EMBRYONIC_STEM_CELL', 'WONG_EMBRYONIC_STEM_CELL_CORE', 'MUELLER_PLURINET')
GSEA_MIN_SIZE <- 9
GSEA_MAX_SIZE <- 5000
# A large simple-permutation pool keeps fgsea's multilevel step from returning NA for a few
# sets per comparison, which clusterProfiler then drops from the result without a warning
GSEA_NPERM    <- 10000
# Seeded from here, not by GSEA(seed=TRUE), which fails when no random number has been
# drawn yet in the session. A fixed seed keeps the permutation p-values reproducible.
GSEA_SEED     <- 1

# Bridge plot pathways: the recommended set per lineage role from the Lineage Gene Set
# Guide (sandbox048 data/archive/20260926/s04-gsea.dir1/05-gene_set_selection, see PLAN.md there), split into two
# 6-pathway panels rather than one overlay -- germ layer/lineage identity, and the
# neural cascade from neuroectoderm through synaptic transmission -- since fitting all
# 12 curves + tick bands + labels on one axis stops being legible. Genes are resolved
# live from the original library sources (matches plot_gsea_bridge_extra in
# tf-perturbseq/bulk-rnaseq) rather than from the Guide's own catalog snapshot, which
# is regenerated by ad hoc notebooks and not guaranteed to persist. `source` picks how
# plot_gsea_bridge resolves `geneset_name`: a msigdbr call for 'GO_BP'/'WikiPathways'/
# 'MSigDB_C2', or a lookup into the gene_set/gene_name table of the gene-set file that
# `geneset_file` names in GSEA_GENESET_PATTERNS for 'file' (DE-4.1/DE-7.1/DE-9.5 from
# the hotspot file, Axon Guidance from the GO:BP file -- none of these four are in msigdbr).
BRIDGE_PATHWAYS_GERM_LAYER <- list(
    list(name='Pluripotency (Ben-Porath ES1)', source='MSigDB_C2',
         geneset_name='BENPORATH_ES_1', color='#a13a8f'),
    list(name='Primitive streak / mesendoderm (DE-4.1)', source='file',
         geneset_file='hotspot', geneset_name='DE-4.1', color='#CA6A38'),
    list(name='Definitive endoderm (Endoderm Formation)', source='GO_BP',
         geneset_name='GOBP_ENDODERM_FORMATION', color='#8B4A26'),
    list(name='Mesoderm (WP2857)', source='WikiPathways',
         geneset_name='WP_MESODERMAL_COMMITMENT_PATHWAY', color='#E0954D'),
    list(name='Non-neural ectoderm (DE-7.1)', source='file',
         geneset_file='hotspot', geneset_name='DE-7.1', color='#2f6f9f'),
    list(name='Neuroectoderm (Neural Tube Dev.)', source='GO_BP',
         geneset_name='GOBP_NEURAL_TUBE_DEVELOPMENT', color='#4D9D7B'))

BRIDGE_PATHWAYS_NEURAL <- list(
    list(name='Neuroectoderm (Neural Tube Dev.)', source='GO_BP',
         geneset_name='GOBP_NEURAL_TUBE_DEVELOPMENT', color='#4D9D7B'),
    list(name='Broad nervous system (DE-9.5)', source='file',
         geneset_file='hotspot', geneset_name='DE-9.5', color='#3F7F5C'),
    list(name='Broad nervous system (Forebrain, tie)', source='GO_BP',
         geneset_name='GOBP_FOREBRAIN_DEVELOPMENT', color='#79B896'),
    list(name='Post-mitotic neuron (Axon Guidance)', source='file',
         geneset_file='go', geneset_name='Axon Guidance (GO:0007411)', color='#2E8B74'),
    list(name='Synapse structure (Synapse Organization)', source='GO_BP',
         geneset_name='GOBP_SYNAPSE_ORGANIZATION', color='#c23b6b'),
    list(name='Synaptic transmission (Synaptic Signaling)', source='GO_BP',
         geneset_name='GOBP_SYNAPTIC_SIGNALING', color='#8E1F49'))

# Selected in plot_gsea_bridge by the `additional_params` panel name ('germ_layer' or
# 'neural_cascade') that pipeline-archs4-census.py passes per task -- same
# pattern run_deseq2 already uses for series_key/comparison_id.
BRIDGE_PANELS <- list(germ_layer=BRIDGE_PATHWAYS_GERM_LAYER, neural_cascade=BRIDGE_PATHWAYS_NEURAL)

# Lineage GSEA: the timecourse lineage gene sets passed in by runLineageGsea, one collection
# per version. `pattern` finds each version's long table among the infiles, and `primary_n`
# picks its primary sets (timing sets that only exist at one smaller N keep that N).
# Version C's matched null sets form their own collection, used only as an empirical
# reference for the version C sets, not reported as tested sets. lineage_stage_v18 is the
# lineage-scores stage gene sets (85 genes; Shared_exit 25), without its null sets.
# naive_primed_4cl is the in-house naive (4CL) and primed (E8) hPSC sets (buildNaivePrimedGenesets).
LINEAGE_COLLECTIONS <- list(
    lineage_A_20260928   = list(pattern='lineage_genesets_20260928/',     primary_n=300),
    lineage_ext_20260929 = list(pattern='lineage_genesets_ext_20260929/', primary_n=300),
    lineage_xu_20260929  = list(pattern='lineage_genesets_xu_20260929/',  primary_n=300),
    lineage_C_20260929   = list(pattern='lineage_genesets_c_20260929/',   primary_n=35),
    lineage_stage_v18    = list(pattern='lineage_stage_v18/default/',     primary_n=85),
    naive_primed_4cl     = list(pattern='03-naive_primed_genesets/',      primary_n=85))
LINEAGE_NULL_PATTERN <- '^Null_'

# Mesendoderm network: the ARCHS4 sets BH-adjusted together within a comparison (as in figure 6), the
# matching perturb-seq set names, and STRING's channels and prior (see get_network_edges)
NETWORK_ARCHS4_SETS     <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Neuroectoderm')
NETWORK_PERTURBSEQ_SETS <- c(Pluripotency='Pluripotency-N85', Mesendoderm='Mesendoderm-N85', Neuroectoderm='Neuroectoderm-N85')
STRING_CHANNELS <- c('experimental', 'database', 'textmining')
STRING_PRIOR    <- 0.041

# Network plot: layout seed, unconnected nodes per row, node size, and node colour (pluripotency down in all supporting
# perturbations, or other)
NETWORK_SEED         <- 42
NETWORK_ISOLATE_ROW  <- 12
NETWORK_NODE_SIZE    <- 6
NETWORK_HUB_NODE_SIZE <- 15
NETWORK_NODE_COLORS  <- c(`Pluripotency down`='#4d78ab', Other='#abacab')

# Hub network layout: node groups (as named in the node groups file) in clockwise order around a central Mesendoderm node, each in
# an angular sector proportional to its size. Connected nodes cluster at the inner radius, unconnected ones on an arc at the outer
# radius (layout units: about one node spacing). Then the hub box, the cluster scale, the arc spacing and the gap between sectors
# The order of the connected groups minimises the summed sector distance of the edges between groups (2026-10-14, experimental >= 0.4)
NETWORK_GROUP_ORDER   <- c('Chromatin, other', 'PRC1', 'PRC2', 'DNA methylation', 'SWI/SNF and topology', 'p53 axis', 'SAGA', 'Pluripotency TFs',
                           'Transcription factors', 'RNA regulation', 'Signalling', 'Metabolism')
NETWORK_HUB_RADII     <- c(inner=6.5, outer=9.5)
NETWORK_HUB_BOX       <- c(2.8, 0.9)
NETWORK_HUB_LABEL     <- 'Mesendoderm'
NETWORK_HUB_FILL      <- '#8fd0f3'
NETWORK_CLUSTER_SCALE <- 1.2
NETWORK_ARC_SPACING   <- 1.05
NETWORK_SECTOR_GAP    <- 0.6
NETWORK_HULL_FILL     <- '#eef1f5'
NETWORK_REPRESSION    <- 'grey25'

# Lineage asymmetry: the two sets compared (a - b), and the four lineage sets the matched nulls are built for
ASYMMETRY_SETS          <- c(a='Mesendoderm', b='Neuroectoderm')
ASYMMETRY_TEMPLATE_SETS <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Neuroectoderm')

# Matched null sets: sets per lineage set, quantile bins per covariate (hESC baseline expression x cross-comparison variance
# of the shrunken log2 fold change), the fraction of comparisons a gene must be ranked in for its variance, fgseaSimple
# permutations, series bootstrap draws for the null-test CIs, and the seed
ASYMMETRY_NULL_NR_SETS        <- 1000
ASYMMETRY_NULL_BINS           <- 10
ASYMMETRY_MIN_RANKED_FRACTION <- 0.5
ASYMMETRY_NPERM               <- 10000
ASYMMETRY_NR_BOOTSTRAP        <- 1000
ASYMMETRY_SEED                <- 1

# Threshold sensitivity of the McNemar test: |NES| and padj cutoffs
ASYMMETRY_GRID <- expand.grid(nes=c(1, 1.5, 2), padj=c(0.05, 0.1))

# Study focus: a series is lineage_polycomb when a comparison targets a Polycomb gene (PRC1, PRC2, PR-DUB) or its own GEO or
# PubMed titles name a lineage, differentiation or Polycomb term; pluripotency titles are flagged for a stricter stratum
ASYMMETRY_POLYCOMB_GENES <- c('EZH1', 'EZH2', 'EED', 'SUZ12', 'JARID2', 'MTF2', 'PHF1', 'PHF19', 'AEBP2', 'EPOP', 'RING1', 'RNF2',
                              'PCGF1', 'PCGF2', 'PCGF3', 'BMI1', 'PCGF5', 'PCGF6', 'CBX2', 'CBX4', 'CBX6', 'CBX7', 'CBX8', 'PHC1',
                              'PHC2', 'PHC3', 'SCMH1', 'KDM2B', 'BCOR', 'BCORL1', 'RYBP', 'YAF2', 'L3MBTL2', 'MGA', 'E2F6', 'AUTS2',
                              'ASXL1', 'ASXL2', 'BAP1')
ASYMMETRY_FOCUS_PATTERN <- paste0('\\b(polycomb|PRC[12]|H3K27me3|bivalen\\w*|de-?repress\\w*|differentiat\\w*|lineage\\w*|fate|',
                                  'specification|germ layer\\w*|mesendoderm\\w*|endoderm\\w*|mesoderm\\w*|ectoderm\\w*|neural|neuro\\w*|',
                                  'primitive streak|gastrulat\\w*|embryoid|developmental|organoid\\w*|cardiomyocyte\\w*|hepatocyte\\w*|',
                                  'pancrea\\w*|ha?ematopoie\\w*|trophoblast\\w*|cardi\\w*|heart|germ ?line|germ cells?|primordial germ|somit\\w*|segmentation clock|cortic\\w*|brain|teratoma\\w*)\\b')
ASYMMETRY_PLURIPOTENCY_PATTERN <- '\\b(pluripoten\\w*|self-renewal|stemness|na.ve)\\b'

#######################################################
#######################################################
########## S1. ARCHS4 data
#######################################################
#######################################################

#############################################
########## 7. Sample PCA
#############################################
# One function for both scopes: the whole series (every counted sample in the
# review's groups) or one comparison (its perturbation and control GSMs, resolved
# the same way run_deseq2 does). Coordinates carry each sample's group, role and
# metadata so the table is self-sufficient for the plot, the metrics and the page.

run_sample_pca <- function(infiles, outfile, additional_params) {

    # Library
    library(DESeq2)
    library(jsonlite)
    library(matrixStats)

    # Split infiles
    counts_file <- infiles[grepl('counts.tsv', infiles)]
    gene_file   <- infiles[grepl('gene_annotations', infiles)]
    review_file <- infiles[grepl('/review/archs4-', infiles)]

    # Split additional_params. scope is 'series' or a comparison id
    series_key <- additional_params[1]
    scope      <- additional_params[2]
    stamp      <- additional_params[3]

    # Read the review. simplifyVector=FALSE for the same reason as in run_deseq2
    series <- fromJSON(review_file, simplifyVector=FALSE)
    groups <- series$groups
    gsms_in_group <- function(group_name) names(Filter(function(g) identical(g$group, group_name), groups))

    # Read
    counts_dataframe <- fread(counts_file)
    gene_dataframe   <- fread(gene_file)

    # Get the samples and their roles. A sample is a perturbation or control when it
    # is one in any comparison of the series (series scope) or in this comparison
    if (scope == 'series') {
        comparisons <- series$comparisons
        sample_order <- intersect(names(groups), colnames(counts_dataframe))
    } else {
        comparisons <- Filter(function(x) x$id == scope, series$comparisons)
        if (length(comparisons) != 1) {
            stop(glue('[run_sample_pca] {scope}: comparison not found in {review_file}'))
        }
        sample_order <- c(unique(unlist(lapply(comparisons[[1]]$controls, gsms_in_group))), gsms_in_group(comparisons[[1]]$perturbation))
        missing <- setdiff(sample_order, colnames(counts_dataframe))
        if (length(missing)) {
            stop(glue('[run_sample_pca] {scope}: samples missing from the counts file: {paste(missing, collapse=", ")}'))
        }
    }
    perturbation_gsms <- unique(unlist(lapply(comparisons, function(x) gsms_in_group(x$perturbation))))
    control_gsms      <- unique(unlist(lapply(comparisons, function(x) unlist(lapply(x$controls, gsms_in_group)))))
    nr_samples <- length(sample_order)

    # Guard against a hand-invoked call on a scope the pipeline would not have picked
    if (nr_samples < MIN_PCA_SAMPLES) {
        stop(glue('[run_sample_pca] {series_key} {scope}: {nr_samples} samples, fewer than MIN_PCA_SAMPLES={MIN_PCA_SAMPLES}'))
    }

    # Build the count matrix, filtered to genes clearing the count floor so the
    # variance ranking is not dominated by genes that are zero in all but one sample
    count_matrix <- as.matrix(counts_dataframe[, sample_order, with=FALSE])
    rownames(count_matrix) <- counts_dataframe$gene_id
    storage.mode(count_matrix) <- 'integer'
    count_matrix <- count_matrix[rowSums(count_matrix >= DESEQ_MIN_COUNT) >= PCA_MIN_COUNT_SAMPLES, , drop=FALSE]

    # Variance-stabilise, blind to the grouping. vst subsamples 1000 genes to fit the
    # dispersion trend, so a small matrix goes through the full transformation instead
    dds <- DESeqDataSetFromMatrix(countData=count_matrix, colData=data.frame(row.names=sample_order), design=~1)
    vst_matrix <- if (nrow(dds) >= VST_MIN_GENES) assay(vst(dds, blind=TRUE)) else assay(varianceStabilizingTransformation(dds, blind=TRUE))

    # Get the most variable genes, dropping constant ones. Fewer than N_HVG surviving
    # the filter is fine and simply means the PCA runs on all of them
    gene_variances <- rowVars(vst_matrix)
    vst_matrix     <- vst_matrix[gene_variances > 0, , drop=FALSE]
    gene_variances <- gene_variances[gene_variances > 0]
    if (nrow(vst_matrix) < 2) {
        stop(glue('[run_sample_pca] {series_key} {scope}: only {nrow(vst_matrix)} variable genes survive the filter'))
    }
    nr_hvg <- min(N_HVG, nrow(vst_matrix))
    hvg_matrix <- vst_matrix[head(order(gene_variances, decreasing=TRUE), nr_hvg), , drop=FALSE]

    # Run
    pca <- prcomp(t(hvg_matrix), center=TRUE, scale.=FALSE)

    # The last component of a centred PCA carries no variance, so cap at n-1 as well
    # as at the number of components prcomp actually returned
    nr_pcs <- min(N_PCS, ncol(pca$x), nr_samples - 1)

    # Build the variance table, with proportions taken against the total variance of
    # every component rather than only the ones kept, so they do not sum to 1
    variance_proportions <- pca$sdev^2 / sum(pca$sdev^2)
    variance_dataframe <- data.table(
        pc                            = paste0('PC', seq_len(nr_pcs)),
        standard_deviation            = pca$sdev[seq_len(nr_pcs)],
        variance_explained            = variance_proportions[seq_len(nr_pcs)],
        cumulative_variance_explained = cumsum(variance_proportions)[seq_len(nr_pcs)]
    )

    # Build the coordinates, annotated from the review
    sample_dataframe <- data.table(
        series_key      = series_key,
        scope           = scope,
        geo_accession   = sample_order,
        group           = sapply(sample_order, function(x) groups[[x]]$group),
        role            = ifelse(sample_order %in% perturbation_gsms, 'perturbation', ifelse(sample_order %in% control_gsms, 'control', 'other')),
        title           = sapply(sample_order, function(x) if (is.null(series$samples[[x]]$title)) NA_character_ else series$samples[[x]]$title),
        source_name     = sapply(sample_order, function(x) if (is.null(series$samples[[x]]$source_name)) NA_character_ else series$samples[[x]]$source_name),
        characteristics = sapply(sample_order, function(x) if (is.null(series$samples[[x]]$characteristics)) NA_character_ else series$samples[[x]]$characteristics)
    )
    result_dataframe <- cbind(sample_dataframe, as.data.table(pca$x[sample_order, seq_len(nr_pcs), drop=FALSE]))

    # Build the loadings, the genes pulling hardest each way on the first components
    loading_dataframe <- rbindlist(lapply(seq_len(min(3, nr_pcs)), function(i) {
        loadings <- pca$rotation[, i]
        top_genes <- c(head(order(loadings, decreasing=TRUE), N_LOADING_GENES), head(order(loadings), N_LOADING_GENES))
        data.table(pc=paste0('PC', i), direction=rep(c('positive', 'negative'), each=N_LOADING_GENES)[seq_along(top_genes)],
                   gene_id=names(loadings)[top_genes], loading=loadings[top_genes])
    }))
    loading_dataframe <- merge(loading_dataframe, gene_dataframe[, .(gene_id, gene_name)], by='gene_id', all.x=TRUE, sort=FALSE)
    loading_dataframe <- loading_dataframe[order(pc, direction, -abs(loading))]

    # Write
    variance_outfile <- gsub('pca_coordinates.csv', 'pca_variance.csv', outfile)
    loading_outfile  <- gsub('pca_coordinates.csv', 'pca_loadings.csv', outfile)
    fwrite(variance_dataframe, glue('{variance_outfile}.tmp'), sep=',')
    fwrite(loading_dataframe, glue('{loading_outfile}.tmp'), sep=',')
    fwrite(result_dataframe, glue('{outfile}.tmp'), sep=',')

    # Export, coordinates last so their existence means the set is complete
    file.rename(glue('{variance_outfile}.tmp'), variance_outfile)
    file.rename(glue('{loading_outfile}.tmp'), loading_outfile)
    file.rename(glue('{outfile}.tmp'), outfile)

    # Record what this PCA was computed from, so a changed grouping can be found later
    writeLines(stamp, glue('{outfile}.inputs.sha256'))
    print(glue('[run_sample_pca] {series_key} {scope}: {nr_samples} samples, {nr_hvg} HVGs of {nrow(count_matrix)} expressed genes, ',
               '{nr_pcs} PCs, PC1 {round(variance_proportions[1]*100, 1)}% -> {outfile}'))

}

#############################################
########## 8. Sample PCA plot
#############################################

plot_series_pca <- function(infiles, outfile) {

    # Library
    library(ggplot2)

    # Split infiles
    coordinates_file <- infiles[grepl('pca_coordinates', infiles)]
    variance_file    <- infiles[grepl('pca_variance', infiles)]

    # Read
    coordinates_dataframe <- fread(coordinates_file)
    variance_dataframe    <- fread(variance_file)

    # Get the axis labels, which carry the variance explained by each component
    axis_labels <- setNames(
        glue('{variance_dataframe$pc} ({round(variance_dataframe$variance_explained * 100, 1)}%)'),
        variance_dataframe$pc
    )
    series_key <- coordinates_dataframe$series_key[1]
    nr_samples <- nrow(coordinates_dataframe)

    # Build. Samples in no comparison are drawn grey under the rest
    gp <- ggplot(coordinates_dataframe, aes(x=PC1, y=PC2, color=group, shape=role)) +
        geom_point(data=coordinates_dataframe %>% filter(role == 'other'), color='grey70', size=2) +
        geom_point(data=coordinates_dataframe %>% filter(role != 'other'), size=2.5) +
        scale_shape_manual(values=c(perturbation=16, control=17, other=1)) +
        labs(
            title = glue('{series_key} (n = {nr_samples})'),
            x     = axis_labels[['PC1']],
            y     = axis_labels[['PC2']],
            color = 'Group',
            shape = 'Role'
        ) +
        theme_classic() +
        theme(legend.position='right')

    # Add the accession labels only when asked for, since ggrepel is the one part
    # of this plot that does not survive a large series
    if (LABEL_POINTS) {
        library(ggrepel)
        gp <- gp + geom_text_repel(aes(label=geo_accession), size=2, max.overlaps=Inf, show.legend=FALSE)
    }

    # Write. ggsave picks the device off the extension, so the temporary file has to
    # keep a .png suffix
    ggsave(glue('{outfile}.tmp.png'), gp, width=PLOT_WIDTH, height=PLOT_HEIGHT, dpi=PLOT_DPI)

    # Export
    file.rename(glue('{outfile}.tmp.png'), outfile)
    print(glue('[plot_series_pca] {series_key}: {nr_samples} samples, {length(unique(coordinates_dataframe$group))} groups -> {outfile}'))

}

#############################################
########## 9. Read metrics
#############################################
# Ported from sandbox049-archs4_sample_rescue/fetchSraSpots.py. NCBI's esummary
# nests each run's metadata as an XML string inside an Item element rather than
# as child elements, so that string is re-parsed as its own document -- same
# two-pass parse the Python version used.

sra_post <- function(url, body_list) {

    # eutils occasionally answers a burst of traffic with a 429 or a truncated
    # body that is not valid XML; both are transient, so retry with backoff
    # rather than fail the whole fetch on one bad response
    for (attempt in 1:5) {
        response <- httr::POST(url, body=body_list, encode='form')
        if (httr::status_code(response) == 200) {
            root <- tryCatch(xml2::read_xml(httr::content(response, 'raw')), error=function(e) NULL)
            if (!is.null(root)) {
                return(root)
            }
        }
        Sys.sleep(2 * attempt)
    }
    stop(glue('[sra_post] {url} did not return valid XML after 5 attempts (last status {httr::status_code(response)})'))

}

sra_esearch_batch <- function(gsm_batch) {

    # Get
    term <- paste(gsm_batch, collapse=' OR ')
    root <- sra_post(SRA_ESEARCH_URL, list(db='sra', term=term, retmax=length(gsm_batch) * 3))
    xml2::xml_text(xml2::xml_find_all(root, './/Id'))

}

sra_esummary_batch <- function(uid_batch) {

    # Get
    sra_post(SRA_ESUMMARY_URL, list(db='sra', id=paste(uid_batch, collapse=',')))

}

sra_parse_docsum <- function(doc_sum) {

    # The two nested fields are XML text, not child elements -- re-parse each as
    # its own document
    exp_xml  <- xml2::xml_find_first(doc_sum, ".//Item[@Name='ExpXml']")
    runs_xml <- xml2::xml_find_first(doc_sum, ".//Item[@Name='Runs']")
    if (is.na(exp_xml) || is.na(xml2::xml_text(exp_xml)) || xml2::xml_text(exp_xml) == '') {
        return(NULL)
    }
    exp_root <- xml2::read_xml(glue('<root>{xml2::xml_text(exp_xml)}</root>'))

    # A title of "GSM1234567: ..." is the only place esummary carries the GSM id
    title <- xml2::xml_text(xml2::xml_find_first(exp_root, './/Title'))
    if (is.na(title) || !startsWith(title, 'GSM')) {
        return(NULL)
    }
    gsm_id <- trimws(strsplit(title, ':')[[1]][1])

    platform_el <- xml2::xml_find_first(exp_root, './/Platform')
    instrument  <- if (is.na(platform_el)) '' else xml2::xml_attr(platform_el, 'instrument_model')
    layout_el   <- xml2::xml_find_first(exp_root, './/Library_descriptor/LIBRARY_LAYOUT')
    layout      <- if (is.na(layout_el)) '' else xml2::xml_name(xml2::xml_children(layout_el)[1])

    # A sample can have more than one SRR run; its reads are the sum across them
    nr_total_spots <- 0
    srr_list <- c()
    if (!is.na(runs_xml) && !is.na(xml2::xml_text(runs_xml)) && xml2::xml_text(runs_xml) != '') {
        runs_root <- xml2::read_xml(glue('<root>{xml2::xml_text(runs_xml)}</root>'))
        for (run_el in xml2::xml_find_all(runs_root, './/Run')) {
            srr_list <- c(srr_list, xml2::xml_attr(run_el, 'acc'))
            nr_total_spots <- nr_total_spots + as.integer(xml2::xml_attr(run_el, 'total_spots', default='0'))
        }
    }

    data.table(gsm=gsm_id, srr=paste(srr_list, collapse=';'), instrument_model=instrument, library_layout=layout, ncbi_total_reads=nr_total_spots)

}

fetch_read_metrics <- function(infile, outfile) {

    # Library
    library(httr)
    library(xml2)

    # Read. alignedreads lives in the full ARCHS4 sample metadata, not the
    # pluripotent-filtered table, so it is joined back in from there
    annotated_dataframe <- fread(infile, keepLeadingZeros=TRUE, colClasses='character', strip.white=FALSE)
    metadata_file <- file.path(dirname(dirname(infile)), '02-metadata', 'archs4-sample_metadata.tsv.gz')
    aligned_dataframe <- fread(metadata_file, select=c('geo_accession', 'alignedreads'))

    all_gsms <- sort(unique(annotated_dataframe$geo_accession))
    print(glue('[fetch_read_metrics] {length(all_gsms)} unique GSMs to resolve'))

    # Run, one esearch + esummary round trip per batch
    batch_list <- split(all_gsms, ceiling(seq_along(all_gsms) / SRA_BATCH_SIZE))
    sra_list <- lapply(seq_along(batch_list), function(i) {
        gsm_batch <- batch_list[[i]]
        uid_list <- sra_esearch_batch(gsm_batch)
        Sys.sleep(SRA_SLEEP_SECONDS)
        if (length(uid_list) == 0) {
            print(glue('[fetch_read_metrics] batch {i}: no UIDs found'))
            return(NULL)
        }
        summary_root <- sra_esummary_batch(uid_list)
        Sys.sleep(SRA_SLEEP_SECONDS)
        parsed_list <- lapply(xml2::xml_find_all(summary_root, './/DocSum'), sra_parse_docsum)
        batch_dataframe <- rbindlist(parsed_list[!sapply(parsed_list, is.null)])
        print(glue('[fetch_read_metrics] batch {i}/{length(batch_list)}: {length(uid_list)} UIDs, {nrow(batch_dataframe)} parsed'))
        batch_dataframe
    })
    sra_dataframe <- unique(rbindlist(sra_list[!sapply(sra_list, is.null)]), by='gsm')

    nr_unmatched <- length(setdiff(all_gsms, sra_dataframe$gsm))
    print(glue('[fetch_read_metrics] matched {nrow(sra_dataframe)}/{length(all_gsms)} GSMs, {nr_unmatched} unmatched'))

    # Merge. An update join (rather than merge()) leaves annotated_dataframe's own
    # row order untouched; a GSM absent from either side keeps the new columns blank
    # rather than dropping the row
    result_dataframe <- copy(annotated_dataframe)
    result_dataframe[aligned_dataframe, on='geo_accession', alignedreads := i.alignedreads]
    result_dataframe[sra_dataframe, on=c(geo_accession='gsm'), ncbi_total_reads := i.ncbi_total_reads]
    result_dataframe[, archs4_pct_mapped := round(as.numeric(alignedreads) / ncbi_total_reads * 100, 2)]
    result_dataframe[, alignedreads := NULL]

    # Write. quote=FALSE, since fwrite otherwise renders an empty string as the
    # two characters "" (to tell it apart from NA), unlike every other file in this
    # pipeline
    fwrite(result_dataframe, glue('{outfile}.tmp'), sep='\t', quote=FALSE)

    # Export
    file.rename(glue('{outfile}.tmp'), outfile)
    print(glue('[fetch_read_metrics] {nrow(result_dataframe)} rows, {sum(!is.na(result_dataframe$archs4_pct_mapped))} with a computed percent mapped -> {outfile}'))

}

#######################################################
#######################################################
########## S2. Differential expression
#######################################################
#######################################################

#############################################
########## 2. DESeq2
#############################################
run_deseq2 <- function(infiles, outfile, additional_params) {

    # Library
    library(DESeq2)
    library(jsonlite)

    # Split infiles
    counts_file <- infiles[grepl('counts.tsv', infiles)]
    gene_file   <- infiles[grepl('gene_annotations', infiles)]
    review_file <- infiles[grepl('/review/archs4-', infiles)]

    # Split additional_params
    series_key    <- additional_params[1]
    comparison_id <- additional_params[2]
    stamp         <- additional_params[3]

    # Read the review, and resolve this comparison's perturbation/control GSMs from
    # its curated groups -- the same source extractSeriesCounts used to build the
    # counts matrix's own columns. simplifyVector=FALSE keeps `groups` a plain GSM
    # -> group-name list, since jsonlite's default simplification is unpredictable
    # across series (a single-group series collapses to an atomic vector otherwise)
    series      <- fromJSON(review_file, simplifyVector=FALSE)
    comparison  <- Filter(function(x) x$id == comparison_id, series$comparisons)[[1]]
    groups      <- series$groups

    # Each value is the sample's full review metadata (characteristics, group,
    # sourceName, title), not a bare group name -- $group picks the name out
    # regardless of the field's position in the JSON object
    gsms_in_group <- function(group_name) names(Filter(function(g) identical(g$group, group_name), groups))
    perturbation_gsms <- gsms_in_group(comparison$perturbation)
    control_gsms      <- unique(unlist(lapply(comparison$controls, gsms_in_group)))

    # Read
    counts_dataframe <- fread(counts_file)
    gene_dataframe   <- fread(gene_file)

    # Count matrix, controls first so the reference level sorts first
    sample_order <- c(control_gsms, perturbation_gsms)
    missing <- setdiff(sample_order, colnames(counts_dataframe))
    if (length(missing)) {
        stop(glue('[run_deseq2] {comparison_id}: samples missing from the counts file: {paste(missing, collapse=", ")}'))
    }
    count_matrix <- as.matrix(counts_dataframe[, sample_order, with=FALSE])
    rownames(count_matrix) <- counts_dataframe$gene_id
    storage.mode(count_matrix) <- 'integer'

    # Control is the reference level, so a positive log2 fold change means higher in
    # the perturbation
    sample_data <- data.frame(
        condition = factor(c(rep('control', length(control_gsms)), rep('perturbation', length(perturbation_gsms))),
                            levels=c('control', 'perturbation')),
        row.names = sample_order)
    arm_sizes <- table(sample_data$condition)
    if (any(arm_sizes < 1) || sum(arm_sizes) < 3) {
        stop(glue('[run_deseq2] {comparison_id}: arms of {paste(arm_sizes, collapse=" and ")} samples, DESeq2 needs an arm of at least 1 and 3 samples in all'))
    }

    # Filter, then fit
    dds  <- DESeqDataSetFromMatrix(countData=count_matrix, colData=sample_data, design=~condition)
    dds  <- dds[rowSums(counts(dds) >= DESEQ_MIN_COUNT) >= min(arm_sizes), ]
    dds  <- DESeq(dds, quiet=TRUE)
    res  <- results(dds, contrast=c('condition', 'perturbation', 'control'), alpha=ALPHA)

    # Shrunken fold changes for plotting and ranking by effect size. The Wald
    # statistic in `stat` is unaffected by the shrinkage, so it stays the ranking
    # metric for GSEA
    shrunk <- lfcShrink(dds, coef='condition_perturbation_vs_control', type='apeglm', quiet=TRUE)

    # Build the results table, annotated with gene symbols
    result_dataframe <- data.table(
        gene_id        = rownames(res),
        baseMean       = res$baseMean,
        log2FoldChange = res$log2FoldChange,
        lfcShrunk      = shrunk[rownames(res), 'log2FoldChange'],
        lfcSE          = res$lfcSE,
        stat           = res$stat,
        pvalue         = res$pvalue,
        padj           = res$padj)
    result_dataframe <- merge(gene_dataframe, result_dataframe, by='gene_id')
    result_dataframe <- result_dataframe[order(pvalue)]

    # Write
    fwrite(result_dataframe, glue('{outfile}.tmp'), sep='\t')

    # Export
    file.rename(glue('{outfile}.tmp'), outfile)

    # Record what this table was computed from, so a changed comparison can be found later
    writeLines(stamp, glue('{outfile}.inputs.sha256'))
    nr_significant <- sum(result_dataframe$padj < ALPHA, na.rm=TRUE)
    nr_up          <- sum(result_dataframe$padj < ALPHA & result_dataframe$log2FoldChange > 0, na.rm=TRUE)
    print(glue('[run_deseq2] {comparison_id}: {arm_sizes[2]} perturbation vs {arm_sizes[1]} control, {nrow(result_dataframe)} genes tested, {nr_significant} with padj < {ALPHA} ({nr_up} up, {nr_significant - nr_up} down) -> {outfile}'))

}

#############################################
########## 3. Volcano plot
#############################################
plot_volcano <- function(infiles, outfile) {

    # Library
    library(ggplot2)
    library(ggrepel)

    # Split infiles
    deseq_file     <- infiles[grepl('-deseq2.tsv', infiles)]
    samples_file   <- infiles[grepl('-samples.tsv', infiles)]
    annotated_file <- infiles[grepl('annotated', infiles)]

    # Read
    samples_dataframe   <- fread(samples_file)
    annotated_dataframe <- fread(annotated_file, select=c('geo_accession', 'target_genes'))
    comparison_id <- sub('^archs4-(.*)-deseq2.tsv$', '\\1', basename(deseq_file))

    # The perturbed genes are read from the sample annotation, since a group name such
    # as EZH_DKO_ES does not spell out its target
    perturbed_gsms  <- samples_dataframe[condition == 'perturbation']$geo_accession
    perturbed_genes <- unique(trimws(unlist(strsplit(annotated_dataframe[geo_accession %in% perturbed_gsms]$target_genes, '[,;|]'))))
    highlight_genes <- union(VOLCANO_MARKERS, perturbed_genes)

    # padj is NA for genes removed by independent filtering
    de_dataframe <- fread(deseq_file) %>%
        filter(!is.na(padj), !is.na(lfcShrunk)) %>%
        mutate(
            neg_log10_padj = -log10(pmax(padj, 1e-300)),
            status = factor(case_when(
                padj < ALPHA & lfcShrunk >=  VOLCANO_MIN_LFC ~ 'Up',
                padj < ALPHA & lfcShrunk <= -VOLCANO_MIN_LFC ~ 'Down',
                TRUE ~ 'NS'), levels=c('Down', 'NS', 'Up')))

    # Alternate-haplotype loci are already collapsed onto their primary gene_id in the
    # counts, but a few paralogous loci still share a gene_name, so only the most
    # significant row of each highlighted symbol is ringed and labelled
    marker_dataframe <- de_dataframe %>%
        filter(gene_name %in% highlight_genes) %>%
        group_by(gene_name) %>%
        slice_min(padj, n=1, with_ties=FALSE) %>%
        ungroup()

    n_up   <- sum(de_dataframe$status == 'Up')
    n_down <- sum(de_dataframe$status == 'Down')
    count_colors <- c(Down='#2a78d6', Up='#e34948')

    # Plot
    volcano_plot <- ggplot(de_dataframe, aes(lfcShrunk, neg_log10_padj)) +
        geom_vline(xintercept=c(-VOLCANO_MIN_LFC, VOLCANO_MIN_LFC), linetype='dashed', color='#c3c2b7') +
        geom_hline(yintercept=-log10(ALPHA), linetype='dashed', color='#c3c2b7') +
        geom_point(aes(color=status), size=1.3, alpha=0.6) +
        geom_point(data=marker_dataframe, shape=21, size=3.2, stroke=0.9, color='#0b0b0b', fill=NA) +
        geom_text_repel(data=marker_dataframe, aes(label=gene_name), size=3.5, color='#0b0b0b', fontface='bold',
                        max.overlaps=Inf, box.padding=0.6, min.segment.length=0, segment.color='#0b0b0b') +
        # Significant gene counts, large and bold in the top corners, matching the point colours
        annotate('text', x=-Inf, y=Inf, label=n_down, color=count_colors[['Down']], fontface='bold', size=9, hjust=-0.2, vjust=1.3) +
        annotate('text', x=Inf, y=Inf, label=n_up, color=count_colors[['Up']], fontface='bold', size=9, hjust=1.2, vjust=1.3) +
        scale_color_manual(values=c('Down'='#2a78d6', 'NS'='#c3c2b7', 'Up'='#e34948')) +
        # Headroom above the highest point, so the counts never collide with data
        scale_y_continuous(expand=expansion(mult=c(0.02, 0.18))) +
        labs(title=comparison_id,
             subtitle=paste(strwrap(sprintf('%d perturbation vs %d control | padj < %.2f, |shrunken log2FC| >= %d; ringed = mesendoderm markers and the perturbed gene',
                                            sum(samples_dataframe$condition == 'perturbation'), sum(samples_dataframe$condition == 'control'), ALPHA, VOLCANO_MIN_LFC), width=70), collapse='\n'),
             x='Shrunken log2 fold change', y=expression(-log[10]~'(adjusted p-value)'), color=NULL) +
        theme_classic(base_size=13) +
        theme(legend.position='top', plot.margin=margin(t=20, r=10, b=5, l=5), plot.title=element_text(face='bold', size=11))

    # Write. ggsave picks the device off the extension, so the temporary file has to
    # keep a .png suffix
    ggsave(glue('{outfile}.tmp.png'), volcano_plot, width=8, height=7, dpi=300)

    # Export
    file.rename(glue('{outfile}.tmp.png'), outfile)
    print(glue('[plot_volcano] {comparison_id}: {n_up} up, {n_down} down, {nrow(marker_dataframe)} ringed -> {outfile}'))

}

#############################################
########## 4. GSEA
#############################################
# Shared by run_gsea and run_gsea_rank_biserial, so both test the same ranking and sets.
# Ranked gene list: shrunken log2 fold change keyed by gene symbol. Genes with no symbol
# are dropped and the most significant row is kept for each symbol. clusterProfiler
# needs the list sorted in decreasing order
read_ranked_genes <- function(infile) {

    de_dataframe <- fread(infile) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(lfcShrunk)) %>%
        arrange(pvalue) %>%
        distinct(gene_name, .keep_all=TRUE)
    sort(setNames(de_dataframe$lfcShrunk, de_dataframe$gene_name), decreasing=TRUE)

}

# Gene-set file paths keyed by GSEA_GENESET_PATTERNS name, picked out of the infiles
resolve_geneset_files <- function(infiles) {

    sapply(names(GSEA_GENESET_PATTERNS), function(x) {
        geneset_file <- infiles[grepl(GSEA_GENESET_PATTERNS[[x]], basename(infiles))]
        if (length(geneset_file) != 1) stop(glue('[resolve_geneset_files] expected one {x} file among the infiles, found {length(geneset_file)}'))
        geneset_file
    })

}

# Gene sets, as gene_set / gene_name tables, one per collection. GO:BP, WikiPathways, and
# KEGG are Enrichr-style libraries; only the pluripotency collection comes live from
# msigdbr, which already gives HGNC symbols
load_gsea_collections <- function(geneset_files) {

    # Library
    library(msigdbr)

    go_bp_dataframe   <- as.data.frame(fread(geneset_files[['go']])[, .(gene_set, gene_name)])
    wikipathways_dataframe <- as.data.frame(fread(geneset_files[['wp']])[, .(gene_set, gene_name)])
    kegg_dataframe    <- as.data.frame(fread(geneset_files[['kegg']])[, .(gene_set, gene_name)])
    hotspot_dataframe <- fread(geneset_files[['hotspot']])[grepl(GSEA_SUBMODULE_PATTERN, gene_set), .(gene_set, gene_name)]

    pluripotency_dataframe <- msigdbr(species='Homo sapiens', collection='C2') %>%
        filter(gs_name %in% GSEA_PLURIPOTENCY_SETS) %>%
        transmute(gene_set=gs_name, gene_name=gene_symbol) %>%
        as.data.frame()
    mfuzz_esc_de_dataframe             <- as.data.frame(fread(geneset_files[['mfuzz_esc_de']])[, .(gene_set, gene_name)])
    mfuzz_ne_differentiation_dataframe <- as.data.frame(fread(geneset_files[['mfuzz_ne_differentiation']])[, .(gene_set, gene_name)])

    list(
        GO_Biological_Process            = go_bp_dataframe,
        WikiPathways                     = wikipathways_dataframe,
        KEGG                             = kegg_dataframe,
        'DE-hotspot_submodules_20260624' = as.data.frame(hotspot_dataframe),
        MSigDB_C2_Pluripotency           = pluripotency_dataframe,
        mfuzz_ESC_DE                     = mfuzz_esc_de_dataframe,
        mfuzz_NE_differentiation         = mfuzz_ne_differentiation_dataframe)

}

run_gsea <- function(infiles, outfile) {

    # Library
    library(clusterProfiler)

    # Split infiles
    deseq_file    <- infiles[grepl('-deseq2.tsv', infiles)]
    geneset_files <- resolve_geneset_files(infiles)
    comparison_id <- sub('^archs4-(.*)-gsea.tsv$', '\\1', basename(outfile))

    gene_list <- read_ranked_genes(deseq_file)
    term_list <- load_gsea_collections(geneset_files)

    # Test each collection
    gsea_list <- lapply(names(term_list), function(collection_name) {
        set.seed(GSEA_SEED)

        # A comparison with too few measured genes can share none with a collection, which
        # makes GSEA stop. That is a result with nothing tested, not a failure, so it
        # gives an empty table
        gsea_result <- tryCatch(
            GSEA(gene_list, TERM2GENE=term_list[[collection_name]], minGSSize=GSEA_MIN_SIZE, maxGSSize=GSEA_MAX_SIZE,
                 pvalueCutoff=1, eps=0, nPermSimple=GSEA_NPERM, verbose=FALSE),
            error=function(e) if (grepl('No gene can be mapped', conditionMessage(e))) NULL else stop(e))
        result_dataframe <- if (is.null(gsea_result)) {
            data.table(ID=character(), Description=character(), setSize=integer(), enrichmentScore=numeric(), NES=numeric(), pvalue=numeric(),
                       p.adjust=numeric(), qvalue=numeric(), rank=integer(), leading_edge=character(), core_enrichment=character())
        } else as.data.table(gsea_result@result)
        result_dataframe[, collection := collection_name]
        result_dataframe
    })
    names(gsea_list) <- names(term_list)
    # fill=TRUE, since clusterProfiler returns fewer columns when a collection has almost
    # nothing to test, as in a comparison with only a few dozen measured genes
    gsea_dataframe <- rbindlist(gsea_list, fill=TRUE)
    setcolorder(gsea_dataframe, c('collection', setdiff(names(gsea_dataframe), 'collection')))
    setorder(gsea_dataframe, pvalue)

    # Write
    fwrite(gsea_dataframe, glue('{outfile}.tmp'), sep='\t')

    # Export
    file.rename(glue('{outfile}.tmp'), outfile)
    summary_text <- paste(sapply(names(term_list), function(x) glue('{x} {nrow(gsea_list[[x]])}/{length(unique(term_list[[x]]$gene_set))} tested, {sum(gsea_list[[x]]$p.adjust < 0.05)} with p.adjust < 0.05')), collapse='; ')
    print(glue('[run_gsea] {comparison_id}: {length(gene_list)} ranked genes; {summary_text} -> {outfile}'))

}

#############################################
########## 5. GSEA bridge plot
#############################################
# fgsea's plotEnrichment() draws one pathway per plot, so the curve and tick positions
# come from its internal plotEnrichmentData() and the pathways are overlaid by hand.
# additional_params selects which of BRIDGE_PANELS ('germ_layer' or 'neural_cascade')
# this call draws -- pipeline-archs4-census.py runs one task per panel, each
# calling this same function, so every comparison gets both panels as two files.
plot_gsea_bridge <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(library(fgsea))
    suppressPackageStartupMessages(library(ggplot2))
    suppressPackageStartupMessages(library(msigdbr))

    panel <- additional_params
    bridge_pathways <- BRIDGE_PANELS[[panel]]
    if (is.null(bridge_pathways)) {
        stop(glue('[plot_gsea_bridge] unknown panel "{panel}" -- expected one of {paste(names(BRIDGE_PANELS), collapse=", ")}'))
    }

    # Split infiles
    deseq_file    <- infiles[grepl('-deseq2.tsv', infiles)]
    geneset_files <- resolve_geneset_files(infiles)
    comparison_id <- sub(glue('^archs4-(.*)-gsea_bridge_{panel}.png$'), '\\1', basename(outfile))

    # Ranked statistics: shrunken log2 fold change keyed by gene symbol. Genes with no
    # symbol are dropped, and the most significant row is kept for each symbol
    de_dataframe <- fread(deseq_file) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(lfcShrunk)) %>%
        arrange(pvalue) %>%
        distinct(gene_name, .keep_all=TRUE)
    stats   <- setNames(de_dataframe$lfcShrunk, de_dataframe$gene_name)
    n_genes <- length(stats)

    # Gene sets for this panel's pathways, keyed by geneset_name so the loop below
    # resolves each pathway generically regardless of source. 3 sources are pulled live
    # via msigdbr (already HGNC symbols); 'file' pathways each name their own
    # geneset_file, since not all of them are the same file.
    pathway_terms <- function(src) sapply(Filter(function(x) x$source == src, bridge_pathways), function(x) x$geneset_name)
    go_bp_dataframe <- as.data.frame(msigdbr(species='Homo sapiens', collection='C5', subcollection='GO:BP') %>% filter(gs_name %in% pathway_terms('GO_BP')))
    wp_dataframe     <- as.data.frame(msigdbr(species='Homo sapiens', collection='C2', subcollection='CP:WIKIPATHWAYS') %>% filter(gs_name %in% pathway_terms('WikiPathways')))
    c2_dataframe     <- as.data.frame(msigdbr(species='Homo sapiens', collection='C2') %>% filter(gs_name %in% pathway_terms('MSigDB_C2')))
    file_dataframe <- rbindlist(lapply(Filter(function(x) x$source == 'file', bridge_pathways), function(p) {
        fread(geneset_files[[p$geneset_file]])[gene_set == p$geneset_name, .(gene_set, gene_name)]
    }))
    gene_lookup <- c(
        split(go_bp_dataframe$gene_symbol, go_bp_dataframe$gs_name),
        split(wp_dataframe$gene_symbol, wp_dataframe$gs_name),
        split(c2_dataframe$gene_symbol, c2_dataframe$gs_name),
        split(file_dataframe$gene_name, file_dataframe$gene_set))

    # Enrichment statistics and curve/tick positions for each pathway
    curve_list <- list()
    tick_list  <- list()
    label_list <- list()
    for (i in seq_along(bridge_pathways)) {
        pathway <- bridge_pathways[[i]]
        genes <- gene_lookup[[pathway$geneset_name]]
        # nPermSimple=GSEA_NPERM for the same reason run_gsea sets it: fgsea's
        # multilevel step can otherwise return NA pval/padj/NES for a pathway
        # with unbalanced positive/negative gene-level statistics
        fgsea_result <- fgsea(pathways=setNames(list(genes), pathway$geneset_name), stats=stats, minSize=9, maxSize=5000, eps=0, nPermSimple=GSEA_NPERM)
        plot_data <- fgsea:::plotEnrichmentData(genes, stats)
        curve_list[[i]] <- plot_data$curve %>% mutate(pathway=pathway$name)
        tick_list[[i]]  <- plot_data$ticks %>% mutate(pathway=pathway$name, tick_row=i)

        # Significance label. NES/padj come back NA (not an error) when fgsea's
        # multilevel step can't get a stable estimate for a pathway with
        # unbalanced positive/negative gene-level statistics in this
        # particular ranking -- more permutations do not reliably fix this
        # (tested up to 10x GSEA_NPERM with no change), so it is reported
        # plainly rather than as a spurious "NES=NA, NA"
        padj <- fgsea_result$padj[1]
        nes  <- fgsea_result$NES[1]
        if (is.na(nes)) {
            label_list[[i]] <- sprintf('%s (NES not calculable)', pathway$name)
        } else {
            stars <- case_when(padj < 1e-4 ~ '****', padj < 1e-3 ~ '***', padj < 1e-2 ~ '**', padj < 5e-2 ~ '*', TRUE ~ 'n.s.')
            label_list[[i]] <- sprintf('%s (NES=%.2f, %s)', pathway$name, nes, stars)
        }
    }
    curve_dataframe <- bind_rows(curve_list)
    tick_dataframe  <- bind_rows(tick_list)

    # Stack the tick rows in fixed bands below the curve
    curve_min   <- min(c(curve_dataframe$ES, 0)) - 0.05
    band_height <- 0.07
    tick_dataframe <- tick_dataframe %>% mutate(y1=curve_min - (tick_row - 1) * (band_height + 0.02), y0=y1 - band_height)
    colors <- setNames(sapply(bridge_pathways, function(x) x$color), sapply(bridge_pathways, function(x) x$name))

    # Plot
    panel_title <- if (panel == 'germ_layer') 'germ layer / lineage' else 'neural cascade'
    bridge_plot <- ggplot() +
        geom_hline(yintercept=0, color='black', linewidth=0.3) +
        geom_line(data=curve_dataframe, aes(rank, ES, color=pathway), linewidth=1) +
        geom_segment(data=tick_dataframe, aes(x=rank, xend=rank, y=y0, yend=y1, color=pathway), linewidth=0.3) +
        scale_color_manual(values=colors, guide='none') +
        labs(title=glue('{comparison_id} -- {panel_title}'), x='Gene rank', y='Running enrichment score') +
        theme_classic(base_size=13) +
        theme(plot.title=element_text(face='bold', size=11))

    # Coloured NES and significance labels, one line per pathway, stacked top to
    # bottom. The offset scales with the number of pathways so the *last* (lowest)
    # label keeps the same 0.22 clearance above the curve's peak that a fixed offset
    # gave the first label when there were only 3 -- a fixed offset would let the
    # bottom label sink into the curve as more pathways get stacked on top of it.
    label_y_start <- max(curve_dataframe$ES) + 0.11 * length(bridge_pathways) + 0.11
    for (i in seq_along(bridge_pathways)) {
        bridge_plot <- bridge_plot + annotate('text', x=n_genes * 0.03, y=label_y_start - (i - 1) * 0.11,
                                              label=label_list[[i]], color=bridge_pathways[[i]]$color, hjust=0, size=4.2, fontface='bold')
    }

    # Write. ggsave picks the device off the extension, so the temporary file has to
    # keep a .png suffix
    ggsave(glue('{outfile}.tmp.png'), bridge_plot, width=8, height=6.5, dpi=300)

    # Export
    file.rename(glue('{outfile}.tmp.png'), outfile)
    print(glue('[plot_gsea_bridge] {comparison_id} ({panel}): ', paste(unlist(label_list), collapse='; '), ' -> {outfile}'))

}

#############################################
########## 6. Lineage GSEA
#############################################
# Same ranking and GSEA settings as run_gsea. Set genes are matched by Ensembl gene_id, since
# ARCHS4 symbols are upper-cased (C1ORF112) while the sets carry Ensembl 109 symbols. Each set
# also gets a rank-biserial effect size: a Wilcoxon rank-sum of its genes' ranking metric against
# all other ranked genes (positive = up in the perturbation), and for version C also against the
# pooled genes of its matched null sets.
run_lineage_gsea <- function(infiles, outfile) {

    # Library
    library(clusterProfiler)

    # Split infiles
    deseq_file    <- infiles[grepl('-deseq2.tsv', infiles)]
    geneset_files <- infiles[!grepl('-deseq2.tsv', infiles)]
    comparison_id <- sub('^archs4-(.*)-lineage_gsea.tsv$', '\\1', basename(outfile))

    # Ranked gene list, as in run_gsea: shrunken log2 fold change keyed by gene symbol, keeping the
    # most significant row of each symbol
    id_dataframe <- fread(deseq_file) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(lfcShrunk))
    de_dataframe <- id_dataframe %>%
        arrange(pvalue) %>%
        distinct(gene_name, .keep_all=TRUE)
    gene_list <- sort(setNames(de_dataframe$lfcShrunk, de_dataframe$gene_name), decreasing=TRUE)

    # Read each version's primary sets, and version C's null sets as their own collection
    set_dataframe <- rbindlist(lapply(names(LINEAGE_COLLECTIONS), function(collection_name) {
        collection <- LINEAGE_COLLECTIONS[[collection_name]]
        fread(geneset_files[grepl(collection$pattern, geneset_files, fixed=TRUE)]) %>%
            group_by(set_name) %>%
            filter(N == if (collection$primary_n %in% N) collection$primary_n else max(N)) %>%
            ungroup() %>%
            transmute(collection=ifelse(grepl(LINEAGE_NULL_PATTERN, set_name), paste0(collection_name, '_null'), collection_name), set_name, gene_id)
    }))

    # Map set genes to this comparison's symbols by gene_id; genes the comparison did not rank drop out
    term_dataframe <- set_dataframe %>%
        inner_join(id_dataframe %>% dplyr::select(gene_id, ranked_gene=gene_name), by='gene_id') %>%
        filter(ranked_gene %in% names(gene_list)) %>%
        distinct(collection, set_name, ranked_gene)
    mapping_dataframe <- set_dataframe %>%
        dplyr::count(collection, ID=set_name, name='nr_set_genes') %>%
        left_join(term_dataframe %>% dplyr::count(collection, ID=set_name, name='nr_ranked'), by=c('collection', 'ID')) %>%
        mutate(nr_ranked=coalesce(nr_ranked, 0L))

    # GSEA, each collection tested on its own so p.adjust is corrected within a version
    gsea_dataframe <- rbindlist(lapply(unique(term_dataframe$collection), function(collection_name) {
        set.seed(GSEA_SEED)
        term2gene <- as.data.frame(term_dataframe %>% filter(collection == collection_name) %>% transmute(gene_set=set_name, gene_name=ranked_gene))
        gsea_result <- tryCatch(
            GSEA(gene_list, TERM2GENE=term2gene, minGSSize=GSEA_MIN_SIZE, maxGSSize=GSEA_MAX_SIZE, pvalueCutoff=1, eps=0, nPermSimple=GSEA_NPERM, verbose=FALSE),
            error=function(e) if (grepl('No gene can be mapped', conditionMessage(e))) NULL else stop(e))
        if (is.null(gsea_result) || nrow(gsea_result@result) == 0) return(NULL)
        as.data.table(gsea_result@result)[, collection := collection_name]
    }), fill=TRUE)

    # Rank-biserial effect size of each (non-null) set, from a Wilcoxon rank-sum test
    rank_biserial <- function(x, y) {
        if (length(x) < 2 || length(y) < 2) return(c(NA_real_, NA_real_))
        test <- wilcox.test(x, y, exact=FALSE)
        c(unname(2 * test$statistic / (length(x) * length(y)) - 1), test$p.value)
    }
    null_genes <- unique(term_dataframe$ranked_gene[grepl('_null$', term_dataframe$collection)])
    set_keys <- term_dataframe %>% filter(!grepl('_null$', collection)) %>% distinct(collection, set_name)
    rb_dataframe <- rbindlist(lapply(seq_len(nrow(set_keys)), function(i) {
        genes   <- term_dataframe %>% filter(collection == set_keys$collection[i], set_name == set_keys$set_name[i]) %>% pull(ranked_gene)
        all_rb  <- rank_biserial(gene_list[genes], gene_list[setdiff(names(gene_list), genes)])
        null_rb <- if (grepl('^lineage_C', set_keys$collection[i])) rank_biserial(gene_list[genes], gene_list[setdiff(null_genes, genes)]) else c(NA_real_, NA_real_)
        data.table(collection=set_keys$collection[i], ID=set_keys$set_name[i], rb_vs_all=all_rb[1], rb_vs_all_p=all_rb[2], rb_vs_null=null_rb[1], rb_vs_null_p=null_rb[2])
    }))

    # Position of each version C set's NES among its null sets' NES: z-score, and the one-sided
    # empirical p of a null set reaching at least that NES (the direction of derepression)
    null_nes <- if (nrow(gsea_dataframe) > 0) gsea_dataframe[grepl('_null$', collection)]$NES else numeric()

    # Merge, one row per non-null set, including sets GSEA skipped for having too few ranked genes
    tested_dataframe <- if (nrow(gsea_dataframe) > 0) gsea_dataframe[!grepl('_null$', collection)] else data.table(collection=character(), ID=character(), NES=numeric())
    result_dataframe <- as.data.table(mapping_dataframe) %>%
        filter(!grepl('_null$', collection)) %>%
        left_join(tested_dataframe, by=c('collection', 'ID')) %>%
        left_join(rb_dataframe, by=c('collection', 'ID')) %>%
        mutate(
            null_nr_sets = ifelse(grepl('^lineage_C', collection), length(null_nes), NA_integer_),
            null_nes_z   = ifelse(grepl('^lineage_C', collection) & length(null_nes) > 1, (NES - mean(null_nes)) / sd(null_nes), NA_real_),
            null_nes_p   = ifelse(grepl('^lineage_C', collection) & length(null_nes) > 0, sapply(NES, function(x) (1 + sum(null_nes >= x)) / (1 + length(null_nes))), NA_real_)) %>%
        as.data.table()
    setcolorder(result_dataframe, c('collection', 'ID', 'nr_set_genes', 'nr_ranked'))
    setorder(result_dataframe, collection, ID)

    # Write
    fwrite(result_dataframe, glue('{outfile}.tmp'), sep='\t')

    # Export
    file.rename(glue('{outfile}.tmp'), outfile)
    nr_tested <- sum(!is.na(result_dataframe$NES))
    print(glue('[run_lineage_gsea] {comparison_id}: {length(gene_list)} ranked genes; {nr_tested}/{nrow(result_dataframe)} lineage sets tested, {length(null_nes)} null sets -> {outfile}'))

}

#############################################
########## 7. GSEA rank-biserial
#############################################
# Rank-biserial effect size of every set run_gsea tests, on the same ranking, collections and
# GSEA_MIN_SIZE/GSEA_MAX_SIZE filter: a Wilcoxon rank-sum of the set's genes against all other
# ranked genes (positive = up in the perturbation), as rb_vs_all in run_lineage_gsea. The set
# is always tested against the rest of the ranking, so U comes from rank sums over one ranking
# of all genes, which gives wilcox.test(exact=FALSE)'s statistic and p-value (tie-corrected
# normal approximation with continuity correction) without running a test per set. The
# p-values treat genes as independent, so they are anti-conservative under inter-gene
# correlation; GSEA's permutation p-value is the one to test with.
run_gsea_rank_biserial <- function(infiles, outfile) {

    # Split infiles
    deseq_file    <- infiles[grepl('-deseq2.tsv', infiles)]
    geneset_files <- resolve_geneset_files(infiles)
    comparison_id <- sub('^archs4-(.*)-gsea_rank_biserial.tsv$', '\\1', basename(outfile))

    gene_list <- read_ranked_genes(deseq_file)
    term_list <- load_gsea_collections(geneset_files)

    # Ranking of all genes, and the tie correction of the rank-sum variance
    gene_ranks <- rank(gene_list)
    nr_genes   <- length(gene_list)
    tie_sizes  <- table(gene_ranks)
    tie_term   <- sum(tie_sizes^3 - tie_sizes) / (nr_genes * (nr_genes - 1))

    # Each collection on its own, so p.adjust is corrected within a collection as in run_gsea
    rb_list <- lapply(names(term_list), function(collection_name) {
        term_dataframe <- unique(as.data.table(term_list[[collection_name]])[gene_name %in% names(gene_list)])
        result_dataframe <- term_dataframe[, .(setSize=.N, rank_sum=sum(gene_ranks[gene_name])), by=.(ID=gene_set)][setSize >= GSEA_MIN_SIZE & setSize <= GSEA_MAX_SIZE]
        result_dataframe[, `:=`(
            U         = rank_sum - setSize * (setSize + 1) / 2,
            nr_others = nr_genes - setSize)]
        result_dataframe[, rb_vs_all := 2 * U / (setSize * nr_others) - 1]
        result_dataframe[, z := U - setSize * nr_others / 2]
        result_dataframe[, rb_vs_all_p := 2 * pnorm(-abs((z - sign(z) * 0.5) / sqrt(setSize * nr_others / 12 * ((nr_genes + 1) - tie_term))))]
        result_dataframe[, rb_vs_all_padj := p.adjust(rb_vs_all_p, method='BH')]
        result_dataframe[, .(collection=collection_name, ID, setSize, rb_vs_all, rb_vs_all_p, rb_vs_all_padj)]
    })
    names(rb_list) <- names(term_list)
    rb_dataframe <- rbindlist(rb_list)
    setorder(rb_dataframe, rb_vs_all_p)

    # Write
    fwrite(rb_dataframe, glue('{outfile}.tmp'), sep='\t')

    # Export
    file.rename(glue('{outfile}.tmp'), outfile)
    summary_text <- paste(sapply(names(term_list), function(x) glue('{x} {nrow(rb_list[[x]])}/{length(unique(term_list[[x]]$gene_set))} tested, {sum(rb_list[[x]]$rb_vs_all_padj < 0.05)} with padj < 0.05')), collapse='; ')
    print(glue('[run_gsea_rank_biserial] {comparison_id}: {length(gene_list)} ranked genes; {summary_text} -> {outfile}'))

}


#######################################################
#######################################################
########## S8. Mesendoderm network
#######################################################
#######################################################

#############################################
########## 1. Nodes
#############################################
# A node is a perturbation unit: a single gene, or the full target set of a multi-gene perturbation (e.g. SOX2/3), which is
# never split into its genes. A node is kept when at least one of its supporting perturbations raises Mesendoderm (NES > cutoff,
# padj < cutoff): a primed loss-of-function comparison (v18 sets BH-adjusted within the comparison) or an ES perturb-seq active
# guide whose target is expressed in hESCs (the pipeline's own padj). Multi-gene sets of one series where one set contains the
# other (ZIC2/3 and ZIC2/3/5) are merged into the larger set. Over the supporting perturbations only, a node is pluripotency
# 'down' / 'kept' when all agree and 'mixed' otherwise, and the same for neuroectoderm 'up' / 'not_up'; state combines the two
# (mixed first, then pluripotency_lost, neural_up, mesendoderm_only).

# Short label of a gene set: shared prefix written once (TET1/2/3, DNMT3A/B), else the full symbols (RING1/RNF2)
network_node_label <- function(genes) {
    genes <- sort(genes)
    if (length(genes) == 1) return(genes)
    prefix <- genes[1]
    while (!all(startsWith(genes, prefix))) prefix <- substr(prefix, 1, nchar(prefix) - 1)
    suffixes <- substring(genes, nchar(prefix) + 1)
    if (nchar(prefix) < 2 || any(suffixes == '')) return(paste(genes, collapse='/'))
    paste(c(genes[1], suffixes[-1]), collapse='/')
}

get_network_nodes <- function(infiles, outfile, additional_params) {

    # Parameters
    nes_cutoff           <- as.numeric(additional_params[1])
    padj_cutoff          <- as.numeric(additional_params[2])
    tpm_cutoff           <- as.numeric(additional_params[3])
    excluded_comparisons <- additional_params[-(1:3)]

    # Split infiles
    comparison_file <- infiles[grepl('primed_lof_comparisons.tsv', infiles)]
    perturbseq_file <- infiles[grepl('-active_guides.tsv', infiles)]
    expression_file <- infiles[grepl('merged_expression.tsv', infiles)]
    lineage_files   <- infiles[grepl('-lineage_gsea.tsv', infiles)]

    # Read comparisons, without the excluded ones; node genes are the sorted target set
    comparison_dataframe <- fread(comparison_file) %>%
        filter(!comparison_id %in% excluded_comparisons) %>%
        mutate(genes=sapply(strsplit(target_genes, ';'), function(x) paste(sort(unique(x)), collapse=';')))

    # ARCHS4 calls, one row per comparison and set
    archs4_dataframe <- rbindlist(lapply(comparison_dataframe$comparison_id, function(x) {
        lineage_file <- lineage_files[basename(lineage_files) == glue('archs4-{x}-lineage_gsea.tsv')]
        stopifnot(length(lineage_file) == 1)
        fread(lineage_file, select=c('collection', 'ID', 'NES', 'pvalue')) %>%
            filter(collection == 'lineage_stage_v18', ID %in% NETWORK_ARCHS4_SETS) %>%
            mutate(comparison_id=x)
    })) %>%
        filter(!is.na(pvalue), !is.na(NES)) %>%
        group_by(comparison_id) %>%
        mutate(padj=p.adjust(pvalue, method='BH')) %>%
        ungroup() %>%
        left_join(comparison_dataframe %>% dplyr::select(comparison_id, series_key, genes), by='comparison_id') %>%
        transmute(genes, series_key, support=comparison_id, source='archs4', set=ID, NES, padj)

    # Targets expressed in hESCs (any gene_id of the symbol, at least tpm_cutoff in both samples)
    expressed_genes <- fread(expression_file) %>%
        filter(sample %in% c('ESC_1', 'ESC_2')) %>%
        group_by(gene_id, gene_name) %>%
        summarize(min_tpm=min(tpm), .groups='drop') %>%
        filter(min_tpm >= tpm_cutoff) %>%
        pull(gene_name) %>%
        unique()

    # ES perturb-seq calls, one row per guide and set
    perturbseq_dataframe <- fread(perturbseq_file) %>%
        filter(pathway %in% NETWORK_PERTURBSEQ_SETS) %>%
        mutate(genes=sub('_(P[0-9]+_)?[0-9]+$', '', gRNA_id), set=names(NETWORK_PERTURBSEQ_SETS)[match(pathway, NETWORK_PERTURBSEQ_SETS)]) %>%
        filter(genes %in% expressed_genes) %>%
        transmute(genes, series_key='perturbseq', support=gRNA_id, source='perturbseq', set, NES, padj)

    # Supporting perturbations: Mesendoderm up, with their pluripotency and neuroectoderm calls
    call_dataframe <- bind_rows(archs4_dataframe, perturbseq_dataframe) %>%
        filter(!is.na(NES), !is.na(padj)) %>%
        mutate(up=NES > nes_cutoff & padj < padj_cutoff, down=NES < -nes_cutoff & padj < padj_cutoff) %>%
        group_by(genes, series_key, support, source) %>%
        summarize(mesendoderm_up=any(set == 'Mesendoderm' & up), pluripotency_down=any(set == 'Pluripotency' & down), neuroectoderm_up=any(set == 'Neuroectoderm' & up), .groups='drop') %>%
        filter(mesendoderm_up)

    # Merge multi-gene sets of one series into the largest set containing them
    multi_dataframe <- call_dataframe %>% filter(grepl(';', genes)) %>% distinct(series_key, genes)
    call_dataframe$genes <- sapply(seq_len(nrow(call_dataframe)), function(i) {
        x <- call_dataframe[i, ]
        if (!grepl(';', x$genes)) return(x$genes)
        members <- strsplit(x$genes, ';')[[1]]
        candidates <- multi_dataframe %>% filter(series_key == x$series_key) %>% pull(genes)
        candidates <- candidates[sapply(strsplit(candidates, ';'), function(y) all(members %in% y))]
        candidates[which.max(lengths(strsplit(candidates, ';')))]
    })

    # Collapse to nodes
    collapse_calls <- function(x, yes, no) ifelse(all(x), yes, ifelse(any(x), 'mixed', no))
    result_dataframe <- call_dataframe %>%
        group_by(genes) %>%
        summarize(
            nr_comparisons = sum(source == 'archs4'),
            nr_guides      = sum(source == 'perturbseq'),
            comparisons    = paste(support[source == 'archs4'], collapse=';'),
            guides         = paste(support[source == 'perturbseq'], collapse=';'),
            pluripotency   = collapse_calls(pluripotency_down, 'down', 'kept'),
            neuroectoderm  = collapse_calls(neuroectoderm_up, 'up', 'not_up'),
            .groups='drop') %>%
        mutate(
            node   = sapply(strsplit(genes, ';'), network_node_label),
            source = case_when(nr_comparisons > 0 & nr_guides > 0 ~ 'both', nr_comparisons > 0 ~ 'archs4', TRUE ~ 'perturbseq'),
            state  = case_when(pluripotency == 'mixed' | neuroectoderm == 'mixed' ~ 'mixed', pluripotency == 'down' ~ 'pluripotency_lost', neuroectoderm == 'up' ~ 'neural_up', TRUE ~ 'mesendoderm_only')) %>%
        dplyr::select(node, genes, source, state, pluripotency, neuroectoderm, nr_comparisons, nr_guides, comparisons, guides) %>%
        arrange(node)
    stopifnot(!anyDuplicated(result_dataframe$node))

    # Write
    fwrite(result_dataframe, outfile, sep='\t')
    print(glue('[get_network_nodes] {nrow(result_dataframe)} nodes ({sum(grepl(";", result_dataframe$genes))} multi-gene; {paste(names(table(result_dataframe$source)), table(result_dataframe$source), collapse=", ")}); {length(excluded_comparisons)} comparisons excluded -> {outfile}'))

}

#############################################
########## 2. Edges
#############################################
# Every STRING v12 physical protein pair between two nodes, channel scores scaled to 0-1, no threshold. Proteins map to
# genes through STRING's preferred name and then current HGNC symbols; all protein pairs of a gene pair are kept, so a
# plot picks the best one under its own channel combination.

# Read the HGNC complete set, approved entries only
read_hgnc <- function(hgnc_file) {
    fread(hgnc_file, select=c('symbol', 'status', 'alias_symbol', 'prev_symbol')) %>%
        filter(status == 'Approved') %>%
        mutate(across(c(alias_symbol, prev_symbol), ~ gsub('"', '', .x)))
}

# Map symbols to current HGNC symbols: current symbol, else a previous symbol, else an alias, each only if it points to a
# single current symbol. NA where nothing maps
map_to_hgnc_symbols <- function(ids, hgnc_dataframe) {
    unique_lookup <- function(column) {
        hgnc_dataframe %>%
            dplyr::select(symbol, key=all_of(column)) %>%
            separate_rows(key, sep='\\|') %>%
            filter(!is.na(key) & key != '') %>%
            distinct() %>%
            group_by(key) %>%
            filter(n() == 1) %>%
            ungroup()
    }
    previous_dataframe <- unique_lookup('prev_symbol')
    alias_dataframe    <- unique_lookup('alias_symbol')
    coalesce(hgnc_dataframe$symbol[match(ids, hgnc_dataframe$symbol)],
             previous_dataframe$symbol[match(ids, previous_dataframe$key)],
             alias_dataframe$symbol[match(ids, alias_dataframe$key)])
}

get_network_edges <- function(infiles, outfile) {

    # Split infiles
    node_file  <- infiles[grepl('-nodes.tsv', infiles)]
    links_file <- infiles[grepl('protein.physical.links', infiles)]
    info_file  <- infiles[grepl('protein.info', infiles)]
    hgnc_file  <- infiles[grepl('hgnc_complete_set', infiles)]

    # Read
    node_dataframe <- fread(node_file)
    hgnc_dataframe <- read_hgnc(hgnc_file)

    # Proteins of the nodes
    protein_dataframe <- fread(info_file, select=1:2, col.names=c('protein', 'preferred_name')) %>%
        mutate(gene=map_to_hgnc_symbols(preferred_name, hgnc_dataframe)) %>%
        filter(gene %in% unlist(strsplit(node_dataframe$genes, ';')))

    # Links between node proteins, oriented gene_a < gene_b
    result_dataframe <- fread(links_file) %>%
        filter(protein1 %in% protein_dataframe$protein, protein2 %in% protein_dataframe$protein) %>%
        mutate(gene_a=protein_dataframe$gene[match(protein1, protein_dataframe$protein)], gene_b=protein_dataframe$gene[match(protein2, protein_dataframe$protein)]) %>%
        filter(gene_a < gene_b) %>%
        mutate(across(c(all_of(STRING_CHANNELS), combined_score), ~ .x / 1000)) %>%
        dplyr::select(gene_a, gene_b, protein_a=protein1, protein_b=protein2, all_of(STRING_CHANNELS), combined=combined_score) %>%
        arrange(gene_a, gene_b)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')
    unmapped_genes <- setdiff(unlist(strsplit(node_dataframe$genes, ';')), protein_dataframe$gene)
    print(glue('[get_network_edges] {nrow(result_dataframe)} protein pairs over {nrow(distinct(result_dataframe, gene_a, gene_b))} gene pairs; no STRING protein: {paste(unmapped_genes, collapse=", ")} -> {outfile}'))

}

#############################################
########## 3. Network plots
#############################################
# additional_params: score threshold, then the STRING channels to recombine. The channels are recombined as STRING does
# (each channel's prior removed, s' = (s - p) / (1 - p) floored at 0, combined as 1 - prod(1 - s'), prior added back), and
# each gene pair keeps its best protein pair, then gene edges become node edges. Two layouts, each with a PDF/PNG, node TSV
# and Cytoscape XGMML: a free one (Fruchterman-Reingold on the connected nodes, unconnected ones in rows below), and a hub one
# with the node groups (node groups file) around a central Mesendoderm node, each group drawn as a soft hull with one repression
# edge to the hub. Nodes are coloured by whether pluripotency is down.

# Free layout: Fruchterman-Reingold on the connected nodes, scaled to 0-1, unconnected nodes in rows below
network_free_layout <- function(nodes, edge_dataframe) {
    connected_nodes <- sort(union(edge_dataframe$node_a, edge_dataframe$node_b))
    isolated_nodes  <- sort(setdiff(nodes, connected_nodes))
    coordinate_matrix <- matrix(0, nrow=0, ncol=2)
    if (length(connected_nodes) > 1) {
        adjacency_matrix <- matrix(0, length(connected_nodes), length(connected_nodes), dimnames=list(connected_nodes, connected_nodes))
        adjacency_matrix[cbind(edge_dataframe$node_a, edge_dataframe$node_b)] <- 1
        adjacency_matrix[cbind(edge_dataframe$node_b, edge_dataframe$node_a)] <- 1
        set.seed(NETWORK_SEED)
        coordinate_matrix <- apply(sna::gplot.layout.fruchtermanreingold(adjacency_matrix, NULL), 2, function(x) (x - min(x)) / max(diff(range(x)), 1e-9))
    }
    isolate_index <- seq_along(isolated_nodes) - 1
    data.frame(
        node = c(connected_nodes, isolated_nodes),
        x    = c(coordinate_matrix[, 1], (isolate_index %% NETWORK_ISOLATE_ROW) / (NETWORK_ISOLATE_ROW - 1)),
        y    = c(coordinate_matrix[, 2], -0.15 - 0.08 * (isolate_index %/% NETWORK_ISOLATE_ROW)))
}

# Hub layout: each group in an angular sector (clockwise from the top, in NETWORK_GROUP_ORDER) proportional to its size. A group's
# connected nodes get a Fruchterman-Reingold layout on its own edges, centred at the inner radius; its unconnected nodes go on arcs
# at the outer radius (the inner one when the group has no connected node), a new arc further out whenever one is full.
# Returns node coordinates and group sectors
network_hub_layout <- function(group_dataframe, edge_dataframe) {
    stopifnot(setequal(unique(group_dataframe$group), NETWORK_GROUP_ORDER))
    connected_nodes <- union(edge_dataframe$node_a, edge_dataframe$node_b)
    sector_dataframe <- group_dataframe %>%
        dplyr::count(group, name='nr_nodes') %>%
        mutate(group=factor(group, levels=NETWORK_GROUP_ORDER)) %>%
        arrange(group) %>%
        mutate(group=as.character(group), weight=nr_nodes + NETWORK_SECTOR_GAP,
               end=cumsum(weight) / sum(weight) * 2 * pi, start=end - weight / sum(weight) * 2 * pi, mid=(start + end) / 2)
    polar <- function(radius, angle) cbind(radius * sin(angle), radius * cos(angle))
    layout_list <- lapply(seq_len(nrow(sector_dataframe)), function(i) {
        sector  <- sector_dataframe[i, ]
        members <- sort(group_dataframe$node[group_dataframe$group == sector$group])
        cluster <- members[members %in% connected_nodes]
        outside <- setdiff(members, cluster)
        result_list <- list()
        if (length(cluster) > 0) {
            if (length(cluster) == 1) {
                coordinate_matrix <- matrix(0, 1, 2)
            } else {
                group_edges <- edge_dataframe %>% filter(node_a %in% cluster, node_b %in% cluster)
                adjacency_matrix <- matrix(0, length(cluster), length(cluster), dimnames=list(cluster, cluster))
                adjacency_matrix[cbind(group_edges$node_a, group_edges$node_b)] <- 1
                adjacency_matrix[cbind(group_edges$node_b, group_edges$node_a)] <- 1
                set.seed(NETWORK_SEED)
                coordinate_matrix <- sna::gplot.layout.fruchtermanreingold(adjacency_matrix, NULL)
                coordinate_matrix <- sweep(coordinate_matrix, 2, colMeans(coordinate_matrix))
                coordinate_matrix <- coordinate_matrix / max(sqrt(rowSums(coordinate_matrix^2)), 1e-9) * NETWORK_CLUSTER_SCALE * sqrt(length(cluster)) / 2
            }
            centre <- polar(NETWORK_HUB_RADII[['inner']], sector$mid)
            result_list$cluster <- data.frame(node=cluster, x=coordinate_matrix[, 1] + centre[1], y=coordinate_matrix[, 2] + centre[2])
        }
        if (length(outside) > 0) {
            radius  <- ifelse(length(cluster) > 0, NETWORK_HUB_RADII[['outer']], NETWORK_HUB_RADII[['inner']])
            per_arc <- max(1, floor((sector$end - sector$start) * radius / NETWORK_ARC_SPACING) - 1)
            arc     <- (seq_along(outside) - 1) %/% per_arc
            result_list$outside <- bind_rows(lapply(split(outside, arc), function(arc_nodes) {
                arc_radius <- radius + NETWORK_ARC_SPACING * arc[match(arc_nodes[1], outside)]
                angles <- sector$mid + (seq_along(arc_nodes) - (length(arc_nodes) + 1) / 2) * NETWORK_ARC_SPACING / arc_radius
                data.frame(node=arc_nodes, x=polar(arc_radius, angles)[, 1], y=polar(arc_radius, angles)[, 2])
            }))
        }
        bind_rows(result_list) %>% mutate(group=sector$group)
    })
    list(layout=bind_rows(layout_list), sector=sector_dataframe)
}

# Network plot of the free layout
network_plot <- function(layout_dataframe, edge_dataframe, threshold, title, subtitle) {
    segment_dataframe <- edge_dataframe %>%
        left_join(layout_dataframe %>% dplyr::select(node_a=node, x, y), by='node_a') %>%
        left_join(layout_dataframe %>% dplyr::select(node_b=node, xend=x, yend=y), by='node_b')
    ggplot() +
        geom_segment(data=segment_dataframe, aes(x=x, y=y, xend=xend, yend=yend, linewidth=score), color='grey45', lineend='round') +
        geom_point(data=layout_dataframe, aes(x=x, y=y, color=color), shape=16, size=NETWORK_NODE_SIZE, show.legend=c(color=TRUE)) +
        ggrepel::geom_text_repel(data=layout_dataframe, aes(x=x, y=y, label=node), size=2.8, fontface='bold', box.padding=0.3, max.overlaps=Inf, seed=NETWORK_SEED) +
        scale_color_manual(values=NETWORK_NODE_COLORS, name=NULL, drop=FALSE) +
        scale_linewidth_continuous(range=c(0.3, 1.4), limits=c(threshold, 1), name='STRING score', guide=guide_legend(override.aes=list(shape=NA))) +
        labs(title=title, subtitle=subtitle) +
        theme_void() +
        theme(plot.title=element_text(face='bold', size=13), plot.subtitle=element_text(size=9), legend.position='right', plot.margin=margin(10, 10, 10, 10))
}

# Network plot of the hub layout: a soft hull per group (convex hull of a small circle around each node, rounded and expanded), the
# Mesendoderm hub box, one flat-headed repression edge per group from its hub-facing side to the hub, STRING edges and labelled nodes
network_hub_plot <- function(hub_list, layout_dataframe, edge_dataframe, threshold, title, subtitle) {

    # Hulls
    circle <- seq(0, 2 * pi, length.out=17)[-17]
    hull_dataframe <- bind_rows(lapply(split(layout_dataframe, layout_dataframe$group), function(members) {
        points <- data.frame(x=rep(members$x, each=16) + 0.45 * cos(circle), y=rep(members$y, each=16) + 0.45 * sin(circle))
        points[chull(points$x, points$y), ] %>% mutate(group=members$group[1])
    }))

    # Group labels, outside the group along the sector's mid-angle, and repression edges from the group's innermost point to the hub
    hub_border <- function(angle) c(NETWORK_HUB_BOX[1] / 2 * sin(angle), NETWORK_HUB_BOX[2] / 2 * cos(angle))
    group_dataframe <- bind_rows(lapply(seq_len(nrow(hub_list$sector)), function(i) {
        sector  <- hub_list$sector[i, ]
        members <- layout_dataframe %>% filter(group == sector$group)
        radii   <- sqrt(members$x^2 + members$y^2)
        start   <- (min(radii) - 0.75) * c(sin(sector$mid), cos(sector$mid))
        end     <- hub_border(sector$mid) * 1.15
        label   <- (max(radii) + 0.9) * c(sin(sector$mid), cos(sector$mid))
        data.frame(group=sector$group, x=start[1], y=start[2], xend=end[1], yend=end[2], label_x=label[1], label_y=label[2],
                   hjust=ifelse(abs(sin(sector$mid)) < 0.2, 0.5, ifelse(sin(sector$mid) > 0, 0, 1)))
    }))

    # Edge coordinates
    segment_dataframe <- edge_dataframe %>%
        left_join(layout_dataframe %>% dplyr::select(node_a=node, x, y), by='node_a') %>%
        left_join(layout_dataframe %>% dplyr::select(node_b=node, xend=x, yend=y), by='node_b')
    hub_polygon <- data.frame(x=NETWORK_HUB_BOX[1] / 2 * c(-1, 1, 1, -1), y=NETWORK_HUB_BOX[2] / 2 * c(-1, -1, 1, 1))

    # Plot
    ggplot() +
        ggforce::geom_shape(data=hull_dataframe, aes(x=x, y=y, group=group), fill=NETWORK_HULL_FILL, color=NA, radius=unit(4, 'mm'), expand=unit(1, 'mm')) +
        geom_text(data=group_dataframe, aes(x=label_x, y=label_y, label=group, hjust=hjust), size=3.4, fontface='italic', color='grey40') +
        geom_segment(data=group_dataframe, aes(x=x, y=y, xend=xend, yend=yend), color=NETWORK_REPRESSION, linewidth=0.7, arrow=arrow(angle=90, length=unit(0.1, 'inches'))) +
        geom_segment(data=segment_dataframe, aes(x=x, y=y, xend=xend, yend=yend, linewidth=score), color='grey50', lineend='round') +
        ggforce::geom_shape(data=hub_polygon, aes(x=x, y=y), fill=NETWORK_HUB_FILL, color=NA, radius=unit(2, 'mm')) +
        annotate('text', x=0, y=0, label=NETWORK_HUB_LABEL, size=4.2) +
        geom_point(data=layout_dataframe, aes(x=x, y=y, color=color), shape=16, size=NETWORK_HUB_NODE_SIZE, show.legend=c(color=TRUE)) +
        geom_text(data=layout_dataframe, aes(x=x, y=y, label=node), size=2.1, fontface='bold', color='black') +
        scale_color_manual(values=NETWORK_NODE_COLORS, name=NULL, drop=FALSE, guide=guide_legend(override.aes=list(size=5))) +
        scale_linewidth_continuous(range=c(0.3, 1.6), limits=c(threshold, 1), name='STRING score', guide=guide_legend(override.aes=list(shape=NA))) +
        coord_equal(clip='off') +
        scale_x_continuous(expand=expansion(add=3.5)) +
        labs(title=title, subtitle=subtitle) +
        theme_void() +
        theme(plot.title=element_text(face='bold', size=13), plot.subtitle=element_text(size=9), legend.position='right', plot.margin=margin(10, 10, 10, 10))
}

# Cytoscape XGMML, positions and styles in <graphics> blocks so it opens styled (y axis points down; do not re-run a layout).
# Optional extra nodes (node, x, y, shape, w, h, fill) and repression edges (node_a, node_b) are added for the hub version
network_xgmml <- function(layout_dataframe, edge_dataframe, threshold, scale, outfile, extra_node_dataframe=NULL, repression_dataframe=NULL) {
    xml_escape <- function(x) x %>% gsub('&', '&amp;', .) %>% gsub('<', '&lt;', .) %>% gsub('>', '&gt;', .) %>% gsub('"', '&quot;', .)
    att_line   <- function(name, value, type='string') glue('      <att name="{xml_escape(name)}" value="{xml_escape(as.character(value))}" type="{type}"/>')
    cyto_node_dataframe <- layout_dataframe %>%
        mutate(fill=unname(NETWORK_NODE_COLORS[as.character(color)]), shape='ELLIPSE', w=46, h=46) %>%
        bind_rows(extra_node_dataframe) %>%
        mutate(node_id=row_number(), px=round(x * scale, 1), py=round(-y * scale, 1))
    node_xml <- sapply(seq_len(nrow(cyto_node_dataframe)), function(i) {
        node <- cyto_node_dataframe[i, ]
        paste(c(
            glue('  <node id="{node$node_id}" label="{xml_escape(node$node)}">'),
            att_line('name', node$node),
            sapply(c('group', 'source', 'state', 'pluripotency', 'neuroectoderm', 'genes', 'comparisons', 'guides'), function(x) att_line(x, coalesce(as.character(node[[x]]), ''))),
            glue('    <graphics type="{node$shape}" h="{node$h}" w="{node$w}" x="{node$px}" y="{node$py}" fill="{node$fill}" width="0" outline="{node$fill}">'),
            att_line('NODE_LABEL', node$node),
            att_line('NODE_LABEL_FONT_SIZE', 10),
            att_line('NODE_LABEL_FONT_FACE', 'SansSerif.bold,plain,12'),
            '    </graphics>',
            '  </node>'), collapse='\n')
    })
    edge_xml <- sapply(seq_len(nrow(edge_dataframe)), function(i) {
        edge <- edge_dataframe[i, ]
        edge_label <- glue('{edge$node_a} (-) {edge$node_b}')
        paste(c(
            glue('  <edge id="{10000 + i}" label="{xml_escape(edge_label)}" source="{match(edge$node_a, cyto_node_dataframe$node)}" target="{match(edge$node_b, cyto_node_dataframe$node)}" cy:directed="0">'),
            att_line('name', edge_label),
            att_line('interaction', 'physical'),
            att_line('score', round(edge$score, 4), 'real'),
            att_line('gene_pairs', edge$gene_pairs),
            glue('    <graphics width="{round(1 + 4 * (edge$score - threshold) / (1 - threshold), 2)}" fill="#737373">'),
            att_line('EDGE_TARGET_ARROW_SHAPE', 'NONE'),
            att_line('EDGE_SOURCE_ARROW_SHAPE', 'NONE'),
            att_line('EDGE_STROKE_UNSELECTED_PAINT', '#737373'),
            '    </graphics>',
            '  </edge>'), collapse='\n')
    })
    repression_xml <- if (is.null(repression_dataframe)) character() else sapply(seq_len(nrow(repression_dataframe)), function(i) {
        edge <- repression_dataframe[i, ]
        edge_label <- glue('{edge$node_a} (represses) {edge$node_b}')
        paste(c(
            glue('  <edge id="{20000 + i}" label="{xml_escape(edge_label)}" source="{match(edge$node_a, cyto_node_dataframe$node)}" target="{match(edge$node_b, cyto_node_dataframe$node)}" cy:directed="1">'),
            att_line('name', edge_label),
            att_line('interaction', 'represses'),
            '    <graphics width="3" fill="#404040">',
            att_line('EDGE_TARGET_ARROW_SHAPE', 'T'),
            att_line('EDGE_SOURCE_ARROW_SHAPE', 'NONE'),
            att_line('EDGE_STROKE_UNSELECTED_PAINT', '#404040'),
            att_line('EDGE_TARGET_ARROW_UNSELECTED_PAINT', '#404040'),
            '    </graphics>',
            '  </edge>'), collapse='\n')
    })
    writeLines(c(
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        paste0('<graph label="Mesendoderm network" directed="0" xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:xlink="http://www.w3.org/1999/xlink" ',
               'xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:cy="http://www.cytoscape.org" xmlns="http://www.cs.rpi.edu/XGMML">'),
        node_xml, edge_xml, repression_xml, '</graph>'), outfile)
}

plot_network <- function(infiles, outfile, additional_params) {

    # Library
    library(ggplot2)

    # Parameters
    threshold <- as.numeric(additional_params[1])
    channels  <- additional_params[-1]
    stopifnot(length(channels) > 0, all(channels %in% STRING_CHANNELS))

    # Read
    node_dataframe  <- fread(infiles[grepl('-nodes.tsv', infiles)])
    edge_dataframe  <- fread(infiles[grepl('-edges.tsv', infiles)])
    group_dataframe <- fread(infiles[grepl('-node_groups.tsv', infiles)]) %>% dplyr::select(node, group)
    stopifnot(setequal(group_dataframe$node, node_dataframe$node))

    # Score from the chosen channels
    channel_matrix   <- as.matrix(edge_dataframe[, ..channels])
    noprior_matrix   <- pmax((channel_matrix - STRING_PRIOR) / (1 - STRING_PRIOR), 0)
    combined_noprior <- 1 - apply(1 - noprior_matrix, 1, prod)
    edge_dataframe$score      <- combined_noprior + STRING_PRIOR * (1 - combined_noprior)
    edge_dataframe$n_evidence <- rowSums(channel_matrix > 0)

    # Filter, keeping the best protein pair per gene pair
    edge_dataframe <- edge_dataframe %>%
        filter(n_evidence > 0, score >= threshold) %>%
        group_by(gene_a, gene_b) %>%
        slice_max(score, n=1, with_ties=FALSE) %>%
        ungroup()

    # Collapse gene edges to node edges: a multi-gene node takes the edges of all its genes, the best gene pair sets the score,
    # and nodes sharing a gene (TET1 and TET1/2/3) are not joined
    member_dataframe <- node_dataframe %>% dplyr::select(node, gene=genes) %>% separate_rows(gene, sep=';')
    member_list <- split(member_dataframe$gene, member_dataframe$node)
    edge_dataframe <- edge_dataframe %>%
        inner_join(member_dataframe %>% dplyr::select(gene_a=gene, node_a=node), by='gene_a', relationship='many-to-many') %>%
        inner_join(member_dataframe %>% dplyr::select(gene_b=gene, node_b=node), by='gene_b', relationship='many-to-many') %>%
        filter(!mapply(function(x, y) length(intersect(member_list[[x]], member_list[[y]])) > 0, node_a, node_b)) %>%
        mutate(first=pmin(node_a, node_b), second=pmax(node_a, node_b), node_a=first, node_b=second) %>%
        group_by(node_a, node_b) %>%
        arrange(desc(score)) %>%
        summarize(score=max(score), gene_pairs=paste(unique(paste(gene_a, gene_b, sep='-')), collapse=';'), .groups='drop')

    # Node annotations
    annotation_dataframe <- node_dataframe %>%
        left_join(group_dataframe, by='node') %>%
        mutate(color=factor(ifelse(pluripotency == 'down', 'Pluripotency down', 'Other'), levels=names(NETWORK_NODE_COLORS)))
    nr_isolated <- length(setdiff(node_dataframe$node, union(edge_dataframe$node_a, edge_dataframe$node_b)))
    title    <- glue('Mesendoderm network: {nrow(node_dataframe)} perturbations, {nrow(edge_dataframe)} edges')
    subtitle <- glue('STRING v12 physical, {paste(channels, collapse=" + ")} score >= {threshold}; {nr_isolated} without an edge; slash = combined perturbation')

    # Free layout
    free_dataframe <- network_free_layout(node_dataframe$node, edge_dataframe) %>% left_join(annotation_dataframe, by='node')
    gp <- network_plot(free_dataframe, edge_dataframe, threshold, title, subtitle)
    ggsave(gsub('.xgmml', '.pdf', outfile, fixed=TRUE), gp, width=14, height=10)
    ggsave(gsub('.xgmml', '.png', outfile, fixed=TRUE), gp, width=14, height=10, dpi=200, bg='white')

    # Hub layout
    hub_list <- network_hub_layout(group_dataframe, edge_dataframe)
    hub_dataframe <- hub_list$layout %>% dplyr::select(node, x, y) %>% left_join(annotation_dataframe, by='node')
    gp <- network_hub_plot(hub_list, hub_dataframe, edge_dataframe, threshold, title, subtitle)
    ggsave(gsub('.xgmml', '-hub.pdf', outfile, fixed=TRUE), gp, width=13, height=12)
    ggsave(gsub('.xgmml', '-hub.png', outfile, fixed=TRUE), gp, width=13, height=12, dpi=200, bg='white')

    # Export node and edge tables
    fwrite(free_dataframe, gsub('.xgmml', '-nodes.tsv', outfile, fixed=TRUE), sep='\t')
    fwrite(hub_dataframe, gsub('.xgmml', '-hub-nodes.tsv', outfile, fixed=TRUE), sep='\t')
    fwrite(edge_dataframe, gsub('.xgmml', '-edges.tsv', outfile, fixed=TRUE), sep='\t')

    # Write. The hub XGMML adds the Mesendoderm node, one node per group (at its sector's mid-angle, between the hub and the group)
    # and a repression edge from each group node to the hub
    group_node_dataframe <- hub_list$sector %>%
        transmute(node=group, group, x=(NETWORK_HUB_RADII[['inner']] - 2) * sin(mid), y=(NETWORK_HUB_RADII[['inner']] - 2) * cos(mid), shape='ROUNDRECT', w=nchar(group) * 8 + 20, h=26, fill='#d9d9d9')
    extra_node_dataframe <- bind_rows(data.frame(node=NETWORK_HUB_LABEL, group='hub', x=0, y=0, shape='ROUNDRECT', w=160, h=50, fill=NETWORK_HUB_FILL), group_node_dataframe)
    network_xgmml(hub_dataframe, edge_dataframe, threshold, 80, gsub('.xgmml', '-hub.xgmml', outfile, fixed=TRUE), extra_node_dataframe, data.frame(node_a=group_node_dataframe$node, node_b=NETWORK_HUB_LABEL))
    network_xgmml(free_dataframe, edge_dataframe, threshold, 600, outfile)
    print(glue('[plot_network] {paste(channels, collapse="+")} >= {threshold}: {nrow(edge_dataframe)} edges, {nr_isolated} unconnected nodes, {n_distinct(group_dataframe$group)} groups -> {outfile}'))

}

#######################################################
#######################################################
########## S9. Lineage asymmetry
#######################################################
#######################################################

#############################################
########## 1. Study focus
#############################################
# One row per series of the primed loss-of-function comparisons: lineage_polycomb when a comparison targets a Polycomb gene
# (ASYMMETRY_POLYCOMB_GENES) or the series' own GEO or PubMed titles match ASYMMETRY_FOCUS_PATTERN, other otherwise, unknown
# without titles. Titles only: abstracts and full texts mention differentiation almost everywhere, and PMC articles that only
# cite the accession are skipped. The rule never sees the GSEA results.

# Titles of a publication file's own GEO and PubMed records
read_publication_titles <- function(publication_file) {
    lines   <- readLines(publication_file, warn=FALSE)
    section <- cumsum(grepl('^## ', lines))
    headers <- c('', lines[grepl('^## ', lines)])[section + 1]
    titles  <- lines[grepl('^## (GEO|PubMed) ', headers) & grepl('^Title:', lines)]
    unique(sub('\\.$', '', trimws(sub('^Title:', '', titles))))
}

get_study_focus <- function(infiles, outfile) {

    # Split infiles
    comparison_file   <- infiles[grepl('primed_lof_comparisons.tsv', infiles)]
    publication_files <- infiles[grepl('-publications.txt', infiles)]

    # Targets and titles of each series
    match_terms <- function(x, pattern) ifelse(is.na(x), NA_character_, sapply(regmatches(x, gregexpr(pattern, x, ignore.case=TRUE, perl=TRUE)), function(y) paste(unique(tolower(y)), collapse=';')))
    result_dataframe <- fread(comparison_file) %>%
        group_by(series_key) %>%
        summarize(targets=paste(sort(unique(unlist(strsplit(target_genes, ';')))), collapse=';'), .groups='drop') %>%
        mutate(titles=sapply(series_key, function(x) {
            publication_file <- publication_files[basename(publication_files) == glue('archs4-{x}-publications.txt')]
            if (length(publication_file) != 1) return(NA_character_)
            paste(read_publication_titles(publication_file), collapse=' | ')
        })) %>%
        mutate(
            polycomb_target    = sapply(strsplit(targets, ';'), function(x) any(x %in% ASYMMETRY_POLYCOMB_GENES)),
            focus_terms        = match_terms(titles, ASYMMETRY_FOCUS_PATTERN),
            pluripotency_terms = match_terms(titles, ASYMMETRY_PLURIPOTENCY_PATTERN),
            focus              = case_when(polycomb_target | coalesce(focus_terms != '', FALSE) ~ 'lineage_polycomb', is.na(titles) ~ 'unknown', TRUE ~ 'other'),
            pluripotency_title = coalesce(pluripotency_terms != '', FALSE)) %>%
        dplyr::select(series_key, focus, polycomb_target, focus_terms, pluripotency_title, pluripotency_terms, targets, titles) %>%
        arrange(focus, series_key)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')
    print(glue('[get_study_focus] {nrow(result_dataframe)} series: {paste(names(table(result_dataframe$focus)), table(result_dataframe$focus), collapse=", ")}; {sum(result_dataframe$pluripotency_title)} with pluripotency titles -> {outfile}'))

}

#############################################
########## 2. Matched null sets
#############################################
# ASYMMETRY_NULL_NR_SETS random sets per lineage_stage_v18 lineage set, each gene of the set replaced by a gene from the same
# bin of hESC baseline expression (log2 mean TPM + 1 of ESC_1 and ESC_2) x cross-comparison variance (variance of the shrunken
# log2 fold change over the comparisons, genes ranked in at least ASYMMETRY_MIN_RANKED_FRACTION of them), each covariate cut
# into ASYMMETRY_NULL_BINS quantile bins. Genes of any lineage_stage_v18 set never enter a null set; set genes without both
# covariates are left out of the template. additional_params: the excluded comparisons. A -qc.tsv beside the outfile compares
# the covariates of each lineage set with its nulls.
build_matched_null_sets <- function(infiles, outfile, additional_params) {

    # Parameters
    excluded_comparisons <- additional_params

    # Split infiles
    comparison_file <- infiles[grepl('primed_lof_comparisons.tsv', infiles)]
    expression_file <- infiles[grepl('merged_expression.tsv', infiles)]
    geneset_file    <- infiles[grepl('lineage_stage_v18-gene_sets.tsv', infiles)]
    deseq_files     <- infiles[grepl('-deseq2.tsv', infiles)]

    # DESeq2 tables of the comparisons, without the excluded ones
    comparison_ids <- fread(comparison_file) %>% filter(!comparison_id %in% excluded_comparisons) %>% pull(comparison_id)
    deseq_files <- deseq_files[match(glue('archs4-{comparison_ids}-deseq2.tsv'), basename(deseq_files))]
    stopifnot(!anyNA(deseq_files))

    # Cross-comparison variance, over the genes each comparison ranks (a symbol and a shrunken fold change)
    variance_dataframe <- rbindlist(lapply(deseq_files, function(x) fread(x, select=c('gene_id', 'gene_name', 'lfcShrunk')))) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(lfcShrunk)) %>%
        group_by(gene_id) %>%
        summarize(nr_ranked=n(), lfc_variance=var(lfcShrunk), .groups='drop') %>%
        filter(nr_ranked >= ASYMMETRY_MIN_RANKED_FRACTION * length(deseq_files), lfc_variance > 0)

    # hESC baseline expression
    baseline_dataframe <- fread(expression_file) %>%
        filter(sample %in% c('ESC_1', 'ESC_2')) %>%
        group_by(gene_id) %>%
        summarize(baseline=log2(mean(tpm) + 1), .groups='drop')

    # Covariate bins, over every gene with both covariates; the pool leaves out all lineage_stage_v18 genes
    geneset_dataframe   <- fread(geneset_file)
    covariate_dataframe <- inner_join(baseline_dataframe, variance_dataframe, by='gene_id') %>%
        mutate(bin=paste(ntile(baseline, ASYMMETRY_NULL_BINS), ntile(log10(lfc_variance), ASYMMETRY_NULL_BINS), sep='_'))
    pool_dataframe <- covariate_dataframe %>% filter(!gene_id %in% geneset_dataframe$gene_id)
    pool_list <- split(pool_dataframe$gene_id, pool_dataframe$bin)

    # Null sets
    set.seed(ASYMMETRY_SEED)
    null_dataframe <- rbindlist(lapply(ASYMMETRY_TEMPLATE_SETS, function(template) {
        bin_dataframe <- covariate_dataframe %>%
            filter(gene_id %in% geneset_dataframe$gene_id[geneset_dataframe$set_name == template]) %>%
            dplyr::count(bin)
        stopifnot(all(bin_dataframe$n <= lengths(pool_list[bin_dataframe$bin])))
        rbindlist(lapply(seq_len(ASYMMETRY_NULL_NR_SETS), function(i) {
            genes <- unlist(lapply(seq_len(nrow(bin_dataframe)), function(j) {
                pool <- pool_list[[bin_dataframe$bin[j]]]
                pool[sample.int(length(pool), bin_dataframe$n[j])]
            }))
            data.table(template=template, set_name=sprintf('Null_%s_%04d', template, i), gene_id=genes)
        }))
    }))

    # Covariates of each lineage set and its nulls
    qc_dataframe <- bind_rows(
        geneset_dataframe %>% filter(set_name %in% ASYMMETRY_TEMPLATE_SETS) %>% transmute(template=set_name, set_name, gene_id),
        null_dataframe) %>%
        left_join(covariate_dataframe, by='gene_id') %>%
        group_by(template, type=ifelse(set_name == template, 'lineage_set', 'null'), set_name) %>%
        summarize(nr_genes=n(), nr_with_covariates=sum(!is.na(bin)), baseline=mean(baseline, na.rm=TRUE), log10_variance=mean(log10(lfc_variance), na.rm=TRUE), .groups='drop') %>%
        group_by(template, type) %>%
        summarize(nr_sets=n(), nr_genes=median(nr_genes), nr_with_covariates=median(nr_with_covariates), baseline=mean(baseline), log10_variance=mean(log10_variance), .groups='drop')

    # Write
    fwrite(null_dataframe, outfile, sep='\t')
    fwrite(qc_dataframe, sub('.tsv$', '-qc.tsv', outfile), sep='\t')
    print(glue('[build_matched_null_sets] {length(deseq_files)} comparisons; {nrow(covariate_dataframe)} genes with both covariates, {nrow(pool_dataframe)} in the pool; {n_distinct(null_dataframe$set_name)} null sets -> {outfile}'))

}

#############################################
########## 3. Null set scoring
#############################################
# NES of the four lineage sets and their matched null sets in one comparison, on run_lineage_gsea's ranking and gene mapping.
# fgseaSimple, so all sets share one set of permutations; the lineage sets are scored again here rather than read from
# run_lineage_gsea, so they and their nulls are normalized alike.
score_matched_null_sets <- function(infiles, outfile) {

    # Library
    library(fgsea)

    # Split infiles
    deseq_file    <- infiles[grepl('-deseq2.tsv', infiles)]
    null_file     <- infiles[grepl('-null_sets.tsv', infiles)]
    geneset_file  <- infiles[grepl('lineage_stage_v18-gene_sets.tsv', infiles)]
    comparison_id <- sub('^archs4-(.*)-null_scores.tsv$', '\\1', basename(outfile))

    # Ranked gene list, as in run_lineage_gsea
    id_dataframe <- fread(deseq_file) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(lfcShrunk))
    de_dataframe <- id_dataframe %>%
        arrange(pvalue) %>%
        distinct(gene_name, .keep_all=TRUE)
    gene_list <- sort(setNames(de_dataframe$lfcShrunk, de_dataframe$gene_name), decreasing=TRUE)

    # Lineage and null sets, mapped to this comparison's ranked symbols by gene_id
    set_dataframe <- bind_rows(
        fread(geneset_file) %>% filter(set_name %in% ASYMMETRY_TEMPLATE_SETS) %>% transmute(template=set_name, set_name, gene_id),
        fread(null_file)) %>%
        inner_join(id_dataframe %>% dplyr::select(gene_id, ranked_gene=gene_name), by='gene_id') %>%
        filter(ranked_gene %in% names(gene_list)) %>%
        distinct(template, set_name, ranked_gene)

    # GSEA
    set.seed(GSEA_SEED)
    result_dataframe <- fgseaSimple(split(set_dataframe$ranked_gene, set_dataframe$set_name), gene_list, nperm=ASYMMETRY_NPERM, minSize=GSEA_MIN_SIZE, maxSize=GSEA_MAX_SIZE) %>%
        as.data.table() %>%
        transmute(comparison_id=comparison_id, template=set_dataframe$template[match(pathway, set_dataframe$set_name)], set_name=pathway, size, ES, NES) %>%
        arrange(template, set_name)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')
    print(glue('[score_matched_null_sets] {comparison_id}: {length(gene_list)} ranked genes, {nrow(result_dataframe)} sets scored -> {outfile}'))

}

#############################################
########## 4. Tests
#############################################
# The pre-specified tests of ASYMMETRY_SETS a vs b, two-sided, one row each in the outfile (step, analysis, test, n
# comparisons, n series, effect size with 95% CI, p-value, note). Observed NES and padj are run_lineage_gsea's, the four
# lineage sets BH-adjusted together within a comparison as in get_network_nodes; a set is up at NES > nes_cutoff and padj <
# padj_cutoff. The primary analysis leaves out the excluded comparisons and any comparison missing either NES.
#   1. Wilcoxon signed-rank of NES a - NES b (Hodges-Lehmann pseudomedian), plus each set's NES against 0
#   2. Exact McNemar on the discordant up calls (conditional odds ratio a-only / b-only)
#   3. a. Both, one value per series (mean difference; series with more a-only than b-only comparisons, and the reverse)
#      b. Mixed models: NES a - NES b ~ 1 + (1 | series), and up ~ lineage + (1 | comparison) + (1 | series)
#   4. Matched null sets: median NES of each set, and median NES a - NES b, against the same statistic over the matched nulls
#      (series-bootstrap CI of observed - null median), and signed-rank on each comparison's NES z-scored against its nulls
#   5. 1 within the study-focus strata
#   6. 1 without the SOX4/SOX11 comparisons
#   Sensitivity: 1 and 2 with every comparison, 2 over ASYMMETRY_GRID, and 1 and 2 leaving out one series at a time
# additional_params: nes_cutoff, padj_cutoff, then the excluded comparisons. Beside the outfile: -comparisons.tsv (one row
# per comparison) and -leave_one_series_out.tsv.

# Wilcoxon signed-rank test against 0 (normal approximation), with the Hodges-Lehmann pseudomedian and its 95% CI
asymmetry_signed_rank <- function(x) {
    x <- x[!is.na(x)]
    test <- wilcox.test(x, mu=0, conf.int=TRUE, exact=FALSE)
    list(n=length(x), estimate=unname(test$estimate), ci_low=test$conf.int[1], ci_high=test$conf.int[2], p_value=test$p.value)
}

# Exact McNemar test (binomial on the a-only out of the discordant pairs), with the conditional odds ratio a-only / b-only and
# its exact 95% CI
asymmetry_mcnemar <- function(a_up, b_up) {
    a_only <- sum(a_up & !b_up)
    b_only <- sum(!a_up & b_up)
    test <- binom.test(a_only, a_only + b_only)
    list(n=length(a_up), a_only=a_only, b_only=b_only, estimate=a_only / b_only, ci_low=test$conf.int[1] / (1 - test$conf.int[1]), ci_high=test$conf.int[2] / (1 - test$conf.int[2]), p_value=test$p.value)
}

# Observed statistic (median over comparisons) against the same statistic over the matched null sets (columns of null).
# Two-sided empirical p; estimate = observed - median null statistic, with a 95% CI from resampling series
asymmetry_null_test <- function(observed, null, series) {
    null_statistic <- colMedians(null, na.rm=TRUE)
    statistic <- median(observed)
    p_upper <- (1 + sum(null_statistic >= statistic)) / (1 + length(null_statistic))
    p_lower <- (1 + sum(null_statistic <= statistic)) / (1 + length(null_statistic))
    series_rows <- split(seq_along(series), series)
    set.seed(ASYMMETRY_SEED)
    bootstrap <- replicate(ASYMMETRY_NR_BOOTSTRAP, {
        rows <- unlist(series_rows[sample.int(length(series_rows), replace=TRUE)], use.names=FALSE)
        median(observed[rows]) - median(colMedians(null[rows, , drop=FALSE], na.rm=TRUE))
    })
    list(statistic=statistic, null_median=median(null_statistic), null_low=unname(quantile(null_statistic, 0.025)), null_high=unname(quantile(null_statistic, 0.975)),
         estimate=statistic - median(null_statistic), ci_low=unname(quantile(bootstrap, 0.025)), ci_high=unname(quantile(bootstrap, 0.975)), p_value=min(1, 2 * min(p_upper, p_lower)))
}

test_lineage_asymmetry <- function(infiles, outfile, additional_params) {

    # Library
    library(lme4)
    library(matrixStats)

    # Parameters
    nes_cutoff           <- as.numeric(additional_params[1])
    padj_cutoff          <- as.numeric(additional_params[2])
    excluded_comparisons <- additional_params[-(1:2)]

    # Split infiles
    comparison_file <- infiles[grepl('primed_lof_comparisons.tsv', infiles)]
    focus_file      <- infiles[grepl('-study_focus.tsv', infiles)]
    lineage_files   <- infiles[grepl('-lineage_gsea.tsv', infiles)]
    null_files      <- infiles[grepl('-null_scores.tsv', infiles)]
    set_a <- ASYMMETRY_SETS[['a']]
    set_b <- ASYMMETRY_SETS[['b']]

    # Comparisons, with their study focus
    comparison_dataframe <- fread(comparison_file) %>%
        left_join(fread(focus_file) %>% dplyr::select(series_key, focus, pluripotency_title), by='series_key') %>%
        mutate(excluded=comparison_id %in% excluded_comparisons)

    # Observed NES and padj, the four sets BH-adjusted together within a comparison
    lineage_dataframe <- rbindlist(lapply(comparison_dataframe$comparison_id, function(x) {
        lineage_file <- lineage_files[basename(lineage_files) == glue('archs4-{x}-lineage_gsea.tsv')]
        stopifnot(length(lineage_file) == 1)
        fread(lineage_file, select=c('collection', 'ID', 'NES', 'pvalue')) %>%
            filter(collection == 'lineage_stage_v18', ID %in% ASYMMETRY_TEMPLATE_SETS) %>%
            mutate(comparison_id=x)
    })) %>%
        filter(!is.na(pvalue), !is.na(NES)) %>%
        group_by(comparison_id) %>%
        mutate(padj=p.adjust(pvalue, method='BH')) %>%
        ungroup()

    # One row per comparison: a and b NES, padj and calls, and the difference
    call_up <- function(nes, padj, nes_cutoff, padj_cutoff) coalesce(nes > nes_cutoff & padj < padj_cutoff, FALSE)
    all_dataframe <- comparison_dataframe %>%
        left_join(lineage_dataframe %>% filter(ID == set_a) %>% dplyr::select(comparison_id, nes_a=NES, padj_a=padj), by='comparison_id') %>%
        left_join(lineage_dataframe %>% filter(ID == set_b) %>% dplyr::select(comparison_id, nes_b=NES, padj_b=padj), by='comparison_id') %>%
        filter(!is.na(nes_a), !is.na(nes_b)) %>%
        mutate(diff=nes_a - nes_b, a_up=call_up(nes_a, padj_a, nes_cutoff, padj_cutoff), b_up=call_up(nes_b, padj_b, nes_cutoff, padj_cutoff))
    primary_dataframe <- all_dataframe %>% filter(!excluded)

    # Table rows
    rows <- list()
    add_row <- function(step, analysis, test, dataframe, estimate_type, result, note='') {
        rows[[length(rows) + 1]] <<- data.table(step=step, analysis=as.character(analysis), test=test, n=nrow(dataframe), n_series=n_distinct(dataframe$series_key), estimate_type=as.character(estimate_type),
                                                estimate=result$estimate, ci_low=result$ci_low, ci_high=result$ci_high, p_value=result$p_value, note=as.character(note))
    }
    signed_rank_label <- glue('HL pseudomedian NES {set_a} - {set_b}')
    mcnemar_label     <- glue('odds ratio {set_a}-only / {set_b}-only up')
    mcnemar_note      <- function(x) glue('{x$a_only} {set_a}-only vs {x$b_only} {set_b}-only')

    # 1. Signed-rank, and each set against 0
    add_row('1', 'primary', 'Wilcoxon signed-rank', primary_dataframe, signed_rank_label, asymmetry_signed_rank(primary_dataframe$diff))
    add_row('1', glue('{set_a} alone'), 'Wilcoxon signed-rank', primary_dataframe, glue('HL pseudomedian NES {set_a}'), asymmetry_signed_rank(primary_dataframe$nes_a))
    add_row('1', glue('{set_b} alone'), 'Wilcoxon signed-rank', primary_dataframe, glue('HL pseudomedian NES {set_b}'), asymmetry_signed_rank(primary_dataframe$nes_b))

    # 2. McNemar
    mcnemar_result <- asymmetry_mcnemar(primary_dataframe$a_up, primary_dataframe$b_up)
    add_row('2', glue('primary (NES > {nes_cutoff}, padj < {padj_cutoff})'), 'exact McNemar', primary_dataframe, mcnemar_label, mcnemar_result, mcnemar_note(mcnemar_result))

    # 3a. One value per series
    series_dataframe <- primary_dataframe %>%
        group_by(series_key) %>%
        summarize(diff=mean(diff), balance=sum(a_up & !b_up) - sum(!a_up & b_up), .groups='drop')
    add_row('3a', 'series means', 'Wilcoxon signed-rank', primary_dataframe, glue('HL pseudomedian of series-mean NES {set_a} - {set_b}'), asymmetry_signed_rank(series_dataframe$diff))
    series_result <- asymmetry_mcnemar(series_dataframe$balance > 0, series_dataframe$balance < 0)
    add_row('3a', 'series calls', 'exact binomial (McNemar per series)', primary_dataframe, glue('odds ratio series {set_a}-favoured / {set_b}-favoured'), series_result,
            glue('{series_result$a_only} series with more {set_a}-only, {series_result$b_only} with more {set_b}-only'))

    # 3b. Mixed models, series as a random effect
    fit_1 <- lmer(diff ~ 1 + (1 | series_key), data=primary_dataframe, REML=FALSE)
    fit_0 <- lmer(diff ~ 0 + (1 | series_key), data=primary_dataframe, REML=FALSE)
    lmm_ci <- tryCatch(confint(fit_1, parm='(Intercept)', method='profile', quiet=TRUE), error=function(e) confint(fit_1, parm='(Intercept)', method='Wald'))
    add_row('3b', 'mixed model', 'LMM diff ~ 1 + (1|series), likelihood-ratio', primary_dataframe, glue('mean NES {set_a} - {set_b}'),
            list(estimate=unname(fixef(fit_1)[1]), ci_low=lmm_ci[1], ci_high=lmm_ci[2], p_value=anova(fit_0, fit_1)$`Pr(>Chisq)`[2]),
            glue('series SD {signif(attr(VarCorr(fit_1)$series_key, "stddev"), 3)}, residual SD {signif(sigma(fit_1), 3)}; profile CI'))
    long_dataframe <- primary_dataframe %>%
        dplyr::select(comparison_id, series_key, a_up, b_up) %>%
        pivot_longer(c(a_up, b_up), names_to='lineage', values_to='up') %>%
        mutate(lineage=factor(lineage, levels=c('b_up', 'a_up')))
    fit_glmm <- glmer(up ~ lineage + (1 | comparison_id) + (1 | series_key), data=long_dataframe, family=binomial, control=glmerControl(optimizer='bobyqa'))
    glmm_coefficients <- summary(fit_glmm)$coefficients['lineagea_up', ]
    add_row('3b', 'mixed model', 'GLMM up ~ lineage + (1|comparison) + (1|series), Wald', primary_dataframe, glue('odds ratio up, {set_a} vs {set_b}'),
            list(estimate=exp(glmm_coefficients[['Estimate']]), ci_low=exp(glmm_coefficients[['Estimate']] - 1.96 * glmm_coefficients[['Std. Error']]),
                 ci_high=exp(glmm_coefficients[['Estimate']] + 1.96 * glmm_coefficients[['Std. Error']]), p_value=glmm_coefficients[['Pr(>|z|)']]),
            glue('singular fit: {isSingular(fit_glmm)}'))

    # 4. Matched null sets, over the primary comparisons
    null_dataframe <- rbindlist(lapply(null_files, fread)) %>% filter(comparison_id %in% primary_dataframe$comparison_id)
    null_matrix <- function(x) {
        wide_dataframe <- dcast(null_dataframe[template == x & set_name != template], comparison_id ~ set_name, value.var='NES')
        as.matrix(wide_dataframe[match(score_dataframe$comparison_id, wide_dataframe$comparison_id), -1])
    }
    score_dataframe <- primary_dataframe %>%
        dplyr::select(comparison_id, series_key) %>%
        inner_join(null_dataframe[set_name == template & template == set_a, .(comparison_id, fgsea_nes_a=NES)], by='comparison_id') %>%
        inner_join(null_dataframe[set_name == template & template == set_b, .(comparison_id, fgsea_nes_b=NES)], by='comparison_id')
    null_a <- null_matrix(set_a)
    null_b <- null_matrix(set_b)
    stopifnot(identical(sub('.*_', '', colnames(null_a)), sub('.*_', '', colnames(null_b))))
    score_dataframe <- score_dataframe %>%
        mutate(z_a=(fgsea_nes_a - rowMeans(null_a, na.rm=TRUE)) / rowSds(null_a, na.rm=TRUE), z_b=(fgsea_nes_b - rowMeans(null_b, na.rm=TRUE)) / rowSds(null_b, na.rm=TRUE), z_diff=z_a - z_b)
    null_rows <- list(list(set_a, score_dataframe$fgsea_nes_a, null_a), list(set_b, score_dataframe$fgsea_nes_b, null_b), list(glue('{set_a} - {set_b}'), score_dataframe$fgsea_nes_a - score_dataframe$fgsea_nes_b, null_a - null_b))
    nes_correlation <- cor(score_dataframe$fgsea_nes_a, primary_dataframe$nes_a[match(score_dataframe$comparison_id, primary_dataframe$comparison_id)])
    for (x in null_rows) {
        result <- asymmetry_null_test(x[[2]], x[[3]], score_dataframe$series_key)
        add_row('4', glue('{x[[1]]} vs matched null'), 'empirical, matched null sets', score_dataframe, glue('median NES {x[[1]]}, observed - null'), result,
                glue('observed median {signif(result$statistic, 3)}; null median {signif(result$null_median, 3)} (95% {signif(result$null_low, 3)} to {signif(result$null_high, 3)}); {ncol(x[[3]])} null sets; series-bootstrap CI'))
    }
    add_row('4', glue('{set_a} z vs matched null'), 'Wilcoxon signed-rank', score_dataframe, glue('HL pseudomedian null-z {set_a}'), asymmetry_signed_rank(score_dataframe$z_a))
    add_row('4', glue('{set_b} z vs matched null'), 'Wilcoxon signed-rank', score_dataframe, glue('HL pseudomedian null-z {set_b}'), asymmetry_signed_rank(score_dataframe$z_b))
    add_row('4', glue('{set_a} - {set_b} z vs matched null'), 'Wilcoxon signed-rank', score_dataframe, glue('HL pseudomedian null-z {set_a} - {set_b}'), asymmetry_signed_rank(score_dataframe$z_diff),
            glue('fgseaSimple vs run_lineage_gsea {set_a} NES r = {round(nes_correlation, 3)}'))

    # 5. Study-focus strata
    strata <- list(other=primary_dataframe %>% filter(focus == 'other'),
                   lineage_polycomb=primary_dataframe %>% filter(focus == 'lineage_polycomb'),
                   `other, no pluripotency title`=primary_dataframe %>% filter(focus == 'other', !pluripotency_title))
    for (x in names(strata)) add_row('5', glue('study focus: {x}'), 'Wilcoxon signed-rank', strata[[x]], signed_rank_label, asymmetry_signed_rank(strata[[x]]$diff))

    # 6. Without SOX4/SOX11
    sox_dataframe <- primary_dataframe %>% filter(!sapply(strsplit(target_genes, ';'), function(x) any(x %in% c('SOX4', 'SOX11'))))
    add_row('6', 'without SOX4/SOX11', 'Wilcoxon signed-rank', sox_dataframe, signed_rank_label, asymmetry_signed_rank(sox_dataframe$diff),
            glue('{nrow(primary_dataframe) - nrow(sox_dataframe)} SOX4/SOX11 comparisons removed'))

    # Sensitivity: every comparison, the threshold grid, and leaving out one series at a time
    add_row('S', 'every comparison', 'Wilcoxon signed-rank', all_dataframe, signed_rank_label, asymmetry_signed_rank(all_dataframe$diff), glue('{sum(all_dataframe$excluded)} excluded comparisons kept'))
    all_result <- asymmetry_mcnemar(all_dataframe$a_up, all_dataframe$b_up)
    add_row('S', 'every comparison', 'exact McNemar', all_dataframe, mcnemar_label, all_result, mcnemar_note(all_result))
    for (i in seq_len(nrow(ASYMMETRY_GRID))) {
        grid_result <- with(primary_dataframe, asymmetry_mcnemar(call_up(nes_a, padj_a, ASYMMETRY_GRID$nes[i], ASYMMETRY_GRID$padj[i]), call_up(nes_b, padj_b, ASYMMETRY_GRID$nes[i], ASYMMETRY_GRID$padj[i])))
        add_row('S', glue('threshold NES > {ASYMMETRY_GRID$nes[i]}, padj < {ASYMMETRY_GRID$padj[i]}'), 'exact McNemar', primary_dataframe, mcnemar_label, grid_result, mcnemar_note(grid_result))
    }
    loso_dataframe <- rbindlist(lapply(sort(unique(primary_dataframe$series_key)), function(x) {
        subset_dataframe <- primary_dataframe %>% filter(series_key != x)
        signed_rank_result <- asymmetry_signed_rank(subset_dataframe$diff)
        loso_mcnemar_result <- asymmetry_mcnemar(subset_dataframe$a_up, subset_dataframe$b_up)
        data.table(left_out=x, n=nrow(subset_dataframe), signed_rank_estimate=signed_rank_result$estimate, signed_rank_p=signed_rank_result$p_value,
                   mcnemar_estimate=loso_mcnemar_result$estimate, mcnemar_p=loso_mcnemar_result$p_value)
    }))
    for (x in c('signed_rank', 'mcnemar')) {
        estimates <- loso_dataframe[[glue('{x}_estimate')]]
        p_values  <- loso_dataframe[[glue('{x}_p')]]
        add_row('S', 'leave one series out', ifelse(x == 'signed_rank', 'Wilcoxon signed-rank', 'exact McNemar'), primary_dataframe, ifelse(x == 'signed_rank', signed_rank_label, mcnemar_label),
                list(estimate=median(estimates), ci_low=min(estimates), ci_high=max(estimates), p_value=max(p_values)),
                glue('estimate = median over {nrow(loso_dataframe)} leave-outs, CI = their range, p = the largest (left out {loso_dataframe$left_out[which.max(p_values)]}); smallest p {signif(min(p_values), 3)}'))
    }

    # Write
    result_dataframe <- rbindlist(rows)
    fwrite(result_dataframe, outfile, sep='\t')
    fwrite(all_dataframe %>% left_join(score_dataframe %>% dplyr::select(-series_key), by='comparison_id'), sub('.tsv$', '-comparisons.tsv', outfile), sep='\t')
    fwrite(loso_dataframe, sub('.tsv$', '-leave_one_series_out.tsv', outfile), sep='\t')
    print(glue('[test_lineage_asymmetry] {nrow(primary_dataframe)} primary comparisons from {n_distinct(primary_dataframe$series_key)} series; {nrow(result_dataframe)} tests -> {outfile}'))

}
