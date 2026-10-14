#################################################################
#################################################################
############### TF-PerturbSeq - bulk RNA-Seq - R Support #################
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
# suppressPackageStartupMessages(require(tximport))
# suppressPackageStartupMessages(require(DESeq2))
# suppressPackageStartupMessages(require(GenomicFeatures))

#############################################
########## 2. Shared helpers
#############################################

# Transcript->gene mapping for tximport, read from tx2gene_file (passed in via infiles by
# pipeline-bulk-rnaseq.py's mergeExpression/mergeExpressionExtra - see salmon_index_tx2gene
# there) rather than each merge_expression* function independently building one from an
# Ensembl EnsDb (AH109606). AH109606 only covers Ensembl's own canonical transcript set, which
# is narrower than the actual GENCODE v49 annotation that salmon_index_v49_decoy - the one
# Salmon index every sample (main + extras) is quantified against - was built from, and silently
# undercounts genes with GENCODE-only isoforms (e.g. NANOG: 4 EnsDb transcripts vs 6 real GENCODE
# transcripts). tx2gene_file itself keeps versioned IDs (ENST*.N/ENSG*.N), matching the raw
# GENCODE FASTA headers it was derived from; versions are stripped here since ignoreTxVersion=TRUE
# in tximport() only strips them from the quantification files' own transcript IDs, not from
# tx2gene's.
read_tx2gene <- function(tx2gene_file) {
    fread(tx2gene_file) %>%
        mutate(tx_id = gsub('\\..*', '', transcript_id), gene_id = gsub('\\..*', '', gene_id)) %>%
        distinct(tx_id, .keep_all = TRUE) %>%
        dplyr::select(tx_id, gene_id)
}

# gene_id -> gene_name/gene_biotype lookup, called by run_differential_expression() (once per
# comparison). Parses 'gene' feature rows directly from the local copy of the same GENCODE v49
# annotation (gencode.v49.annotation.gtf.gz) that salmon_index_v49_decoy - the index every
# sample here was quantified against - was itself built from, rather than querying
# AnnotationHub's AH109606 (Ensembl 109): that EnsDb covers a narrower transcript set than the
# actual GENCODE annotation and silently undercounts genes with GENCODE-only isoforms (e.g.
# NANOG: 4 EnsDb transcripts vs 6 real GENCODE transcripts - see merge_expression_extra()'s
# read_tx2gene() comment for the same issue on the tx2gene side). gene_id is version-stripped
# to match the unversioned IDs read_tx2gene() produces and DESeq2 dds row names use.
get_gene_annotations <- function() {
    gtf_file <- '/home/torred1/pipelines/tf-perturbseq/data/bulk-rnaseq/rawdata/salmon/gencode.v49.annotation.gtf.gz'

    gene_lines <- fread(cmd = glue("zcat {gtf_file} | awk -F'\t' '$3 == \"gene\"'"),
                         header = FALSE, sep = '\t', quote = '')

    extract_attr <- function(attributes, key) {
        gsub(glue('.*{key} "([^"]+)".*'), '\\1', attributes)
    }

    tibble(
        gene_id      = gsub('\\..*', '', extract_attr(gene_lines$V9, 'gene_id')),
        gene_name    = extract_attr(gene_lines$V9, 'gene_name'),
        gene_biotype = extract_attr(gene_lines$V9, 'gene_type')
    )
}

#######################################################
#######################################################
########## S0bis. Resolve GEO/SRA sample metadata (extra datasets)
#######################################################
#######################################################

#############################################
########## 1. GSM -> SRX -> per-run fastq URL/md5/layout
#############################################

# Deterministic ENA fastq URL builder (SRR-length-based path convention), used only as a
# fallback when ENA filereport's own fastq_ftp field is blank (run not yet mirrored to
# ENA). mate is '1'/'2' for paired-end, or NA for single-end (per PRC1_KD/EZH2_KO's actual
# single-end URLs, which have NO mate suffix at all: .../SRR3090630/SRR3090630.fastq.gz,
# not ..._.fastq.gz).
ena_fastq_url <- function(run_accession, mate = NA_character_) {
    sub6  <- substr(run_accession, 1, 6)
    extra <- nchar(run_accession) - 9
    subdir <- if (extra > 0) {
        tail_digits <- substr(run_accession, nchar(run_accession) - extra + 1, nchar(run_accession))
        paste0(formatC(as.integer(tail_digits), width = 3, format = 'd', flag = '0'), '/')
    } else ''
    mate_suffix <- if (is.na(mate) || mate == '') '' else paste0('_', mate)
    glue('https://ftp.sra.ebi.ac.uk/vol1/fastq/{sub6}/{subdir}{run_accession}/{run_accession}{mate_suffix}.fastq.gz')
}

# GSM -> SRX experiment accession, via GEO's plain-text sample page
get_srx_id <- function(gsm_id) {
    url <- glue('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm_id}&targ=self&form=text&view=quick')
    acc_text <- tryCatch(readLines(url, warn = FALSE), error = function(e) NULL)
    if (is.null(acc_text)) return(NA_character_)
    relation_line <- grep('!Sample_relation = SRA:', acc_text, value = TRUE)
    if (length(relation_line) == 0) return(NA_character_)
    sub('.*term=(SRX[0-9]+).*', '\\1', relation_line[1])
}

# One SRX's worth of SRA run(s) from the ENA filereport API (result=read_run returns one row
# per SRA run - the multi-run-per-GSM case, e.g. TET_TKO's 4-33 runs/GSM). NOTE: ENA's
# filereport 'accession' parameter does NOT support multiple comma-separated (or repeated)
# accessions for a single request - confirmed live: such a request returns HTTP 200 with a
# header row and zero data rows, no error. So this is deliberately called once per SRX
# rather than batched, even though it means N calls per dataset instead of 1.
get_ena_runs <- function(srx_id) {
    ena_url <- glue(
        'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={srx_id}',
        '&result=read_run&fields=experiment_accession,run_accession,fastq_ftp,fastq_md5,library_layout',
        '&format=tsv'
    )
    fread(ena_url, colClasses = 'character')
}

# One dataset's worth of GSM->SRX resolution (N acc.cgi GETs, one per GSM - GEO has no
# batch endpoint for this) followed by N per-SRX ENA filereport calls (see get_ena_runs() -
# ENA has no batch endpoint for this either). fastq_ftp/fastq_md5 are ';'-delimited (1 entry
# = single-end, 2 = paired); library_layout is ENA's own PAIRED/SINGLE.
resolve_sample_metadata <- function(infile, outfile) {

    sample_table <- fread(infile, colClasses = 'character')
    stopifnot(all(c('gsm_id', 'sample_name') %in% names(sample_table)))

    sample_table[, srx_id := sapply(gsm_id, get_srx_id)]
    unresolved <- sample_table[is.na(srx_id)]
    if (nrow(unresolved) > 0) {
        warning(glue('Could not resolve SRX for: {paste(unresolved$gsm_id, collapse = ", ")} - skipping'))
    }
    sample_table <- sample_table[!is.na(srx_id)]
    stopifnot(nrow(sample_table) > 0)

    srx_ids <- unique(sample_table$srx_id)
    run_dataframe <- rbindlist(lapply(srx_ids, get_ena_runs))
    stopifnot(nrow(run_dataframe) > 0)

    # Join back to gsm_id/sample_name; preserve submission order per GSM as run_index
    # (matters for multi-run concatenation order - matches TET_TKO's existing "run order as
    # submitted to SRA" comment)
    resolved_dataframe <- merge(sample_table[, .(gsm_id, sample_name, srx_id)],
                                 run_dataframe, by.x = 'srx_id', by.y = 'experiment_accession',
                                 allow.cartesian = TRUE)
    setorder(resolved_dataframe, gsm_id, run_accession)
    resolved_dataframe[, run_index := seq_len(.N), by = gsm_id]
    resolved_dataframe[, n_runs := .N, by = gsm_id]

    ftp_parts <- strsplit(resolved_dataframe$fastq_ftp, ';')
    md5_parts <- strsplit(resolved_dataframe$fastq_md5, ';')
    resolved_dataframe[, r1_url := sapply(ftp_parts, function(x) if (length(x) >= 1) paste0('https://', x[1]) else NA_character_)]
    resolved_dataframe[, r1_md5 := sapply(md5_parts, function(x) if (length(x) >= 1) x[1] else NA_character_)]
    resolved_dataframe[, r2_url := sapply(ftp_parts, function(x) if (length(x) >= 2) paste0('https://', x[2]) else NA_character_)]
    resolved_dataframe[, r2_md5 := sapply(md5_parts, function(x) if (length(x) >= 2) x[2] else NA_character_)]

    # Fallback to the deterministic URL builder if ENA hasn't populated fastq_ftp yet
    missing_r1 <- is.na(resolved_dataframe$r1_url)
    if (any(missing_r1)) {
        resolved_dataframe[missing_r1, r1_url := mapply(
            ena_fastq_url, run_accession, ifelse(library_layout == 'PAIRED', '1', NA_character_))]
    }
    missing_r2 <- is.na(resolved_dataframe$r2_url) & resolved_dataframe$library_layout == 'PAIRED'
    if (any(missing_r2)) {
        resolved_dataframe[missing_r2, r2_url := sapply(run_accession, ena_fastq_url, mate = '2')]
    }
    if (any(is.na(resolved_dataframe$r1_md5)) || any(missing_r2 & is.na(resolved_dataframe$r2_md5))) {
        warning('Missing md5 for one or more runs (URL constructed but unverifiable) - check resolved_samples.tsv manually')
    }

    resolved_dataframe <- resolved_dataframe[, .(gsm_id, sample_name, srx_id, run_accession, run_index, n_runs,
                                                  library_layout, r1_url, r1_md5, r2_url, r2_md5)]
    fwrite(resolved_dataframe, outfile, sep = '\t')
}

#######################################################
#######################################################
########## S1.
#######################################################
#######################################################

#############################################
########## 1.
#############################################

# gene_id -> gene_name/gene_biotype from the gene rows of an Ensembl GTF (Ensembl 112 for the kallisto quantification); genes without a
# name get NA
read_gtf_genes <- function(gtf_file) {
    fread(cmd=glue("awk -F'\\t' '$3 == \"gene\"' {gtf_file}"), header=FALSE, sep='\t', quote='', select=9, col.names='attributes') %>%
        transmute(gene_id=gsub('.*gene_id "([^"]+)".*', '\\1', attributes),
                  gene_name=ifelse(grepl('gene_name "', attributes), gsub('.*gene_name "([^"]+)".*', '\\1', attributes), NA_character_),
                  gene_biotype=gsub('.*gene_biotype "([^"]+)".*', '\\1', attributes))
}

# tximport of one dataset's kallisto quantifications (abundance.tsv, one folder per sample) against the transcript-to-gene table that kb ref
# wrote alongside the Ensembl GRCh38.112 index, with gene names and biotypes from the same GTF. Versions are stripped from both sides, since
# kb ref keeps them in the t2g and kallisto keeps them in target_id. Condition is the sample name minus its replicate suffix
# (DE_12h_1 -> DE_12h, ESC_1 -> ESC, NE_Xu_d0_1 -> NE_Xu_d0, Ctrl_ES_rep1 -> Ctrl_ES)
merge_expression_kallisto <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(tximport))
    suppressPackageStartupMessages(require(DESeq2))

    # Split infiles: per-sample abundance.tsv, then the kb ref t2g and the GTF
    t2g_file <- infiles[grepl('_t2g.txt$', infiles)]
    gtf_file <- infiles[grepl('.gtf$', infiles)]
    infiles <- infiles[grepl('abundance.tsv$', infiles)]

    # Get sample names
    sample_names <- basename(dirname(infiles))
    names(infiles) <- sample_names

    # Read transcript-to-gene table (kb ref t2g: transcript, gene, gene name, transcript name, chromosome, start, end, strand)
    tx2gene <- fread(t2g_file, header=FALSE, select=1:2, col.names=c('tx_id', 'gene_id')) %>%
        mutate(tx_id=gsub('\\..*', '', tx_id), gene_id=gsub('\\..*', '', gene_id))

    # Read gene names and biotypes from the GTF gene rows
    gene_annotation_dataframe <- read_gtf_genes(gtf_file)

    # Import kallisto quantifications
    txi <- tximport(infiles, type='kallisto', tx2gene=tx2gene, ignoreTxVersion=TRUE)

    # Build colData
    sample_dataframe <- data.frame(sample=sample_names, condition=gsub('_(rep)?\\d+$', '', sample_names), row.names=sample_names)

    # Create DESeq2 object, keeping genes with at least 10 counts in total
    dds <- DESeqDataSetFromTximport(txi=txi, colData=sample_dataframe, design=~ condition)
    dds <- dds[rowSums(counts(dds)) >= 10, ]

    # Save DESeq2 object
    dds_outfile <- sub('\\.tsv$', '_dds.rds', outfile)
    saveRDS(dds, dds_outfile)

    # Get counts and TPM in long format, with annotations
    counts_long <- counts(dds) %>%
        as.data.frame() %>%
        rownames_to_column('gene_id') %>%
        pivot_longer(-gene_id, names_to='sample', values_to='counts')
    tpm_long <- txi$abundance[rownames(dds), , drop=FALSE] %>%
        as.data.frame() %>%
        rownames_to_column('gene_id') %>%
        pivot_longer(-gene_id, names_to='sample', values_to='tpm')
    expression_dataframe <- counts_long %>%
        left_join(tpm_long, by=c('gene_id', 'sample')) %>%
        left_join(gene_annotation_dataframe, by='gene_id') %>%
        dplyr::select(gene_id, gene_name, gene_biotype, sample, counts, tpm)

    # Write
    fwrite(expression_dataframe, outfile, sep='\t')

}


# Fit one joint DESeq2 model across a dataset's samples (optionally only one stage, for SOX4/SOX11 KO: conditions ending in _ES or _DE),
# with the group-aware prefilter of fit_deseq2(), and plot a VST PCA of the top 500 most variable genes. Timecourse samples are colored by
# timepoint along a gradient, the baseline in grey; SOX4/SOX11 KO samples by genotype, shaped by stage
fit_deseq2_dataset <- function(infile, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(DESeq2))
    suppressPackageStartupMessages(require(ggplot2))

    # Read
    stage <- additional_params[1]
    dds <- readRDS(infile)

    # Keep one stage
    if (stage != 'all') {
        dds <- dds[, grepl(glue('_{stage}$'), dds$condition)]
        dds$condition <- droplevels(dds$condition)
    }

    # Keep genes with at least 10 counts in every sample of at least one condition
    keep <- apply(counts(dds), 1, function(gene_counts) any(tapply(gene_counts, dds$condition, function(x) all(x >= 10))))
    dds <- dds[keep, ]

    # Fit
    dds <- DESeq(dds)
    saveRDS(dds, outfile)

    # Get PCA coordinates
    vsd <- vst(dds, blind=TRUE)
    pca_dataframe <- plotPCA(vsd, intgroup='condition', ntop=500, returnData=TRUE)
    percent_var <- round(100 * attr(pca_dataframe, 'percentVar'), 1)

    # Get color categories: genotype and stage for SOX4/SOX11 KO, timepoint for the timecourses
    if (grepl('SOX4_SOX11_KO', outfile)) {
        pca_dataframe <- pca_dataframe %>%
            mutate(genotype=factor(sub('_(ES|DE)$', '', condition), levels=c('Ctrl', 'SOX4_KO', 'SOX11_KO', 'SOX11_SOX4_dKO')),
                   stage=factor(sub('.*_(ES|DE)$', '\\1', condition), levels=c('ES', 'DE')))
        pca_plot <- ggplot(pca_dataframe, aes(PC1, PC2, color=genotype, shape=stage)) +
            scale_color_manual(values=c(Ctrl='grey40', SOX4_KO='#E69F00', SOX11_KO='#56B4E9', SOX11_SOX4_dKO='#CC79A7'))
    } else {
        pca_dataframe <- pca_dataframe %>%
            mutate(timepoint_h=case_when(grepl('_d\\d+$', condition) ~ 24 * as.numeric(sub('.*_d(\\d+)$', '\\1', condition)),
                                         grepl('_\\d+h$', condition) ~ as.numeric(sub('.*_(\\d+)h$', '\\1', condition)),
                                         TRUE ~ 0))
        condition_levels <- pca_dataframe %>% distinct(condition, timepoint_h) %>% arrange(timepoint_h) %>% pull(condition)
        pca_dataframe <- pca_dataframe %>% mutate(condition=factor(condition, levels=condition_levels))
        pca_colors <- setNames(c('grey50', scales::viridis_pal(option='plasma', end=0.9)(length(condition_levels) - 1)), condition_levels)
        pca_plot <- ggplot(pca_dataframe, aes(PC1, PC2, color=condition)) +
            scale_color_manual(values=pca_colors)
    }

    # Plot
    pca_plot <- pca_plot +
        geom_point(size=3, alpha=0.9) +
        labs(x=glue('PC1 ({percent_var[1]}%)'), y=glue('PC2 ({percent_var[2]}%)'), title=sub('-fitted_dds.rds', '', basename(outfile)), color=NULL, shape=NULL) +
        theme_bw() +
        theme(panel.grid.minor=element_blank())
    ggsave(sub('-fitted_dds.rds', '-pca.png', outfile), pca_plot, width=6.5, height=5, dpi=150)

    # Write PCA coordinates
    fwrite(pca_dataframe %>% dplyr::select(-group), sub('-fitted_dds.rds', '-pca.tsv', outfile), sep='\t')

}

#######################################################
#######################################################
########## S2. Differential expression
#######################################################
#######################################################

#############################################
########## 1. Fit DESeq2 (one joint model per dataset)
#############################################

# Takes a dataset already scoped to its relevant conditions (filter_samples_extra()/
# filter_samples_sox_rcor(), or the raw merge for ESC_DE_timecourse, which has no separate
# scoping step) and fits ONE joint DESeq2 model across every condition it contains, rather
# than a separate from-scratch refit per pairwise comparison. This is what lets
# run_differential_expression() below pull every comparison as a contrast from a single fit,
# pooling dispersion information across all of a dataset's replicates/conditions instead of
# just the 2 in any one comparison - important given how thin replication is throughout this
# project (many extra datasets are n=2/condition).
fit_deseq2 <- function(infile, outfile) {

    # DESeq2 must be explicitly attached before subsetting the dds - readRDS() alone only
    # lazy-loads its namespace, which isn't enough once data.table/dplyr (loaded at the top
    # of this file) have registered their own `[` methods, and dds[, ...] below fails with
    # "object of type 'S4' is not subsettable" otherwise.
    suppressPackageStartupMessages(require(DESeq2))

    # Load DESeq2 object
    dds <- readRDS(infile)

    # A few raw datasets fall through filter_samples_extra()'s generic fallback branch (written
    # for SOX17_KD's "<timepoint>-<code>" condition strings) even though they don't match that
    # shape - e.g. the unsplit SOX4_SOX11_KO merge (condition strings like "Ctrl_DE" have no
    # hyphen), which ends up with 0 samples kept. DESeq() errors on a 0-sample design, and
    # downstream run_differential_expression() never actually needs this file - it's driven
    # entirely by pipeline-bulk-rnaseq.py's dataset_conditions dict, which has no entry for the
    # unsplit dataset name and skips it - so save a harmless placeholder instead of crashing.
    if (ncol(dds) == 0) {
        saveRDS(NULL, outfile)
        return(invisible(NULL))
    }

    # Group-aware prefilter, computed on this dataset's already-scoped conditions only (not
    # the flat rowSums(counts(dds)) >= 10 filter applied earlier at merge time across every
    # condition the raw dataset happened to contain) - keep a gene if it has >=10 counts in
    # ALL samples of >=1 condition group, so a gene can't pass purely on the strength of
    # samples/conditions that aren't actually part of this comparison set. droplevels() defends
    # against a subtle failure mode if some future filter step forgets to drop unused condition
    # levels: tapply() returns NA (not FALSE) for a level with 0 observations, so any(...) can
    # evaluate to NA instead of FALSE for a gene that fails every real group, and dds[NA, ] then
    # silently produces a corrupted all-NA row rather than cleanly excluding the gene.
    condition <- droplevels(dds$condition)
    keep <- apply(counts(dds), 1, function(gene_counts) {
        any(tapply(gene_counts, condition, function(x) all(x >= 10)))
    })
    dds <- dds[keep, ]

    # Run DESeq2 once, jointly, across every condition in this scoped dataset
    dds <- DESeq(dds)

    # Gene annotations fetched once per dataset (not once per comparison, as it would be if this
    # lived in run_differential_expression() below) and bundled alongside the fitted model so
    # every comparison extracted from this dataset reuses the same lookup
    gene_annotations <- get_gene_annotations()

    # Save fitted DESeq2 object + annotations - run_differential_expression() below reads this
    # directly, pulling each comparison as a contrast rather than refitting
    saveRDS(list(dds = dds, gene_annotations = gene_annotations), outfile)

}

#############################################
########## 2. Extract differential expression (per comparison, from the joint fit)
#############################################

run_differential_expression <- function(infile, outfile) {

    suppressPackageStartupMessages(require(DESeq2))

    # Load the already-fitted DESeq2 object + gene annotations (from fit_deseq2(), computed
    # once per dataset there, not once per comparison here) - no subsetting, releveling, or
    # refitting, just contrast extraction. fit_deseq2() saves NULL for datasets with 0 samples
    # (see its own comment) - nothing calls run_differential_expression() on those in practice,
    # since pipeline-bulk-rnaseq.py's dataset_conditions dict has no comparisons configured for
    # them, but bail out explicitly rather than erroring confusingly on a NULL dds if it ever is.
    fitted <- readRDS(infile)
    if (is.null(fitted)) return(invisible(NULL))
    dds <- fitted$dds
    gene_annotations <- fitted$gene_annotations

    # Get conditions from outfile name (e.g. ES_0h-vs-DE_12h.tsv)
    comparison <- gsub('.tsv', '', basename(outfile))
    cond_a <- strsplit(comparison, '-vs-')[[1]][1]
    cond_b <- strsplit(comparison, '-vs-')[[1]][2]

    # Annotate with gene name/biotype and sort by significance - shared by both the
    # unshrunken and shrunken tables below
    annotate <- function(res) {
        res %>%
            as.data.frame() %>%
            rownames_to_column('gene_id') %>%
            left_join(gene_annotations, by = 'gene_id') %>%
            dplyr::select(gene_id, gene_name, gene_biotype, everything()) %>%
            arrange(padj)
    }

    # Unshrunken (MLE) results - alpha matches the padj<0.05 threshold used everywhere
    # downstream, so DESeq2's own independent filtering targets the same FDR cutoff
    res <- results(dds, contrast = c('condition', cond_b, cond_a), alpha = 0.05)
    results_dataframe <- annotate(res)

    # Shrunken LFC - ashr instead of apeglm, since apeglm only supports coef= (a single model
    # coefficient), not contrast= (arbitrary pairwise comparisons from a joint multi-condition
    # fit); ashr is an equally DESeq2-endorsed shrinkage estimator that supports contrast=
    # natively. res = res reuses the alpha=0.05 results object above instead of letting
    # lfcShrink() rebuild its own internally (which defaults to alpha=0.1) - guarantees the
    # shrunken table's padj/independent-filtering matches the unshrunken table exactly, rather
    # than relying on the two happening to converge.
    results_shrink_dataframe <- lfcShrink(dds, contrast = c('condition', cond_b, cond_a), res = res, type = 'ashr', quiet = TRUE) %>%
        annotate()

    # Save shrunken table at the existing path (unchanged - plot_volcano_extra/
    # plot_gsea_bridge_extra/run_gsea_clusterprofiler_extra all read this directly)
    fwrite(results_shrink_dataframe, outfile, sep = '\t')

    # Save unshrunken table nested one directory deeper - a flat `_unshrunken`-suffixed
    # sibling would still be picked up by those same tasks' `*/*.tsv` globs (confirmed: they
    # match every file in the comparison directory individually), so this has to be a real
    # subdirectory, not just a differently-named file in the same one
    unshrunken_outfile <- file.path(dirname(outfile), 'unshrunken', basename(outfile))
    dir.create(dirname(unshrunken_outfile), showWarnings = FALSE, recursive = TRUE)
    fwrite(results_dataframe, unshrunken_outfile, sep = '\t')

}

# Contrast extraction for the kallisto fits (fit_deseq2_dataset()), which save a plain DESeq2 object: as run_differential_expression(),
# with gene names and biotypes from the Ensembl 112 GTF passed in as the second infile. Conditions come from the outfile name
# (e.g. ESC-vs-DE_12h.tsv); the shrunken table is written at the outfile and the unshrunken one in an unshrunken/ subdirectory
run_differential_expression_kallisto <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(DESeq2))

    # Read
    dds <- readRDS(infiles[1])
    gene_annotations <- read_gtf_genes(infiles[2])

    # Get conditions
    comparison <- sub('\\.tsv$', '', basename(outfile))
    cond_a <- strsplit(comparison, '-vs-')[[1]][1]
    cond_b <- strsplit(comparison, '-vs-')[[1]][2]

    # Annotate and sort by significance
    annotate <- function(res) {
        res %>%
            as.data.frame() %>%
            rownames_to_column('gene_id') %>%
            left_join(gene_annotations, by='gene_id') %>%
            dplyr::select(gene_id, gene_name, gene_biotype, everything()) %>%
            arrange(padj)
    }

    # Get unshrunken and ashr-shrunken results, cond_b over cond_a
    res <- results(dds, contrast=c('condition', cond_b, cond_a), alpha=0.05)
    results_dataframe <- annotate(res)
    results_shrink_dataframe <- lfcShrink(dds, contrast=c('condition', cond_b, cond_a), res=res, type='ashr', quiet=TRUE) %>%
        annotate()

    # Write
    fwrite(results_shrink_dataframe, outfile, sep='\t')
    unshrunken_outfile <- file.path(dirname(outfile), 'unshrunken', basename(outfile))
    dir.create(dirname(unshrunken_outfile), showWarnings=FALSE, recursive=TRUE)
    fwrite(results_dataframe, unshrunken_outfile, sep='\t')

}

#############################################
########## 3. GSEA (fgsea)
#############################################

# fgsea on a contrast's shrunken LFC against one gene-set file (gene_name, gene_set). Blank gene names are dropped and duplicated
# ones keep the highest-baseMean gene_id; leading-edge genes are kept comma-joined
run_gsea <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(fgsea))

    # Read ranking
    ranking <- fread(infiles[1]) %>%
        filter(gene_name != '' & !is.na(gene_name) & !is.na(log2FoldChange)) %>%
        arrange(desc(baseMean)) %>%
        distinct(gene_name, .keep_all=TRUE) %>%
        dplyr::select(gene_name, log2FoldChange) %>%
        deframe() %>%
        sort()

    # Read gene sets
    geneset_dataframe <- fread(infiles[2])
    genesets <- split(geneset_dataframe$gene_name, geneset_dataframe$gene_set)

    # Seed
    set.seed(42)

    # Run
    result_dataframe <- fgsea(pathways=genesets, stats=ranking, minSize=9, maxSize=5000, eps=0) %>%
        mutate(leadingEdge=sapply(leadingEdge, paste, collapse=',')) %>%
        arrange(pval)

    # Write
    fwrite(result_dataframe, file=outfile, sep='\t')

}

#######################################################
#######################################################
########## S3. Gene clustering
#######################################################
#######################################################

#############################################
########## 1. Prepare clustering data
#############################################

# Parses the timepoint of each condition name, in hours: "<sep><N>h" (e.g. "DE_12h",
# "Sample_NE-12h_IGO") or "<sep>d<N>" (e.g. "NT_d10", NE_differentiation_Xu, as N x 24)
timepoint_hours <- function(conditions) {
    # The kallisto DE timecourse baseline is named ESC (no timepoint in the name), so it maps to 0h
    hours <- suppressWarnings(ifelse(conditions == 'ESC', 0,
                              ifelse(grepl('[_-]\\d+h', conditions),
                                     as.numeric(sub('.*[_-](\\d+)h.*', '\\1', conditions)),
                                     as.numeric(sub('.*[_-]d(\\d+).*', '\\1', conditions)) * 24)))
    stopifnot(!anyNA(hours))
    hours
}

prepare_clustering_data <- function(infile, outfile, additional_params) {

    # Parse variance percentile from additional_params
    # e.g. var_percentile=0.5 means keep top 50% most variable genes
    var_percentile <- as.numeric(additional_params[1])
    var_quantile_cutoff <- 1 - var_percentile
    message(glue('Selecting top {var_percentile*100}% most variable genes (quantile cutoff = {var_quantile_cutoff})'))

    # DESeq2 must be explicitly attached (readRDS() alone only lazy-loads its namespace,
    # which isn't enough for counts()/vst()/dds[, ...] below - see run_differential_expression
    # for the same fix and root-cause explanation)
    suppressPackageStartupMessages(require(DESeq2))

    # Read DESeq2 object
    dds <- readRDS(infile)

    # Pre-filter low counts before VST
    keep <- rowSums(counts(dds) >= 10) >= 6
    dds <- dds[keep, ]

    # VST
    vst_mat <- assay(vst(dds, blind = FALSE))

    # Variance filter: keep top var_percentile fraction
    var_genes    <- apply(vst_mat, 1, var)
    vst_filtered <- vst_mat[var_genes > quantile(var_genes, var_quantile_cutoff), ]
    message(glue('{nrow(vst_filtered)} genes retained after variance filter'))

    # Build per-condition mean expression matrix (genes x timepoints)
    conditions <- levels(factor(dds$condition))
    mean_mat <- sapply(conditions, function(cond) {
        cols <- colnames(vst_filtered)[dds$condition == cond]
        rowMeans(vst_filtered[, cols, drop = FALSE])
    })

    # Order columns by timepoint (separator may be "_" or "-", and may be followed by a
    # technical suffix like "_IGO"/"_GSM..." rather than sitting at the string's end);
    # day-labelled conditions (e.g. "NT_d10", NE_differentiation_Xu) are converted to hours
    tp_order <- order(timepoint_hours(conditions))
    mean_mat <- mean_mat[, tp_order, drop = FALSE]

    # Z-score each gene across timepoints
    zscore_mat <- t(scale(t(mean_mat)))

    # Remove genes with zero variance across timepoints
    keep_genes <- rowSums(is.na(zscore_mat)) == 0
    zscore_mat <- zscore_mat[keep_genes, , drop = FALSE]
    message(glue('{nrow(zscore_mat)} genes retained after removing zero-variance genes'))

    # Save
    result <- list(
        zscore_mat   = zscore_mat,
        vst_mean_mat = mean_mat[keep_genes, , drop = FALSE],
        sig_genes    = rownames(zscore_mat),
        var_percentile = var_percentile
    )
    saveRDS(result, outfile)

}

#######################################################
#######################################################
########## S4. Mfuzz clustering
#######################################################
#######################################################

#############################################
########## 1. Run Mfuzz
#############################################

# Relabels an mfuzz cluster result (class 'fclust') so cluster IDs run in
# temporal order (1 = earliest-peaking centroid, k = latest), instead of
# mfuzz's arbitrary EM-initialization-dependent numbering. Downstream
# consumers (get_cluster_membership, the GSEA gene-set exporter, and any
# code reading cl$cluster/$centers/$membership directly) all key off these
# same IDs, so relabeling once here keeps 'cluster N' meaningful everywhere
# without every notebook re-deriving its own order.
#
# Ordering metric: for each cluster's centroid (a vector over timepoints),
# shift it to be non-negative (subtract its own min) and take the
# weighted-mean timepoint index using those shifted values as weights. This
# is a "center of mass in time" -- it handles monotonic clusters cleanly and
# still places transient/bump-shaped clusters (peak mid-course, e.g.
# TBXT/KDR) in between, and unlike a naive pmax(x, 0) weighting it doesn't
# break for a centroid that never crosses zero.
reorder_cluster_temporally <- function(cl) {

    centres <- cl$centers  # k x timepoints
    k       <- nrow(centres)

    temporal_score <- apply(centres, 1, function(centroid) {
        weights <- centroid - min(centroid)
        sum(weights * seq_along(centroid)) / sum(weights)
    })

    # old_id_by_new_rank[j] = which old cluster ID becomes new ID j
    old_id_by_new_rank <- order(temporal_score)
    # new_id_by_old_id["<old id>"] = new ID for that old cluster
    new_id_by_old_id <- setNames(seq_len(k), old_id_by_new_rank)

    cl$cluster <- setNames(
        as.integer(new_id_by_old_id[as.character(cl$cluster)]),
        names(cl$cluster)
    )

    cl$centers <- centres[old_id_by_new_rank, , drop = FALSE]
    rownames(cl$centers) <- as.character(seq_len(k))

    cl$membership <- cl$membership[, old_id_by_new_rank, drop = FALSE]
    colnames(cl$membership) <- as.character(seq_len(k))

    if (!is.null(cl$size) && length(cl$size) == k) {
        cl$size <- cl$size[old_id_by_new_rank]
    }

    cl
}

run_mfuzz <- function(infile, outfile) {

    suppressPackageStartupMessages(require(Mfuzz))
    suppressPackageStartupMessages(require(ggplot2))
    suppressPackageStartupMessages(require(viridis))
    suppressPackageStartupMessages(require(patchwork))

    # ------------------------------------------------------------------ #
    # 1. Load data
    # ------------------------------------------------------------------ #
    data_list   <- readRDS(infile)
    zscore_mat  <- data_list$zscore_mat   # genes x timepoints, z-scored
    timepoints  <- colnames(zscore_mat)

    # Convert to ExpressionSet (required by Mfuzz)
    eset <- new('ExpressionSet', exprs = zscore_mat)

    # ------------------------------------------------------------------ #
    # 2. Mfuzz standardization (centers to mean=0, sd=1 per gene)
    # Data is already z-scored but mfuzz.plot2 expects eset standardized
    # via standardise(); we re-apply to be consistent with the package
    # ------------------------------------------------------------------ #
    eset_std <- standardise(eset)

    # ------------------------------------------------------------------ #
    # 3. Estimate optimal fuzzification parameter m
    # ------------------------------------------------------------------ #
    m_val <- mestimate(eset_std)
    message(glue('Fuzzification parameter m = {round(m_val, 3)}'))

    # ------------------------------------------------------------------ #
    # 4. Run Mfuzz for k = 3..25 and compute within-cluster variance
    # ------------------------------------------------------------------ #
    k_range <- 3:25
    set.seed(42)

    cluster_list  <- vector('list', length(k_range))
    names(cluster_list) <- as.character(k_range)

    wcv_values  <- numeric(length(k_range))
    names(wcv_values) <- as.character(k_range)

    dmin_values <- numeric(length(k_range))
    names(dmin_values) <- as.character(k_range)

    for (k in k_range) {
        message(glue('Running Mfuzz k = {k}'))
        cl <- mfuzz(eset_std, c = k, m = m_val)
        cl <- reorder_cluster_temporally(cl)
        cluster_list[[as.character(k)]] <- cl
        # Within-cluster variance: sum over clusters of membership-weighted
        # squared distances between gene profiles and cluster centres
        wcv_values[as.character(k)] <- sum(cl$withinerror)
        # Dmin: minimum distance between any pair of cluster centres
        # (higher Dmin = more separated clusters; look for a drop-off)
        dmin_values[as.character(k)] <- Dmin(eset_std, m = m_val, crange = k, repeats = 1, visu = FALSE)
    }

    # ------------------------------------------------------------------ #
    # 5. Save RDA (all cluster objects + metadata)
    # ------------------------------------------------------------------ #
    mfuzz_result <- list(
        cluster_list = cluster_list,
        wcv_values   = wcv_values,
        dmin_values  = dmin_values,
        m_val        = m_val,
        k_range      = k_range,
        eset_std     = eset_std,
        timepoints   = timepoints
    )
    save(mfuzz_result, file = outfile)

    # ------------------------------------------------------------------ #
    # 6. Set up plot directory
    # ------------------------------------------------------------------ #
    plot_dir <- file.path(dirname(outfile), 'plots')
    dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

    # ------------------------------------------------------------------ #
    # 7. Elbow / within-cluster variance plot (choose optimal k)
    # ------------------------------------------------------------------ #
    wcv_dataframe <- data.frame(
        k    = k_range,
        wcv  = wcv_values,
        dmin = dmin_values
    )

    # Compute first differences to help identify elbow
    wcv_dataframe$delta_wcv  <- c(NA, diff(wcv_dataframe$wcv))
    wcv_dataframe$delta_dmin <- c(NA, diff(wcv_dataframe$dmin))

    wcv_plot <- ggplot(wcv_dataframe, aes(x = k, y = wcv)) +
        geom_line(linewidth = 0.8, colour = 'grey40') +
        geom_point(size = 3, colour = 'steelblue') +
        scale_x_continuous(breaks = k_range) +
        labs(
            title    = 'Within-cluster variance (WCV)',
            subtitle = 'Look for the elbow to choose optimal k',
            x        = 'Number of clusters (k)',
            y        = 'Total within-cluster variance'
        )

    dmin_plot <- ggplot(wcv_dataframe, aes(x = k, y = dmin)) +
        geom_line(linewidth = 0.8, colour = 'grey40') +
        geom_point(size = 3, colour = 'darkorange') +
        scale_x_continuous(breaks = k_range) +
        labs(
            title    = 'Minimum centroid distance (Dmin)',
            subtitle = 'Higher = more separated clusters; choose k before major drop',
            x        = 'Number of clusters (k)',
            y        = 'Dmin'
        )

    elbow_plot <- wcv_plot / dmin_plot +
        plot_annotation(title = 'Mfuzz - k selection metrics')

    ggsave(file.path(plot_dir, '00-elbow_plot.png'),
           elbow_plot, width = 9, height = 8, dpi = 200)

    # ------------------------------------------------------------------ #
    # 8. Per-k line plots: cluster centres + individual gene profiles
    # ------------------------------------------------------------------ #
    tp_numeric <- timepoint_hours(timepoints)

    for (k in k_range) {
        cl         <- cluster_list[[as.character(k)]]
        centres    <- cl$centers           # k x timepoints matrix
        membership <- cl$membership        # genes x k matrix
        cluster_assignment <- cl$cluster   # hard assignment per gene

        # Build long-format dataframe of gene profiles
        gene_profiles_dataframe <- as.data.frame(exprs(eset_std)) %>%
            rownames_to_column('gene_id') %>%
            pivot_longer(-gene_id, names_to = 'timepoint', values_to = 'zscore') %>%
            mutate(
                tp_numeric    = timepoint_hours(timepoint),
                cluster       = cluster_assignment[gene_id],
                membership_score = membership[cbind(gene_id, as.character(cluster_assignment[gene_id]))]
            )

        # Build long-format dataframe of cluster centres
        centres_dataframe <- as.data.frame(centres) %>%
            rownames_to_column('cluster_id') %>%
            pivot_longer(-cluster_id, names_to = 'timepoint', values_to = 'zscore') %>%
            mutate(
                tp_numeric = timepoint_hours(timepoint),
                cluster    = as.integer(sub('Cluster ', '', cluster_id))
            )

        # Count genes per cluster for facet label
        cluster_sizes <- as.data.frame(table(cluster = cluster_assignment)) %>%
            mutate(
                cluster = as.integer(as.character(cluster)),
                label   = glue('Cluster {cluster}\n(n={Freq})')
            )

        gene_profiles_dataframe <- gene_profiles_dataframe %>%
            left_join(cluster_sizes, by = 'cluster')

        centres_dataframe <- centres_dataframe %>%
            left_join(cluster_sizes, by = 'cluster')

        # Subsample genes for display if cluster is large (max 200 per cluster)
        sampled_genes <- gene_profiles_dataframe %>%
            group_by(cluster) %>%
            summarise(gene_id = list(unique(gene_id)), .groups = 'drop') %>%
            rowwise() %>%
            mutate(gene_id = list(sample(gene_id, min(200, length(gene_id))))) %>%
            tidyr::unnest(gene_id) %>%
            pull(gene_id)

        gene_profiles_sub_dataframe <- gene_profiles_dataframe %>%
            filter(gene_id %in% sampled_genes)

        n_cols <- ceiling(sqrt(k))

        profile_plot <- ggplot() +
            # Individual gene traces, alpha weighted by membership
            geom_line(
                data    = gene_profiles_sub_dataframe,
                aes(x = tp_numeric, y = zscore, group = gene_id, alpha = membership_score),
                colour  = 'steelblue', linewidth = 0.15
            ) +
            # Cluster centre in red
            geom_line(
                data      = centres_dataframe,
                aes(x = tp_numeric, y = zscore),
                colour    = 'firebrick', linewidth = 1.2
            ) +
            geom_point(
                data   = centres_dataframe,
                aes(x = tp_numeric, y = zscore),
                colour = 'firebrick', size = 2
            ) +
            scale_x_continuous(breaks = tp_numeric, labels = timepoints) +
            scale_alpha_continuous(range = c(0.05, 0.6), guide = 'none') +
            facet_wrap(~ label, ncol = n_cols) +
            labs(
                title = glue('Mfuzz gene expression profiles - k = {k}'),
                x     = 'Timepoint',
                y     = 'Z-score'
            ) +
            theme_classic() +
            theme(
                plot.title   = element_text(hjust = 0.5),
                axis.text.x  = element_text(angle = 45, hjust = 1),
                strip.text   = element_text(size = 8)
            )

        plot_height <- ceiling(k / n_cols) * 3 + 1
        plot_width  <- n_cols * 3 + 1

        ggsave(
            file.path(plot_dir, glue('{sprintf("%02d", k)}-mfuzz_k{k}_profiles.png')),
            profile_plot,
            width  = plot_width,
            height = plot_height,
            dpi    = 200,
            limitsize = FALSE
        )
        message(glue('Saved profile plot for k = {k}'))
    }

    message('run_mfuzz complete.')
}

#######################################################
#######################################################
########## S5. Extract cluster membership
#######################################################
#######################################################

#############################################
########## 1. Extract cluster membership
#############################################

get_cluster_membership <- function(infiles, outfile) {

    # Parse selected k from outfile name (e.g. ..._k8.tsv)
    selected_k <- as.integer(sub('.*_k(\\d+)\\.tsv$', '\\1', basename(outfile)))

    # Load Mfuzz results
    mfuzz_file      <- infiles[grepl('\\.rda$', infiles)]
    expression_file <- infiles[grepl('\\.tsv$', infiles)]
    load(mfuzz_file)
    cl <- mfuzz_result$cluster_list[[as.character(selected_k)]]

    cluster_assignment <- cl$cluster
    membership         <- cl$membership

    gene_ids    <- names(cluster_assignment)
    cluster_ids <- as.integer(cluster_assignment)

    gene_sets_dataframe <- data.frame(
        gene_id          = gene_ids,
        k                = selected_k,
        cluster          = cluster_ids,
        membership_score = membership[cbind(gene_ids, as.character(cluster_ids))],
        stringsAsFactors = FALSE
    )

    # Read gene names from expression file and join
    gene_name_dataframe <- fread(expression_file, sep = '\t', select = c('gene_id', 'gene_name')) %>%
        distinct(gene_id, gene_name)

    gene_sets_dataframe <- gene_sets_dataframe %>%
        left_join(gene_name_dataframe, by = 'gene_id') %>%
        dplyr::select(gene_id, gene_name, k, cluster, membership_score)

    fwrite(gene_sets_dataframe, outfile, sep = '\t')
    message(glue('Saved {nrow(gene_sets_dataframe)} genes for k = {selected_k}'))

}

#############################################
########## 2. Export gene sets
#############################################

extract_gene_sets <- function(infile, outfile) {

    # Parse k and top_n from outfile name e.g. ..._k7_top300.tsv
    selected_k <- as.integer(sub('.*_k(\\d+)_top.*', '\\1', basename(outfile)))
    top_n      <- as.integer(sub('.*_top(\\d+)\\.tsv$', '\\1', basename(outfile)))

    # Read cluster membership file
    membership_dataframe <- fread(infile, sep = '\t')

    # # Take top N genes per cluster by membership score
    # gene_set_dataframe <- membership_dataframe %>%
    #     filter(!is.na(gene_id) & gene_id != '') %>%
    #     arrange(cluster, desc(membership_score)) %>%
    #     group_by(cluster) %>%
    #     slice_head(n = top_n) %>%
    #     ungroup() %>%
    #     mutate(gene_set = glue('ESC_DE-mfuzz_k{selected_k}-cluster_{cluster}')) %>%
    #     dplyr::select(gene_id, gene_set) %>%
    #     arrange(gene_set, gene_id)

    # Take top N genes per cluster by membership score
    gene_set_dataframe <- membership_dataframe %>%
        filter(!is.na(gene_name) & gene_name != '') %>%
        arrange(cluster, desc(membership_score)) %>%
        group_by(cluster) %>%
        slice_head(n = top_n) %>%
        ungroup() %>%
        mutate(gene_set = glue('ESC_DE-mfuzz_k{selected_k}-cluster_{cluster}')) %>%
        dplyr::select(gene_name, gene_set) %>%
        arrange(gene_set, gene_name)

    message(glue(
        'k={selected_k}, top_n={top_n}: ',
        '{nrow(gene_set_dataframe)} genes across {n_distinct(gene_set_dataframe$gene_set)} clusters'
    ))

    # Write
    fwrite(gene_set_dataframe, outfile, sep = '\t')

}

#############################################
########## 6. Calculate enrichment
#############################################

get_tf_enrichment <- function(infiles, outfile) {

    # Read gene cluster assignments
    cluster_dataframe <- fread(infiles[1], sep = '\t') %>%
        dplyr::select(gene_id, gene_cluster = gene_set) %>%
        distinct()

    # Read TF-gene overlaps
    tf_overlap_dataframe <- qs::qread(infiles[2]) %>%
        filter(!grepl('hicar', gene_region_source)) %>%
        mutate(
            cell_type = ifelse(tf_region_type == 'atac_footprints', 'footprint', cell_type),
            overlapping_tf = paste0(tf_gene_name, '___', cell_type, '___', tf_region_type)
        ) %>%
        dplyr::select(gene_id, overlapping_tf) %>%
        distinct()

    # Define background as all genes present in the cluster file
    background_genes <- unique(cluster_dataframe$gene_id)
    n_background <- length(background_genes)

    # Restrict TF overlaps to background genes
    tf_overlap_dataframe <- tf_overlap_dataframe %>%
        filter(gene_id %in% background_genes)

    # Pre-compute per-TF target gene sets as a named list of character vectors
    tf_target_list <- tf_overlap_dataframe %>%
        group_by(overlapping_tf) %>%
        summarise(targets = list(unique(gene_id)), .groups = 'drop') %>%
        { setNames(.$targets, .$overlapping_tf) }

    # Pre-compute per-cluster gene sets
    cluster_gene_list <- cluster_dataframe %>%
        group_by(gene_cluster) %>%
        summarise(genes = list(unique(gene_id)), .groups = 'drop') %>%
        { setNames(.$genes, .$gene_cluster) }

    # Build all TF x cluster combinations
    combo_dataframe <- expand.grid(
        overlapping_tf = names(tf_target_list),
        gene_cluster   = names(cluster_gene_list),
        stringsAsFactors = FALSE
    )

    # Run Fisher exact and chi-square tests for each TF x cluster pair
    enrichment_dataframe <- lapply(seq_len(nrow(combo_dataframe)), function(i) {
        tf      <- combo_dataframe$overlapping_tf[i]
        cluster <- combo_dataframe$gene_cluster[i]

        tf_genes      <- tf_target_list[[tf]]
        cluster_genes <- cluster_gene_list[[cluster]]

        # Build 2x2 contingency table
        # Rows: in TF targets vs not; Columns: in cluster vs not
        a <- length(intersect(tf_genes, cluster_genes))   # in TF & in cluster
        b <- length(setdiff(tf_genes, cluster_genes))     # in TF & not in cluster
        c <- length(setdiff(cluster_genes, tf_genes))     # not in TF & in cluster
        d <- n_background - a - b - c                     # not in TF & not in cluster

        cont_matrix <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE)

        # Fisher exact test
        fisher_res <- fisher.test(cont_matrix, alternative = 'greater')

        # Chi-square test (with Yates continuity correction)
        chisq_res <- tryCatch(
            chisq.test(cont_matrix, correct = TRUE),
            warning = function(w) chisq.test(cont_matrix, correct = TRUE)
        )

        # Compute odds ratio and overlap stats
        data.frame(
            overlapping_tf       = tf,
            gene_cluster         = cluster,
            n_background         = n_background,
            n_tf_targets         = a + b,
            n_cluster_genes      = a + c,
            n_overlap            = a,
            odds_ratio           = fisher_res$estimate,
            fisher_pvalue        = fisher_res$p.value,
            chisq_statistic      = chisq_res$statistic,
            chisq_pvalue         = chisq_res$p.value,
            stringsAsFactors     = FALSE
        )
    }) %>% bind_rows()

    # Adjust p-values across all tests (BH correction)
    enrichment_dataframe <- enrichment_dataframe %>%
        mutate(
            fisher_padj = p.adjust(fisher_pvalue, method = 'BH'),
            chisq_padj  = p.adjust(chisq_pvalue, method = 'BH'),
            log2_odds_ratio = log2(odds_ratio),
            tf_gene_name=gsub('(.*?)___.*', '\\1', overlapping_tf),
            cell_type=gsub('.*?___(.*?)___.*', '\\1', overlapping_tf),
            tf_region_type=gsub('.*?___.*?___(.*)', '\\1', overlapping_tf)
        ) %>%
        arrange(fisher_pvalue)

    # Write results
    fwrite(enrichment_dataframe, outfile, sep = '\t')
    message(glue('Wrote {nrow(enrichment_dataframe)} TF x cluster enrichment results to {outfile}'))

}


# extract_gene_sets <- function(infile, outfile) {

#     # Parse k and membership threshold from outfile name
#     # e.g. ..._k7_membership0.5.tsv
#     selected_k           <- as.integer(sub('.*_k(\\d+)_membership.*', '\\1', basename(outfile)))
#     membership_threshold <- as.numeric(sub('.*_membership(.*)\\.tsv$', '\\1', basename(outfile)))

#     # Read cluster membership file
#     membership_dataframe <- fread(infile, sep = '\t')

#     # Filter by membership threshold and selected k
#     gene_set_dataframe <- membership_dataframe %>%
#         filter(membership_score >= membership_threshold) %>%
#         filter(!is.na(gene_name) & gene_name != '') %>%
#         mutate(gene_set = glue('ESC_DE-mfuzz_k{selected_k}-cluster_{cluster}')) %>%
#         dplyr::select(gene_name, gene_set) %>%
#         # dplyr::select(gene_name, gene_id, gene_set) %>%
#         arrange(gene_set, gene_name)

#     message(glue(
#         'k={selected_k}, threshold={membership_threshold}: ',
#         '{nrow(gene_set_dataframe)} genes across {n_distinct(gene_set_dataframe$gene_set)} clusters'
#     ))

#     # Write
#     fwrite(gene_set_dataframe, outfile, sep = '\t')

# }

#######################################################
#######################################################
########## S6. gProfiler enrichment
#######################################################
#######################################################

#############################################
########## 1. Run gProfiler
#############################################

run_gprofiler <- function(infile, outfile) {

    require(gprofiler2)

    # Read gene sets
    gene_sets_dataframe <- fread(infile, sep = '\t')

    # Build named list of gene vectors, one per cluster
    cluster_gene_list <- gene_sets_dataframe %>%
        group_by(cluster) %>%
        summarise(genes = list(gene_id), .groups = 'drop') %>%
        { setNames(.$genes, glue('Cluster_{.$cluster}')) }

    # Run gProfiler multi-query, one query per cluster
    gprofiler_result <- gost(
        query             = cluster_gene_list,
        organism          = 'hsapiens',
        ordered_query     = FALSE,
        multi_query       = FALSE,
        significant       = TRUE,
        exclude_iea       = TRUE,
        measure_underrepresentation = FALSE,
        evcodes           = TRUE,
        sources           = c('GO:BP', 'KEGG', 'REAC'),
        correction_method = 'fdr',
        user_threshold    = 0.05,
        custom_bg         = gene_sets_dataframe$gene_id
    )

    # Extract and tidy results
    if (is.null(gprofiler_result)) {
        result_dataframe <- data.frame()
        message('No significant enrichments found.')
    } else {
        result_dataframe <- gprofiler_result$result %>%
            mutate(
                query = as.integer(sub('Cluster_', '', query))
            ) %>% arrange(p_value)
    }

    # Write
    fwrite(result_dataframe, outfile, sep = '\t')
    message(glue('Wrote {nrow(result_dataframe)} enrichment results to {outfile}'))
}


# run_gprofiler <- function(infile, outfile) {

#     require(gprofiler2)

#     # Parse membership threshold from outfile name (e.g. ..._membership0.5.tsv)
#     membership_threshold <- as.numeric(sub('.*_membership(.*)\\.tsv$', '\\1', basename(outfile)))

#     # Read gene sets
#     gene_sets_dataframe <- fread(infile, sep = '\t')

#     # Filter by membership threshold
#     filtered_dataframe <- gene_sets_dataframe %>%
#         filter(membership_score >= membership_threshold)

#     message(glue(
#         'k={unique(filtered_dataframe$k)}, threshold={membership_threshold}: ',
#         '{nrow(filtered_dataframe)} genes across {n_distinct(filtered_dataframe$cluster)} clusters'
#     ))

#     # Build named list of gene vectors, one per cluster
#     cluster_gene_list <- filtered_dataframe %>%
#         group_by(cluster) %>%
#         summarise(genes = list(gene_id), .groups = 'drop') %>%
#         { setNames(.$genes, glue('Cluster_{.$cluster}')) }

#     # Run gProfiler multi-query, one query per cluster
#     gprofiler_result <- gost(
#         query             = cluster_gene_list,
#         organism          = 'hsapiens',
#         ordered_query     = FALSE,
#         multi_query       = FALSE,
#         significant       = TRUE,
#         exclude_iea       = TRUE,
#         measure_underrepresentation = FALSE,
#         evcodes           = TRUE,
#         sources           = c('GO:BP', 'KEGG', 'REAC'),
#         correction_method = 'fdr',
#         user_threshold    = 0.05,
#         custom_bg         = gene_sets_dataframe$gene_id
#     )

#     # Extract and tidy results
#     if (is.null(gprofiler_result)) {
#         result_dataframe <- data.frame()
#         message('No significant enrichments found.')
#     } else {
#         result_dataframe <- gprofiler_result$result %>%
#             dplyr::select(
#                 query, source, term_id, term_name,
#                 p_value, significant, term_size, query_size,
#                 intersection_size, precision, recall,
#                 parents, evidence_codes, intersection
#             ) %>%
#             mutate(
#                 k                    = unique(filtered_dataframe$k),
#                 membership_threshold = membership_threshold,
#                 cluster              = as.integer(sub('Cluster_', '', query))
#             ) %>%
#             arrange(cluster, p_value)
#     }

#     # Write
#     fwrite(result_dataframe, outfile, sep = '\t')
#     message(glue('Wrote {nrow(result_dataframe)} enrichment results to {outfile}'))
# }



#######################################################
#######################################################
########## S7. WGCNA
#######################################################
#######################################################

#############################################
########## 1. Scale-free topology
#############################################

run_wgcna_soft_threshold <- function(infile, outfile) {

    suppressPackageStartupMessages(require(WGCNA))
    suppressPackageStartupMessages(require(DESeq2))
    suppressPackageStartupMessages(require(patchwork))
    suppressPackageStartupMessages(require(ggplot2))

    # Disable WGCNA multi-threading: mclapply + foreach/doParallel conflict
    # causes "number of items to replace is not a multiple of replacement length"
    disableWGCNAThreads()

    # Read DESeq2 object
    dds <- readRDS(infile)

    # Pre-filter low-count genes (same threshold as prepare_clustering_data)
    keep_genes <- rowSums(counts(dds) >= 10) >= 6
    dds <- dds[keep_genes, ]
    message(glue('{sum(keep_genes)} genes pass count filter'))

    # VST normalization
    vst_mat <- assay(vst(dds, blind = TRUE))

    # Variance filter: keep top 50% most variable genes across all samples
    gene_vars <- apply(vst_mat, 1, var)
    variance_cutoff <- 0.4
    vst_filtered <- vst_mat[gene_vars > quantile(gene_vars, variance_cutoff), ]
    message(glue('{nrow(vst_filtered)} genes retained after top-{(1 - variance_cutoff) * 100}% variance filter'))

    # WGCNA expects samples x genes
    expr_matrix <- t(vst_filtered)

    # Check for excessive missing data or zero-variance genes
    gsg <- goodSamplesGenes(expr_matrix, verbose = 3)
    if (!gsg$allOK) {
        expr_matrix <- expr_matrix[gsg$goodSamples, gsg$goodGenes]
        message(glue('{sum(!gsg$goodSamples)} samples and {sum(!gsg$goodGenes)} genes removed by goodSamplesGenes'))
    }
    message(glue('Final expression matrix: {nrow(expr_matrix)} samples x {ncol(expr_matrix)} genes'))

    # Test soft-thresholding powers
    powers <- c(1:10, seq(12, 30, by = 2))
    sft <- pickSoftThreshold(
        expr_matrix,
        powerVector = powers,
        networkType = 'signed',
        verbose     = 5
    )

    # Assemble tidy results dataframe
    sft_dataframe <- sft$fitIndices %>%
        as.data.frame() %>%
        dplyr::rename(
            power          = Power,
            r_sq           = SFT.R.sq,
            truncated_r_sq = truncated.R.sq,
            mean_k         = mean.k.,
            median_k       = median.k.,
            max_k          = max.k.
        ) %>%
        mutate(
            signed_r_sq = -sign(slope) * r_sq,
            label       = as.character(power)
        )

    # Plot scale-free topology fit index
    p1 <- ggplot(sft_dataframe, aes(x = power, y = signed_r_sq)) +
        geom_line(color = 'steelblue') +
        geom_point(size = 2, color = 'steelblue') +
        geom_text(aes(label = label), hjust = -0.3, size = 3) +
        geom_hline(yintercept = 0.80, linetype = 'dashed', color = 'red') +
        scale_y_continuous(limits = c(NA, 1)) +
        labs(
            title = 'Scale-free topology fit',
            x     = 'Soft-thresholding power',
            y     = expression(paste('Scale-free fit ', R^2, ' (signed)'))
        ) +
        theme_classic(base_size = 13)

    # Plot mean connectivity
    p2 <- ggplot(sft_dataframe, aes(x = power, y = mean_k)) +
        geom_line(color = 'darkorange') +
        geom_point(size = 2, color = 'darkorange') +
        geom_text(aes(label = label), hjust = -0.3, size = 3) +
        labs(
            title = 'Mean connectivity',
            x     = 'Soft-thresholding power',
            y     = 'Mean connectivity k'
        ) +
        theme_classic(base_size = 13)

    # Combine and save
    combined_plot <- p1 + p2 + plot_annotation(
        title = glue('WGCNA soft-threshold | {nrow(expr_matrix)} samples × {ncol(expr_matrix)} genes | top {(1-variance_cutoff)*100}% variance')
    )
    ggsave(outfile, combined_plot, width = 12, height = 5)
    message(glue('Wrote scale-free topology plot to {outfile}'))

    # Write fit index table alongside the plot
    tsv_outfile <- sub('\\.png$', '.tsv', outfile)
    fwrite(sft_dataframe, tsv_outfile, sep = '\t')

}


# prepare_clustering_data <- function(infiles, outfile) {

#     # Split infiles: first is the DDS RDS, rest are DE TSVs
#     dds_file <- infiles[grepl('\\.rds$', infiles, ignore.case = TRUE)]
#     de_files  <- infiles[grepl('\\.tsv$', infiles, ignore.case = TRUE)]

#     # Load DESeq2 object
#     dds <- readRDS(dds_file)

#     # VST normalization (blind=FALSE: uses the design for dispersion estimation,
#     # giving per-gene stabilized values appropriate for downstream clustering)
#     vst_mat <- assay(vst(dds, blind = FALSE))

#     # Read all DE results and identify significantly DE genes
#     # (padj < 0.05, |log2FC| > 1 in at least one comparison)
#     de_genes <- lapply(de_files, function(f) {
#         dt <- fread(f)
#         dt[!is.na(padj) & padj < 0.01 & abs(log2FoldChange) > 1.5, gene_id]
#     })
#     sig_genes <- unique(unlist(de_genes))
#     message(glue('{length(sig_genes)} significant DE genes selected across {length(de_files)} comparisons'))

#     # Subset VST matrix to significant genes
#     vst_sig <- vst_mat[rownames(vst_mat) %in% sig_genes, , drop = FALSE]

#     # Build per-condition mean expression matrix
#     # (Mfuzz expects genes x timepoints, averaged over replicates)
#     conditions <- levels(factor(dds$condition))
#     mean_mat <- sapply(conditions, function(cond) {
#         cols <- colnames(vst_sig)[dds$condition == cond]
#         rowMeans(vst_sig[, cols, drop = FALSE])
#     })

#     # Order columns by timepoint (numeric sort on the hour value)
#     tp_order <- order(as.numeric(sub('.*_(\\d+)h$', '\\1', conditions)))
#     mean_mat <- mean_mat[, tp_order, drop = FALSE]

#     # Z-score each gene across timepoints (required by Mfuzz)
#     zscore_mat <- t(scale(t(mean_mat)))

#     # Remove genes with NA/zero variance (constant across timepoints)
#     keep <- rowSums(is.na(zscore_mat)) == 0
#     zscore_mat <- zscore_mat[keep, , drop = FALSE]
#     message(glue('{nrow(zscore_mat)} genes retained after removing zero-variance genes'))

#     # Save as a list with the z-scored matrix and the raw VST mean matrix
#     result <- list(
#         zscore_mat = zscore_mat,
#         vst_mean_mat = mean_mat[keep, , drop = FALSE],
#         sig_genes = rownames(zscore_mat)
#     )

#     saveRDS(result, outfile)

# }

#######################################################
#######################################################
########## S6. TF Expression
#######################################################
#######################################################

#############################################
########## 1. Map TF names
#############################################

map_tf_names <- function(infiles, outfile) {

    # Extract unique gene names from bulk expression TSV
    bulk_gene_names <- unique(na.omit(fread(infiles[1], sep='\t')$gene_name))

    # Extract unique TF gene names from regression coefficients HDF5 file
    tf_gene_names <- unique(gsub('(.*?)_.*', '\\1', rhdf5::h5read(infiles[2], 'coefs/axis1')))

    # Read HGNC dataframe
    hgnc_dataframe <- fread(infiles[3], sep='\t')

    # Split synonyms
    synonym_dataframe <- hgnc_dataframe %>%
        select(hgnc_id, symbol, alias_symbol) %>%
        separate_rows(alias_symbol, sep = '\\|') %>%
        pivot_longer(-hgnc_id) %>%
        select(hgnc_id, gene_name = value) %>%
        filter(gene_name != '') %>%
        distinct

    # Step 1: Direct match - TF names found verbatim in bulk gene list
    direct_match_dataframe <- data.frame(tf_name = tf_gene_names) %>%
        filter(tf_name %in% bulk_gene_names) %>%
        mutate(scanpy_name = tf_name, match_type = 'direct')

    cat(glue::glue('{nrow(direct_match_dataframe)} of {length(tf_gene_names)} TFs matched directly\n'))

    # Step 2: HGNC synonym match for TFs not directly found in bulk data
    unmatched_tf_names <- tf_gene_names[!tf_gene_names %in% direct_match_dataframe$tf_name]

    # Get hgnc IDs for bulk genes that have an HGNC entry
    bulk_hgnc_dataframe <- data.frame(scanpy_name = bulk_gene_names) %>%
        left_join(synonym_dataframe, by = c('scanpy_name' = 'gene_name')) %>%
        filter(!is.na(hgnc_id))

    # Match unmatched TFs to bulk genes via HGNC synonyms
    hgnc_match_dataframe <- data.frame(tf_name = unmatched_tf_names) %>%
        left_join(synonym_dataframe, by = c('tf_name' = 'gene_name')) %>%
        filter(!is.na(hgnc_id)) %>%
        inner_join(bulk_hgnc_dataframe, by = 'hgnc_id') %>%
        select(tf_name, scanpy_name, hgnc_id) %>%
        distinct %>%
        mutate(match_type = 'hgnc')

    cat(glue::glue('{length(unique(hgnc_match_dataframe$tf_name))} of {length(unmatched_tf_names)} unmatched TFs resolved via HGNC\n'))

    # Combine direct and HGNC matches into unified match table
    merged_matching_dataframe <- bind_rows(
        direct_match_dataframe %>%
            mutate(hgnc_id = NA_character_) %>%
            select(tf_name, scanpy_name, hgnc_id, match_type),
        hgnc_match_dataframe %>%
            select(tf_name, scanpy_name, hgnc_id, match_type)
    )

    # Report overall coverage
    n_matched <- length(unique(merged_matching_dataframe$tf_name))
    cat(glue::glue(
        '{n_matched} of {length(tf_gene_names)} TFs matched ({round(100*n_matched/length(tf_gene_names), 1)}%)\n',
        '  direct: {nrow(direct_match_dataframe)}\n',
        '  via HGNC: {length(unique(hgnc_match_dataframe$tf_name))}\n',
        '  unmatched: {length(tf_gene_names) - n_matched}'
    ))

    # Write
    fwrite(merged_matching_dataframe, outfile, sep='\t')

}

#############################################
########## 2. Get TF expression
#############################################

get_tf_expression <- function(infiles, outfile) {

    # Read TF mapping and expression data
    tf_mapping           <- fread(infiles[1], sep='\t')
    expression_dataframe <- fread(infiles[2], sep='\t')

    # Average expression per TF per timepoint (averaging over replicates)
    result_dataframe <- expression_dataframe %>%
        filter(gene_name %in% unique(tf_mapping$scanpy_name)) %>%
        mutate(timepoint = sub('_\\d+$', '', sample)) %>%
        left_join(tf_mapping %>% select(tf_name, scanpy_name) %>% distinct,
                  by = c('gene_name' = 'scanpy_name')) %>%
        group_by(tf_name, scanpy_name = gene_name, timepoint) %>%
        summarise(
            mean_tpm    = mean(tpm,    na.rm = TRUE),
            mean_counts = mean(counts, na.rm = TRUE),
            .groups = 'drop'
        )

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}


#######################################################
#######################################################
########## S8. Process extra datasets
#######################################################
#######################################################

#############################################
########## 1. Merge expression
#############################################

merge_expression_extra <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(AnnotationHub))
    suppressPackageStartupMessages(require(ensembldb))
    suppressPackageStartupMessages(require(tximport))
    suppressPackageStartupMessages(require(DESeq2))
    suppressPackageStartupMessages(require(GenomicFeatures))

    # Split off the trailing tx2gene reference file (see read_tx2gene()) from the per-sample
    # quant.sf files
    tx2gene_file <- infiles[length(infiles)]
    infiles <- infiles[-length(infiles)]

    # Get sample names
    sample_names <- basename(dirname(infiles))
    names(infiles) <- sample_names

    # Build tx2gene from the Salmon index's own GENCODE annotation (see read_tx2gene()). Gene
    # name/biotype labels still come from the Ensembl EnsDb - only used for human-readable
    # annotation, not count aggregation, so the narrower Ensembl transcript set doesn't matter here
    tx2gene <- read_tx2gene(tx2gene_file)

    ah <- AnnotationHub()
    edb <- ah[['AH109606']]  # Ensembl 109, matches Salmon index v49
    gene_annotation_dataframe <- genes(edb, columns = c('gene_id', 'gene_name', 'gene_biotype'), return.type = 'DataFrame') %>%
        as.data.frame() %>%
        dplyr::select(gene_id, gene_name, gene_biotype)

    # Import Salmon quantifications
    txi <- tximport(
        infiles,
        type            = 'salmon',
        tx2gene         = tx2gene,
        ignoreTxVersion = TRUE
    )

    # Build colData. Unlike merge_expression(), these extra datasets mix samples with a
    # technical source suffix (_IGO_<proj>_<n> or _GSM<accession>) and samples with none
    # (SOX17_KD batches). Condition is derived so that:
    #  - IGO- and GEO-sourced replicates of the same nominal timepoint stay distinct
    #    conditions (e.g. NE-72h_IGO vs NE-72h_GEO), rather than being pooled together
    #  - plain "<label>-<replicate>" samples (no source suffix) group by label only,
    #    same behavior as merge_expression()
    #  - QSER1_TET1_KO, BACH1_KO, HDAC2_KO, PCGF6_KO, and EZH2_KO labels bake a
    #    batch/technical-replicate number into every sample name (e.g. WT-B1-1, KOD0_1_1,
    #    WT_rep1, WT_RNA_Rep1), which would otherwise leave each batch as its own condition;
    #    these are matched and collapsed to the bare genotype/timepoint token
    #    (WT/QSER1KO/TET1KO/DKO, KOD0/KOD3/WTD0/WTD3, WT/HDAC2_KO1/HDAC2_KO2,
    #    WT/PCGF6KO1/PCGF6KO2, WT/Het/Null/Null_plus_EZH2) first, before the generic rules
    #    below run on everything else
    #  - PRC2_KO clone IDs (e.g. H1_E1K_P26, H1_E2K_PN21, H1_EED_LPR_DK1_DK10) are collapsed
    #    to the gene-level KO token (WT/E1K/E2K/EED/SUZ12), ignoring clone/passage suffixes -
    #    every clone of a given KO'd gene counts as one condition. Exception: H1_E2K_E1DK1/
    #    E1DK2 are EZH1;EZH2 double-KO clones (EZH1 knocked out on an EZH2-KO background,
    #    "E1DK" = EZH1 double-knockout), not plain EZH2-KO, so they get their own E1E2_DKO
    #    condition instead of being pooled into E2K - must be matched before the generic E2K
    #    rule below, which would otherwise also catch them
    #  - CBX4_KO bakes a replicate number into "CBX4_WT"/"CBX4_KO" - collapsed to the bare
    #    WT/KO token
    #  - PRC1_KD bakes a replicate number into each shRNA/KO arm (e.g. BCOR_shRNA_rep_1,
    #    KDM2B_KO_rep_1) and has one untransduced parental control (WT_H1_Cells, no
    #    replicate number) - collapsed to the bare arm token (BCOR_shRNA/Control_shRNA/
    #    Control2_shRNA/Ring1_RNF2_shRNA/KDM2B_KO) or WT
    #  - SOX4_SOX11_KO bakes both a genotype and a replicate number into each cell-type
    #    label (e.g. SOX11-SOX4-dKO-DE-rep2) - collapsed to "<genotype>_<cell_type>"
    #    (Ctrl_ES/Ctrl_DE/RCOR2_ES/RCOR2_DE/SOX11_ES/SOX11_DE/SOX4_ES/SOX4_DE/dKO_ES/dKO_DE),
    #    so PCA/filtering can group by genotype within each stage
    #  - KDM6_KO spans two GEO submission batches with different label shapes: a WT/KO1/KO2
    #    Day0/Day3/Day7 timecourse (only Day0 was downloaded) bakes a replicate number into
    #    WT_D0/KO1_D0/KO2_D0 (collapsed to WT/KO1/KO2), and a later batch with no WT of its
    #    own bakes a replicate number into KDM6A/KDM6B1/KDM6B2 KO labels (collapsed to the
    #    bare gene token) - both share the WT from the first batch as their reference
    #  - NE_differentiation_Xu (GSE279036, non-targeting set1 dual-SMADi timecourse) bakes a
    #    replicate number into each day label (e.g. NT_d4_set1_RNA-seq_rep1) - collapsed to
    #    the day token (NT_d0...NT_d10)
    condition <- sample_names
    condition <- sub('^Ctrl-(ES|DE)-rep\\d+$', 'Ctrl_\\1', condition)
    condition <- sub('^RCOR2-KO-(ES|DE)-rep\\d+$', 'RCOR2_\\1', condition)
    condition <- sub('^SOX11-SOX4-dKO-(ES|DE)-rep\\d+$', 'dKO_\\1', condition)
    condition <- sub('^SOX11-KO-(ES|DE)-rep\\d+$', 'SOX11_\\1', condition)
    condition <- sub('^SOX4-KO-(ES|DE)-rep\\d+$', 'SOX4_\\1', condition)
    condition <- sub('^Sample_(WT|DKO|QSER1KO|TET1KO)-B\\d+-\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(KOD0|KOD3|WTD0|WTD3)_\\d+_\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(WT|HDAC2_KO1|HDAC2_KO2)_rep\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(WT|PCGF6KO1|PCGF6KO2)_rep\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(WT|Het|Null|Null_plus_EZH2)_RNA_Rep\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_H1(_\\d+)?_GSM\\d+$', 'WT', condition)
    condition <- sub('^Sample_H1_(E1K|EED|SUZ12)_.*_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_H1_E2K_E1DK\\d+_GSM\\d+$', 'E1E2_DKO', condition)
    condition <- sub('^Sample_H1_E2K_.*_GSM\\d+$', 'E2K', condition)
    condition <- sub('^Sample_CBX4_(WT|KO)_\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_WT_H1_Cells_GSM\\d+$', 'WT', condition)
    condition <- sub('^Sample_(BCOR_shRNA|Control_shRNA|Control2_shRNA|Ring1_RNF2_shRNA|KDM2B_KO)_rep_\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(WT|KO1|KO2)_D0_rep\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(KDM6A|KDM6B1|KDM6B2)_\\d+_KO_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_ESC_(shA32B|shCTR)_\\d+_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(WT|TADA2BKO)\\d+_E8_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_(CTRL|CDKO)\\d+_hESC_bulkRNAseq_GSM\\d+$', '\\1', condition)
    condition <- sub('^Sample_NT_(d\\d+)_set1_RNA-seq_rep\\d+_GSM\\d+$', 'NT_\\1', condition)
    condition <- gsub('-\\d+_IGO_\\d+_\\d+$', '_IGO', condition)
    condition <- gsub('-\\d+_GSM\\d+$', '_GEO', condition)
    condition <- gsub('-\\d+$', '', condition)

    sample_dataframe <- data.frame(
        sample    = sample_names,
        condition = condition,
        row.names = sample_names
    )

    # Create DESeq2 object
    dds <- DESeqDataSetFromTximport(
        txi     = txi,
        colData = sample_dataframe,
        design  = ~ condition
    )

    # Filter low-count genes
    dds <- dds[rowSums(counts(dds)) >= 10, ]

    # Save DESeq2 object
    dds_outfile <- sub('\\.tsv$', '_dds.rds', outfile)
    saveRDS(dds, dds_outfile)

    # Build count and TPM dataframes
    count_dataframe <- counts(dds) %>%
        as.data.frame() %>%
        rownames_to_column('gene_id')

    tpm_dataframe <- txi$abundance[rownames(dds), , drop = FALSE] %>%
        as.data.frame() %>%
        rownames_to_column('gene_id')

    # Pivot to long format and join annotations
    counts_long <- count_dataframe %>%
        pivot_longer(-gene_id, names_to = 'sample', values_to = 'counts')

    tpm_long <- tpm_dataframe %>%
        pivot_longer(-gene_id, names_to = 'sample', values_to = 'tpm')

    expression_dataframe <- counts_long %>%
        left_join(tpm_long, by = c('gene_id', 'sample')) %>%
        left_join(gene_annotation_dataframe, by = 'gene_id') %>%
        dplyr::select(gene_id, gene_name, gene_biotype, sample, counts, tpm)

    # Save long format
    fwrite(expression_dataframe, outfile, sep = '\t')

}

#############################################
########## 2. PCA
#############################################

# Shared by run_pca_extra and filter_samples_extra: runs vst+PCA on a dds object,
# colored/grouped by condition, saving a PNG plot plus a companion text file of PC
# coordinates (same basename as outfile, .png swapped for .txt).
plot_pca <- function(dds, outfile, title) {

    suppressPackageStartupMessages(require(DESeq2))
    suppressPackageStartupMessages(require(ggplot2))

    # Variance-stabilizing transform (standard pre-PCA normalization for DESeq2 objects)
    vsd <- vst(dds, blind = TRUE)

    # Run PCA via DESeq2's built-in helper, colored/grouped by condition
    pca_dataframe <- plotPCA(vsd, intgroup = 'condition', returnData = TRUE)
    percent_var <- round(100 * attr(pca_dataframe, 'percentVar'))

    # Plot
    pca_plot <- ggplot(pca_dataframe, aes(PC1, PC2, color = condition)) +
        geom_point(size = 3) +
        xlab(glue('PC1: {percent_var[1]}% variance')) +
        ylab(glue('PC2: {percent_var[2]}% variance')) +
        coord_fixed() +
        theme_classic(base_size = 13) +
        ggtitle(title)

    # Save plot
    ggsave(outfile, pca_plot, width = 7, height = 6, dpi = 300)

    # Save PC coordinates alongside the plot
    coordinates_outfile <- sub('\\.png$', '.txt', outfile)
    pca_dataframe %>%
        as.data.frame() %>%
        rownames_to_column('sample') %>%
        fwrite(coordinates_outfile, sep = '\t')

}

run_pca_extra <- function(infile, outfile) {

    # Load DESeq2 object
    dds <- readRDS(infile)

    # PCA
    plot_pca(dds, outfile, title = basename(dirname(infile)))

}

#############################################
########## 3. Filter samples
#############################################

filter_samples_extra <- function(infile, outfile) {

    suppressPackageStartupMessages(require(DESeq2))

    # Load DESeq2 object
    dds <- readRDS(infile)
    dataset_name <- basename(dirname(infile))

    # Select samples to keep. Condition strings look like "Sample_NE-72h_IGO"/"_GEO"
    # (NE_differentiation), "Sample_24h-G-12-RNA"/"Sample_24h-NT-RNA"/"Sample_24h-S-10-RNA"
    # (SOX17_KD batches), where the token right after the timepoint/line label identifies
    # the perturbation ("G" = GATA6 KD, "S" = SOX17 KD, "NC"/"NT" = control), or the bare
    # genotype/timepoint tokens produced by merge_expression_extra's dataset-specific
    # collapsing ("WT"/"QSER1KO"/"TET1KO"/"DKO" for QSER1_TET1_KO, "KOD0"/"KOD3"/"WTD0"/"WTD3"
    # for BACH1_KO).
    if (dataset_name == 'NE_differentiation') {

        # Keep IGO-sequenced samples only, drop the GEO-deposited ones
        keep <- grepl('_IGO$', colData(dds)$condition)

    } else if (dataset_name == 'QSER1_TET1_KO') {

        # Keep WT and the QSER1/TET1 double-KO only, drop the single QSER1KO/TET1KO KOs
        keep <- colData(dds)$condition %in% c('WT', 'DKO')

    } else if (dataset_name == 'BACH1_KO') {

        # Keep Day0 samples only, drop Day3
        keep <- colData(dds)$condition %in% c('KOD0', 'WTD0')

    } else if (dataset_name == 'HDAC2_KO') {

        # WT vs the two independent KO clones - no samples to drop
        keep <- colData(dds)$condition %in% c('WT', 'HDAC2_KO1', 'HDAC2_KO2')

    } else if (dataset_name == 'PRC2_KO') {

        # WT vs each PRC2 subunit KO plus the EZH1;EZH2 double-KO - keep every group
        keep <- colData(dds)$condition %in% c('WT', 'E1K', 'E2K', 'E1E2_DKO', 'EED', 'SUZ12')

    } else if (dataset_name == 'PCGF6_KO') {

        # WT vs the two independent PCGF6-KO clones - no samples to drop
        keep <- colData(dds)$condition %in% c('WT', 'PCGF6KO1', 'PCGF6KO2')

    } else if (dataset_name == 'EZH2_KO') {

        # WT vs Het vs Null vs Null+EZH2 rescue - no samples to drop
        keep <- colData(dds)$condition %in% c('WT', 'Het', 'Null', 'Null_plus_EZH2')

    } else if (dataset_name == 'TET_TKO') {

        # WT vs TET triple-KO - no samples to drop. Condition values are "Sample_WT_GEO"/
        # "Sample_TKO_GEO" (caught by the generic GEO-suffix fallback rule below, since
        # TET_TKO has no dataset-specific collapsing rule of its own)
        keep <- colData(dds)$condition %in% c('Sample_WT_GEO', 'Sample_TKO_GEO')

    } else if (dataset_name %in% c('CBX4_KO', 'PRC1_KD', 'ANP32B_KD', 'TADA2B_KO', 'TET1_KO_Hsu', 'NE_differentiation_Xu')) {

        # No filtering requested - keep every sample present in the merged dds
        keep <- rep(TRUE, ncol(dds))

    } else if (dataset_name == 'KDM6_KO') {

        # Keep the Day0 WT/KO1/KO2 timecourse batch only - drop the KDM6A/KDM6B1/KDM6B2 batch
        # (KO1/KO2 gene identity unspecified in GEO metadata)
        keep <- colData(dds)$condition %in% c('WT', 'KO1', 'KO2')

    } else {

        # SOX17_KD_Batch_I / SOX17_KD_Batch_II: keep NC/NT controls and SOX17 (S) knockdowns,
        # drop GATA6 (G) knockdowns
        perturbation_code <- sapply(strsplit(as.character(colData(dds)$condition), '-'), `[`, 2)
        keep <- perturbation_code %in% c('NC', 'NT', 'S')

        # SOX17_KD_Batch_II also has a 48h timepoint - keep 24h samples only
        if (dataset_name == 'SOX17_KD_Batch_II') {
            keep <- keep & grepl('_24h-', colData(dds)$condition)
        }

    }

    dds_filtered <- dds[, keep]
    dds_filtered$condition <- droplevels(dds_filtered$condition)

    # Save filtered DESeq2 object
    saveRDS(dds_filtered, outfile)

    # PCA on the filtered samples
    pca_outfile <- sub('_dds\\.rds$', '-pca.png', outfile)
    plot_pca(dds_filtered, pca_outfile, title = dataset_name)

}

#############################################
########## 3b. Filter samples (SOX4/SOX11/RCOR2 KO)
#############################################

# Splits the SOX4_SOX11_KO merged dds into 4 datasets - one per cell stage (ES/DE) x sample
# group - so RCOR2-KO (a distinct perturbation from the same batch) and the SOX4/SOX11
# genotypes are compared separately, each against the shared Ctrl. additional_params is
# c(cell_type, group), where cell_type is 'ES'/'DE' and group is 'ctrl_rcor2'/'sox_ko'.
filter_samples_sox_rcor <- function(infile, outfile, additional_params) {

    suppressPackageStartupMessages(require(DESeq2))

    cell_type <- additional_params[1]
    group     <- additional_params[2]

    # Load DESeq2 object
    dds <- readRDS(infile)

    # Condition is "<genotype>_<cell_type>" (e.g. "SOX4_ES", "Ctrl_DE") - split back into
    # genotype and cell_type to select on each independently
    condition_parts <- strsplit(as.character(colData(dds)$condition), '_')
    genotype <- sapply(condition_parts, `[`, 1)
    sample_cell_type <- sapply(condition_parts, `[`, 2)

    # ctrl_rcor2: Ctrl vs RCOR2-KO. sox_ko: Ctrl vs the SOX4/SOX11 single and double KOs
    genotypes_keep <- if (group == 'ctrl_rcor2') c('Ctrl', 'RCOR2') else c('Ctrl', 'SOX4', 'SOX11', 'dKO')

    keep <- (sample_cell_type == cell_type) & (genotype %in% genotypes_keep)
    dds_filtered <- dds[, keep]
    dds_filtered$condition <- droplevels(dds_filtered$condition)

    # Save filtered DESeq2 object
    saveRDS(dds_filtered, outfile)

    # PCA on the filtered samples
    pca_outfile <- sub('_dds\\.rds$', '-pca.png', outfile)
    plot_pca(dds_filtered, pca_outfile, title = paste0('SOX4_SOX11_KO - ', cell_type, ' - ', group))

}

#############################################
########## 4. Volcano plot
#############################################

plot_volcano_extra <- function(infile, outfile, additional_params) {

    suppressPackageStartupMessages(require(ggplot2))
    suppressPackageStartupMessages(require(ggrepel))

    # Genes to ring/label, if present in this comparison's results
    highlight_genes <- additional_params

    # Significance thresholds
    padj_cutoff <- 0.05
    lfc_cutoff  <- 1

    de_dataframe <- fread(infile) %>%
        filter(!is.na(padj), !is.na(log2FoldChange)) %>%
        mutate(
            neg_log10_padj = -log10(padj),
            status = factor(case_when(
                padj < padj_cutoff & log2FoldChange >=  lfc_cutoff ~ 'Up',
                padj < padj_cutoff & log2FoldChange <= -lfc_cutoff ~ 'Down',
                TRUE ~ 'NS'
            ), levels = c('Down', 'NS', 'Up')),
            is_marker = gene_name %in% highlight_genes
        )

    # Some marker symbols map to more than one Ensembl gene_id (distinct paralogous loci
    # sharing a gene_name); keep only the most significant one per symbol so each marker
    # is ringed/labeled once
    marker_dataframe <- de_dataframe %>%
        filter(is_marker) %>%
        group_by(gene_name) %>%
        slice_min(padj, n = 1, with_ties = FALSE) %>%
        ungroup()

    comparison <- sub('-volcano\\.png$', '', basename(outfile))
    n_up   <- sum(de_dataframe$status == 'Up')
    n_down <- sum(de_dataframe$status == 'Down')
    count_colors <- c(Down = '#2a78d6', Up = '#e34948')

    volcano_plot <- ggplot(de_dataframe, aes(log2FoldChange, neg_log10_padj)) +
        geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 'dashed', color = '#c3c2b7') +
        geom_hline(yintercept = -log10(padj_cutoff), linetype = 'dashed', color = '#c3c2b7') +
        geom_point(aes(color = status), size = 1.3, alpha = 0.6) +
        geom_point(data = marker_dataframe,
                    shape = 21, size = 3.2, stroke = 0.9, color = '#0b0b0b', fill = NA) +
        geom_text_repel(
            data = marker_dataframe, aes(label = gene_name),
            size = 3.5, color = '#0b0b0b', fontface = 'bold',
            max.overlaps = Inf, box.padding = 0.6, min.segment.length = 0, segment.color = '#0b0b0b'
        ) +
        # Significant DEG counts, large and bold in the top corners (down=blue/left,
        # up=red/right) matching the point colors below, rather than buried in the subtitle
        annotate('text', x = -Inf, y = Inf, label = n_down, color = count_colors[['Down']],
                 fontface = 'bold', size = 9, hjust = -0.2, vjust = 1.3) +
        annotate('text', x = Inf, y = Inf, label = n_up, color = count_colors[['Up']],
                 fontface = 'bold', size = 9, hjust = 1.2, vjust = 1.3) +
        scale_color_manual(values = c('Down' = '#2a78d6', 'NS' = '#c3c2b7', 'Up' = '#e34948')) +
        # Extra headroom above the highest point (mult upper bound) so the count labels above
        # never collide with real data, regardless of how tall a given comparison's -log10(padj)
        # range happens to be
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.18))) +
        labs(
            title    = comparison,
            subtitle = paste(strwrap(sprintf('padj < %.2f, |log2FC| >= %d; ringed = mesendoderm markers', padj_cutoff, lfc_cutoff), width = 60), collapse = '\n'),
            x = 'log2 fold change', y = expression(-log[10]~'(adjusted p-value)'), color = NULL
        ) +
        theme_classic(base_size = 13) +
        theme(legend.position = 'top', plot.margin = margin(t = 20, r = 10, b = 5, l = 5))

    ggsave(outfile, volcano_plot, width = 8, height = 7, dpi = 300)

}

#############################################
########## 5. GSEA bridge plot
#############################################

# Pathways are fixed/project-wide, not per-call parameters. Uses fgsea's internal
# plotEnrichmentData() (curve + tick positions per pathway) since fgsea::plotEnrichment() only
# supports one pathway per plot; the three are then overlaid manually to match a multi-signature
# "bridge" plot style. Same three pathways (and same gene-set file paths) as plot_gsea_bridge()
# in the sandbox038-polycomb_perturbation_rnaseq pipeline, so NES values stay comparable across
# both pipelines. BHATTACHARYA_EMBRYONIC_STEM_CELL (MSigDB C2) is pulled live via msigdbr rather
# than baked into a static gene_name/gene_set TSV like the other two pathways - this DE pipeline
# is gene_name (Symbol)-keyed, and msigdbr's gene_symbol column already gives HGNC symbols
# directly, so no ID mapping is needed.
suppressPackageStartupMessages(require(msigdbr))
bhattacharya_genes_extra <- msigdbr(species = 'Homo sapiens', collection = 'C2') %>%
    filter(gs_name == 'BHATTACHARYA_EMBRYONIC_STEM_CELL') %>%
    pull(gene_symbol) %>%
    unique()

BRIDGE_PATHWAYS_EXTRA <- list(
    list(name = 'Mesendoderm differentiation (DE-4.1)',
         geneset_file = '/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/hotspot_perturbseq/DE-hotspot_modules_20260624.tsv',
         geneset_name = 'DE-4.1',
         color = '#d9752b'),
    list(name = 'Chemical synaptic transmission',
         geneset_file = '/home/torred1/pipelines/tf-perturbseq/bulk-rnaseq/data/perturbseq-regression/s03-gsea.dir/02-gene_sets/gmt/GO_Biological_Process_2026.tsv',
         geneset_name = 'Chemical Synaptic Transmission (GO:0007268)',
         color = '#2f9e6e'),
    list(name = 'Bhattacharya ESC (MSigDB)',
         geneset_name = 'BHATTACHARYA_EMBRYONIC_STEM_CELL',
         genes = bhattacharya_genes_extra,
         color = '#a13a8f')
)

plot_gsea_bridge_extra <- function(infile, outfile) {

    # Library
    suppressPackageStartupMessages(require(fgsea))
    suppressPackageStartupMessages(require(ggplot2))

    # Build ranked stats from shrunk log2FoldChange, keyed by gene symbol -- drop genes with no
    # symbol or no log2FoldChange, and keep only the most significant row per symbol (input is
    # already padj-sorted, same paralogous-Ensembl-ID situation plot_volcano_extra dedups for)
    de_dataframe <- fread(infile) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(log2FoldChange)) %>%
        distinct(gene_name, .keep_all = TRUE)
    stats <- setNames(de_dataframe$log2FoldChange, de_dataframe$gene_name)
    n_genes <- length(stats)

    # Get comparison name
    comparison <- sub('-gsea_bridge\\.png$', '', basename(outfile))

    # Loop over pathways, computing enrichment stats and curve/tick data for each
    curve_list <- list()
    tick_list  <- list()
    label_list <- list()

    for (i in seq_along(BRIDGE_PATHWAYS_EXTRA)) {

        p <- BRIDGE_PATHWAYS_EXTRA[[i]]

        # Get gene set: either a precomputed vector (msigdbr-sourced pathways) or a lookup into
        # a static gene_name/gene_set TSV
        if (!is.null(p$genes)) {
            genes <- p$genes
        } else {
            geneset_dataframe <- fread(p$geneset_file)
            genes <- geneset_dataframe[gene_set == p$geneset_name]$gene_name
        }

        # Run fgsea for NES/padj
        fgsea_result <- fgsea(pathways = setNames(list(genes), p$geneset_name), stats = stats, minSize = 9, maxSize = 5000, eps = 0)

        # Get curve and tick positions
        plot_data <- fgsea:::plotEnrichmentData(genes, stats)
        curve_list[[i]] <- plot_data$curve %>% mutate(pathway = p$name)
        tick_list[[i]]  <- plot_data$ticks %>% mutate(pathway = p$name, tick_row = i)

        # Build significance label
        padj <- fgsea_result$padj[1]
        stars <- case_when(
            is.na(padj)  ~ 'NA',
            padj < 1e-4  ~ '****',
            padj < 1e-3  ~ '***',
            padj < 1e-2  ~ '**',
            padj < 5e-2  ~ '*',
            TRUE         ~ 'n.s.'
        )
        label_list[[i]] <- sprintf('%s (NES=%.2f, %s)', p$name, fgsea_result$NES[1], stars)

    }

    curve_dataframe <- bind_rows(curve_list)
    tick_dataframe  <- bind_rows(tick_list)

    # Stack tick rows in fixed bands below the curve
    curve_min   <- min(c(curve_dataframe$ES, 0)) - 0.05
    band_height <- 0.07
    tick_dataframe <- tick_dataframe %>%
        mutate(
            y1 = curve_min - (tick_row - 1) * (band_height + 0.02),
            y0 = y1 - band_height
        )

    colors <- setNames(sapply(BRIDGE_PATHWAYS_EXTRA, function(p) p$color), sapply(BRIDGE_PATHWAYS_EXTRA, function(p) p$name))

    # Plot
    bridge_plot <- ggplot() +
        geom_hline(yintercept = 0, color = 'black', linewidth = 0.3) +
        geom_line(data = curve_dataframe, aes(rank, ES, color = pathway), linewidth = 1) +
        geom_segment(data = tick_dataframe, aes(x = rank, xend = rank, y = y0, yend = y1, color = pathway), linewidth = 0.3) +
        scale_color_manual(values = colors, guide = 'none') +
        labs(title = comparison, x = 'Gene rank', y = 'Running enrichment score') +
        theme_classic(base_size = 13) +
        theme(plot.title = element_text(face = 'bold'))

    # Add colored NES/significance labels, one line per pathway
    label_y_start <- max(curve_dataframe$ES) + 0.22
    for (i in seq_along(BRIDGE_PATHWAYS_EXTRA)) {
        bridge_plot <- bridge_plot + annotate('text', x = n_genes * 0.03, y = label_y_start - (i - 1) * 0.11,
                                                label = label_list[[i]], color = BRIDGE_PATHWAYS_EXTRA[[i]]$color,
                                                hjust = 0, size = 4.2, fontface = 'bold')
    }

    ggsave(outfile, bridge_plot, width = 8, height = 6.5, dpi = 300)

}

#############################################
########## 9. GSEA (clusterProfiler)
#############################################

# infiles[1] is the DE comparison table; infiles[-1] are the gene-set collection files (5 GMT
# collections + Hotspot DE-4.1-family submodules), resolved and attached by the ruffus
# @transform + add_inputs() decorator in pipeline-bulk-rnaseq.py - no hardcoded directory here.
run_gsea_clusterprofiler_extra <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(clusterProfiler))

    infile <- infiles[1]
    geneset_files <- infiles[-1]

    # Build ranked gene list from shrunk log2FoldChange, keyed by gene symbol -- drop genes with
    # no symbol, and keep only the most significant row per symbol (input is already padj-sorted,
    # same dedup plot_gsea_bridge_extra uses). clusterProfiler::GSEA requires a decreasing-sorted
    # list.
    de_dataframe <- fread(infile) %>%
        filter(!is.na(gene_name) & gene_name != '' & !is.na(log2FoldChange)) %>%
        distinct(gene_name, .keep_all = TRUE)
    gene_list <- sort(setNames(de_dataframe$log2FoldChange, de_dataframe$gene_name), decreasing = TRUE)

    # Run GSEA against every gene-set collection file, tagging each result with its source
    # collection, and combine into one table
    # nPermSimple = 10000 (up from fgsea's 1000 default): a handful of gene sets per comparison
    # otherwise fail fgsea's multilevel p-value estimation ("unbalanced (positive and negative)
    # gene-level statistic values") and come back with NES/pval/padj = NA, which clusterProfiler
    # then drops from @result entirely - so the term silently vanishes from the output table for
    # that one comparison. The larger simple-permutation pool lets the multilevel step bracket
    # those p-values and keep the rows.
    gsea_dataframe <- rbindlist(lapply(geneset_files, function(geneset_file) {
        term2gene <- as.data.frame(fread(geneset_file)[, .(gene_set, gene_name)])
        gsea_result <- GSEA(gene_list, TERM2GENE = term2gene, minGSSize = 9, maxGSSize = 5000,
                             pvalueCutoff = 1, eps = 0, nPermSimple = 10000)
        result_dataframe <- as.data.frame(gsea_result@result)
        result_dataframe$collection <- sub('\\.tsv$', '', basename(geneset_file))
        result_dataframe
    }))

    # Also run GSEA against BHATTACHARYA_EMBRYONIC_STEM_CELL (MSigDB C2). No on-disk gene-set
    # file for this one - bhattacharya_genes_extra is pulled live via msigdbr() once at
    # source-time above (see BRIDGE_PATHWAYS_EXTRA), reused here rather than re-fetched.
    bhattacharya_term2gene <- data.frame(gene_set = 'BHATTACHARYA_EMBRYONIC_STEM_CELL',
                                          gene_name = bhattacharya_genes_extra)
    bhattacharya_result <- GSEA(gene_list, TERM2GENE = bhattacharya_term2gene, minGSSize = 9,
                                 maxGSSize = 5000, pvalueCutoff = 1, eps = 0, nPermSimple = 10000)
    bhattacharya_dataframe <- as.data.frame(bhattacharya_result@result)
    bhattacharya_dataframe$collection <- 'MSigDB_C2_Bhattacharya'

    gsea_dataframe <- rbindlist(list(gsea_dataframe, bhattacharya_dataframe))
    setcolorder(gsea_dataframe, c('collection', setdiff(names(gsea_dataframe), 'collection')))
    setorder(gsea_dataframe, pvalue)

    # Write
    fwrite(gsea_dataframe, outfile, sep = '\t')

}

#############################################
########## 11. Microarray track (LSD1_KD, TCF7L1_KD)
#############################################

# Registry-driven limma/oligo track parallel to the Salmon -> DESeq2 S7 track. The dataset
# registry (GEO accession, platform) lives in pipeline-bulk-rnaseq.py (MICROARRAY_DATASETS), not
# here. The differential-expression table(s) it eventually produces land in
# 06-differential_expression/<dataset>/ and are picked up by plotVolcanoExtra /
# plotGseaBridgeExtra / runGseaClusterProfilerExtra exactly like the DESeq2 datasets (those tasks
# only need gene_name / log2FoldChange / padj, padj-sorted).

# 1. Download raw microarray files from GEO, scoped to the GSMs listed in the hand-curated
# sample sheet (gsm_id, sample_name - Denis's own naming, not GEO's title wording). Both
# GSE24844 and GSE69911 bundle their raw files in a single series-level _RAW.tar (confirmed via
# GEO's FTP listing), so both platforms fetch the same way here; genotype/treatment parsing of
# sample_name happens in a later step, not this one.
download_microarray_raw <- function(infiles, outfile, additional_params) {

    suppressPackageStartupMessages(require(GEOquery))

    sample_table <- fread(infiles[1], header = TRUE, fill = TRUE)[, .(gsm_id, sample_name)]
    geo_id       <- additional_params[1]
    raw_dir      <- dirname(outfile)
    dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

    # Raw intensity files only - excludes Affymetrix's .chp.gz analysis-output siblings that
    # share the same GSM<id> prefix in the tarball (GSE69911: one CEL.gz + one chp.gz per GSM)
    list_raw_files <- function() {
        hits <- list.files(raw_dir, pattern = '^GSM', full.names = FALSE, recursive = TRUE)
        basename(hits[grepl('\\.(CEL|txt)\\.gz$', hits, ignore.case = TRUE)])
    }

    # Download + untar the series raw tarball unless the listed GSMs' raw files are already
    # extracted. getGEOSuppFiles drops the tar either directly in baseDir or in a
    # baseDir/<geo_id>/ subdir depending on version - handle both.
    already_have <- sapply(sample_table$gsm_id, function(g) any(grepl(paste0('^', g, '(_|\\.)'), list_raw_files())))
    if (!all(already_have)) {
        getGEOSuppFiles(geo_id, baseDir = raw_dir, makeDirectory = FALSE, filter_regex = 'RAW\\.tar$')
        tar_hits <- list.files(raw_dir, pattern = 'RAW\\.tar$', recursive = TRUE, full.names = TRUE)
        stopifnot(length(tar_hits) == 1)
        untar(tar_hits[1], exdir = raw_dir)
    }

    # Match each listed GSM to its extracted raw file
    extracted <- list_raw_files()
    sample_table[, raw_file := sapply(gsm_id, function(g) {
        hit <- grep(paste0('^', g, '(_|\\.)'), extracted, value = TRUE)
        if (length(hit) != 1) stop(glue('Expected exactly 1 raw file for {g}, found {length(hit)}'))
        hit
    })]

    # Flatten any nested download subdir for the kept raw files
    for (f in list.files(raw_dir, recursive = TRUE, full.names = TRUE)) {
        if (basename(f) %in% sample_table$raw_file && dirname(f) != raw_dir) {
            file.rename(f, file.path(raw_dir, basename(f)))
        }
    }

    # Prune only download debris - the tarball and any GSM-prefixed file not in this dataset's
    # keep list (other series samples, .chp.gz siblings). Never sweeps raw_dir wholesale: the
    # job's own logs/ subdirectory also lives here and must survive while the job is running.
    unlink(list.files(raw_dir, pattern = 'RAW\\.tar$', full.names = TRUE))
    gsm_hits <- list.files(raw_dir, pattern = '^GSM', full.names = TRUE, recursive = TRUE)
    unlink(gsm_hits[!(basename(gsm_hits) %in% sample_table$raw_file)])
    for (d in list.dirs(raw_dir, recursive = FALSE)) {
        if (basename(d) != 'logs' && length(list.files(d, all.files = TRUE, no.. = TRUE)) == 0) unlink(d, recursive = TRUE)
    }

    fwrite(sample_table, outfile, sep = '\t')
    glue('{nrow(sample_table)} samples + raw files kept in {raw_dir}')

}

# 2. Parse sample_name into genotype/treatment/replicate/label. sample_name is Denis's own
# naming (not GEO's), and its convention differs per dataset, so this dispatches on dataset name
# (recovered from the outfile path) to a small per-dataset regex - same pattern
# filter_samples_extra() already uses. Keeps the genotype|treatment|replicate|label schema the
# PCA/DE steps already expect, and carries raw_file through untouched for the normalize step.
parse_microarray_sample_metadata <- function(infiles, outfile) {

    sample_table <- fread(infiles[1])
    dataset_name <- sub('-sample_metadata\\.tsv$', '', basename(outfile))

    if (dataset_name == 'LSD1_KD') {

        # sample_name e.g. "LSD1_KD_ESC_rep1" / "Control_ESC_DMSO_rep2"
        parts <- regmatches(sample_table$sample_name,
                             regexec('^(LSD1_KD|Control)_ESC(_DMSO)?_rep([0-9]+)$', sample_table$sample_name))
        stopifnot(all(lengths(parts) == 4))
        sample_table[, genotype  := sapply(parts, function(p) fifelse(p[2] == 'LSD1_KD', 'LSD1_KD', 'control'))]
        sample_table[, treatment := sapply(parts, function(p) fifelse(p[3] == '_DMSO', 'DMSO', 'none'))]
        sample_table[, replicate := as.integer(sapply(parts, `[`, 4))]

    } else if (dataset_name == 'TCF7L1_KD') {

        # sample_name e.g. "H9_TCF7L1_siRNA_Day_3_rep1" - Day 3 is a fixed timepoint (every arm),
        # not a treatment variable, so treatment is constant 'none' here
        parts <- regmatches(sample_table$sample_name,
                             regexec('^H9_(No_siRNA|Non_Silencing_siRNA|TCF7L1_siRNA)_Day_3_rep([0-9]+)$', sample_table$sample_name))
        stopifnot(all(lengths(parts) == 3))
        sample_table[, genotype := sapply(parts, function(p) fcase(
            p[2] == 'No_siRNA',             'no_siRNA',
            p[2] == 'Non_Silencing_siRNA',  'non_silencing',
            p[2] == 'TCF7L1_siRNA',         'TCF7L1_KD'
        ))]
        sample_table[, treatment := 'none']
        sample_table[, replicate := as.integer(sapply(parts, `[`, 3))]

    } else {
        stop(glue('No sample_name parser registered for dataset {dataset_name}'))
    }

    sample_table[, label := sample_name]
    setcolorder(sample_table, c('gsm_id', 'sample_name', 'genotype', 'treatment', 'replicate', 'label', 'raw_file'))

    dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
    fwrite(sample_table, outfile, sep = '\t')
    glue('{nrow(sample_table)} samples ({uniqueN(sample_table$genotype)} genotypes, {uniqueN(sample_table$treatment)} treatments)')

}

# 3. Normalize (platform-dispatched). infiles[1] is the sample-metadata TSV from
# parse_microarray_sample_metadata() (raw_file column + the sibling 01-raw/ dir locate the raw
# files); additional_params[1] is the platform ('agilent'/'affymetrix'). Writes a log2 gene x
# sample matrix - no sample_metadata copy alongside (PCA/DE read it straight from
# 02-sample_metadata/ via add_inputs, no need to duplicate it here).
normalize_microarray <- function(infiles, outfile, additional_params) {

    metadata_file   <- infiles[1]
    sample_metadata <- fread(metadata_file)
    platform        <- additional_params[1]
    raw_dir         <- file.path(dirname(dirname(metadata_file)), '01-raw')
    raw_paths       <- file.path(raw_dir, sample_metadata$raw_file)
    stopifnot(all(file.exists(raw_paths)))

    if (platform == 'agilent') {

        suppressPackageStartupMessages(require(limma))

        # Read raw Agilent one-colour feature-extraction files, background-correct (normexp) +
        # quantile-normalize between arrays, drop control probes, collapse probes to genes
        elist <- read.maimages(raw_paths, source = 'agilent', green.only = TRUE)
        colnames(elist$E) <- sample_metadata$gsm_id
        elist <- backgroundCorrect(elist, method = 'normexp', offset = 50)
        elist <- normalizeBetweenArrays(elist, method = 'quantile')
        elist <- elist[elist$genes$ControlType == 0 & !is.na(elist$genes$GeneName) & elist$genes$GeneName != '', ]
        gene_expr <- avereps(elist, ID = elist$genes$GeneName)
        expression_matrix <- as.data.table(gene_expr$E, keep.rownames = 'gene_name')

    } else if (platform == 'affymetrix') {

        suppressPackageStartupMessages(require(oligo))
        suppressPackageStartupMessages(require(hugene10sttranscriptcluster.db))

        # Read raw CEL files and RMA-normalize (background-correct + quantile-normalize +
        # probeset-summarize; already log2 scale), then collapse Affymetrix transcript-cluster
        # probesets to gene symbols (averaging probesets that map to the same gene, matching the
        # Agilent branch's avereps collapsing). affyio/preprocessCore's bioconda builds call
        # pthread_create() unconditionally, which fails with "return code from pthread_create()
        # is 22" on this cluster regardless of thread count, CPU allocation, or Slurm vs.
        # interactive context (confirmed - not a resource-limit issue) - both were reinstalled
        # into microarray_env from source with configure.args="--disable-threading" to route
        # around it entirely, so no thread-count workaround is needed here.
        raw <- read.celfiles(raw_paths)
        eset <- oligo::rma(raw)
        expr <- exprs(eset)
        colnames(expr) <- sample_metadata$gsm_id

        probe_symbols <- AnnotationDbi::select(hugene10sttranscriptcluster.db, keys = rownames(expr),
                                                keytype = 'PROBEID', columns = 'SYMBOL')
        probe_symbols <- as.data.table(probe_symbols)[!is.na(SYMBOL) & SYMBOL != '']

        expression_matrix <- as.data.table(expr, keep.rownames = 'PROBEID') %>%
            inner_join(probe_symbols, by = 'PROBEID') %>%
            dplyr::select(-PROBEID) %>%
            dplyr::group_by(SYMBOL) %>%
            dplyr::summarise(dplyr::across(dplyr::everything(), mean)) %>%
            dplyr::rename(gene_name = SYMBOL) %>%
            as.data.table()

    } else {
        stop(glue('No normalize path registered for platform {platform}'))
    }

    dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
    fwrite(expression_matrix, outfile, sep = '\t')
    glue('{nrow(expression_matrix)} genes x {ncol(expression_matrix) - 1} samples ({platform}) -> {outfile}')

}

# 4. PCA (QC): top-2000 most-variable genes, prcomp(scale.=TRUE), PC1 x PC2 coloured by genotype
# and shaped by treatment. Dataset-agnostic - genotype/treatment values differ per dataset, so no
# manual scale_color_manual/scale_shape_manual palette (ggplot's automatic discrete scales cover
# whatever values a given dataset has). infiles = c(normalized_expr_tsv, sample_metadata_tsv).
plot_pca_microarray <- function(infiles, outfile) {

    suppressPackageStartupMessages(require(ggplot2))

    expression_dataframe <- fread(infiles[1])
    sample_metadata      <- fread(infiles[2])
    dataset_name          <- sub('-pca\\.png$', '', basename(outfile))

    sample_ids <- sample_metadata$gsm_id
    expression_matrix <- as.matrix(expression_dataframe[, ..sample_ids])
    rownames(expression_matrix) <- expression_dataframe$gene_name
    expression_matrix <- expression_matrix[rowMeans(expression_matrix) > 6, ]  # matrix is already log2

    gene_variance <- apply(expression_matrix, 1, var)
    top_genes <- names(sort(gene_variance, decreasing = TRUE))[1:min(2000, length(gene_variance))]
    pca <- prcomp(t(expression_matrix[top_genes, ]), scale. = TRUE)
    percent_var <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

    # keep at most the first 4 PCs (fewer when there are <=4 samples)
    n_pc <- min(4, ncol(pca$x))
    pca_dataframe <- as.data.table(pca$x[, 1:n_pc, drop = FALSE], keep.rownames = 'gsm_id') %>%
        left_join(sample_metadata, by = 'gsm_id')

    pca_plot <- ggplot(pca_dataframe, aes(x = PC1, y = PC2, color = genotype, shape = treatment)) +
        geom_point(size = 3.5, alpha = 0.85) +
        ggrepel::geom_text_repel(aes(label = label), size = 2.8, show.legend = FALSE, max.overlaps = 20) +
        labs(x = glue('PC1 ({percent_var[1]}% variance)'), y = glue('PC2 ({percent_var[2]}% variance)'),
             title = glue('{dataset_name}: hESC sample PCA'),
             subtitle = 'Top 2000 variable genes, log2 normalized expression') +
        theme_classic(base_size = 13)

    dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
    ggsave(outfile, pca_plot, width = 8, height = 8, dpi = 200, bg = 'white')
    ggsave(sub('\\.png$', '.pdf', outfile), pca_plot, width = 8, height = 8, bg = 'white')
    fwrite(pca_dataframe, sub('-pca\\.png$', '-pca_scores.tsv', outfile), sep = '\t')

    glue('PC1 {percent_var[1]}% / PC2 {percent_var[2]}% variance across {nrow(pca_dataframe)} samples')

}

# 5. Differential expression (limma), one comparison per call. Dataset-agnostic - infiles =
# c(normalized_expr_tsv, sample_metadata_tsv); additional_params = c(baseline_spec,
# perturbed_spec), each "genotype|treatment" (contrasts come from MICROARRAY_DATASETS in the
# .py). log2FoldChange = perturbed - baseline (limma coef groupperturbed). Output schema is
# limma-native with pipeline-compatible column names (gene_name, log2FoldChange, padj +
# AveExpr/t/P.Value/B), padj-sorted - no fabricated gene_id/baseMean/lfcSE, and no unshrunken/
# sibling (limma's moderated logFC is the single estimate).
run_microarray_de <- function(infiles, outfile, additional_params) {

    suppressPackageStartupMessages(require(limma))

    expression_dataframe <- fread(infiles[1])
    sample_metadata      <- fread(infiles[2])

    select_samples <- function(spec) {
        parts <- strsplit(spec, '\\|')[[1]]
        sample_metadata[genotype == parts[1] & treatment == parts[2], gsm_id]
    }
    baseline_samples  <- select_samples(additional_params[1])
    perturbed_samples <- select_samples(additional_params[2])
    stopifnot(length(baseline_samples) >= 1, length(perturbed_samples) >= 1)

    sample_ids <- c(baseline_samples, perturbed_samples)
    expression_matrix <- as.matrix(expression_dataframe[, ..sample_ids])
    rownames(expression_matrix) <- expression_dataframe$gene_name
    expression_matrix <- expression_matrix[rowMeans(expression_matrix) > 6, ]  # matches the PCA filter

    group <- factor(c(rep('baseline', length(baseline_samples)), rep('perturbed', length(perturbed_samples))),
                     levels = c('baseline', 'perturbed'))
    design <- model.matrix(~ group)  # coefficient 'groupperturbed' = perturbed - baseline

    fit <- eBayes(lmFit(expression_matrix, design))
    de_dataframe <- topTable(fit, coef = 'groupperturbed', number = Inf) %>%
        rownames_to_column('gene_name') %>%
        dplyr::rename(log2FoldChange = logFC, padj = adj.P.Val) %>%
        dplyr::select(gene_name, log2FoldChange, padj, AveExpr, t, P.Value, B) %>%
        dplyr::arrange(padj)

    dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
    fwrite(de_dataframe, outfile, sep = '\t')

    glue('{basename(outfile)}: {length(baseline_samples)} vs {length(perturbed_samples)} samples, \\
          {nrow(de_dataframe)} genes, {sum(de_dataframe$padj < 0.05, na.rm = TRUE)} sig (padj<0.05)')

}
