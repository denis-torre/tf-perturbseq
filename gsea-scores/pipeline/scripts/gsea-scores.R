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

# Lineage scores: the two sets compared, and the matched null sets
LINEAGE_SETS              <- c('Mesendoderm', 'Neuroectoderm')
NULL_NR_SETS              <- 1000
NULL_NR_BINS              <- 10

# Lineage scores: calls for the categorical test, and the sensitivity grid
CALL_NES  <- 1.5
CALL_PADJ <- 0.05
CALL_GRID <- expand.grid(nes=c(1.25, 1.5, 2), padj=c(0.05, 0.1))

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
########## S4. Lineage scores
#######################################################
#######################################################

#############################################
########## 1. Matched null sets
#############################################
# Covariates per gene name over the primed loss-of-function comparisons, on the S2 ranking rule (highest-baseMean row per name):
# mean log2(baseMean + 1) and the variance of the shrunken fold change, over the comparisons that rank each gene (at least 2).
# Each lineage set gene is replaced by a random gene from its decile x decile bin; the pool leaves out every lineage_stage_v18 gene
build_null_sets <- function(infiles, outfile) {

    # Split infiles
    geneset_file <- infiles[grepl('lineage_stage_v18-gene_sets.tsv', infiles)]
    deseq_files  <- infiles[grepl('-deseq2.tsv', infiles)]

    # Covariates
    covariate_dataframe <- rbindlist(lapply(deseq_files, function(x) {
        fread(x, select=c('gene_name', 'baseMean', 'lfcShrunk')) %>%
            filter(!is.na(gene_name) & gene_name != '' & !is.na(lfcShrunk)) %>%
            arrange(desc(baseMean)) %>%
            distinct(gene_name, .keep_all=TRUE)
    })) %>%
        group_by(gene_name) %>%
        summarize(nr_ranked=n(), expression=mean(log2(baseMean + 1)), lfc_variance=var(lfcShrunk), .groups='drop') %>%
        filter(nr_ranked >= 2, lfc_variance > 0) %>%
        mutate(bin=paste(ntile(expression, NULL_NR_BINS), ntile(log10(lfc_variance), NULL_NR_BINS), sep='_'))

    # Pool
    geneset_dataframe <- fread(geneset_file)
    pool_dataframe <- covariate_dataframe %>% filter(!gene_name %in% geneset_dataframe$gene)
    pool_list <- split(pool_dataframe$gene_name, pool_dataframe$bin)

    # Null sets
    set.seed(GSEA_SEED)
    null_dataframe <- rbindlist(lapply(LINEAGE_SETS, function(template) {
        bin_dataframe <- covariate_dataframe %>%
            filter(gene_name %in% geneset_dataframe$gene[geneset_dataframe$set_name == template]) %>%
            dplyr::count(bin)
        stopifnot(all(bin_dataframe$n <= lengths(pool_list[bin_dataframe$bin])))
        rbindlist(lapply(seq_len(NULL_NR_SETS), function(i) {
            genes <- unlist(lapply(seq_len(nrow(bin_dataframe)), function(j) {
                pool <- pool_list[[bin_dataframe$bin[j]]]
                pool[sample.int(length(pool), bin_dataframe$n[j])]
            }))
            data.table(template=template, set_name=sprintf('Null_%s_%04d', template, i), gene=genes)
        }))
    }))

    # Covariates of each lineage set and its nulls
    qc_dataframe <- bind_rows(
        geneset_dataframe %>% filter(set_name %in% LINEAGE_SETS) %>% transmute(template=set_name, set_name, gene),
        null_dataframe) %>%
        left_join(covariate_dataframe, by=c('gene'='gene_name')) %>%
        group_by(template, type=ifelse(set_name == template, 'lineage_set', 'null'), set_name) %>%
        summarize(nr_genes=n(), nr_with_covariates=sum(!is.na(bin)), ranked_fraction=mean(nr_ranked / length(deseq_files), na.rm=TRUE), expression=mean(expression, na.rm=TRUE), log10_variance=mean(log10(lfc_variance), na.rm=TRUE), .groups='drop') %>%
        group_by(template, type) %>%
        summarize(nr_sets=n(), nr_genes=median(nr_genes), nr_with_covariates=median(nr_with_covariates), ranked_fraction=mean(ranked_fraction), expression=mean(expression), log10_variance=mean(log10_variance), .groups='drop')

    # Write
    fwrite(null_dataframe, outfile, sep='\t')
    fwrite(qc_dataframe, sub('.tsv$', '-qc.tsv', outfile), sep='\t')

}

#############################################
########## 2. Null set scoring
#############################################
# fgsea through run_gsea, so the null and lineage sets share S2's ranking and settings. Beside it, the rank-biserial of each
# set against every other ranked gene (positive when the set ranks above the rest)
score_null_sets <- function(infiles, outfile, additional_params) {

    # Split infiles
    de_file       <- infiles[grepl('-deseq2.tsv', infiles)]
    geneset_files <- infiles[!grepl('-deseq2.tsv', infiles)]

    # Split additional_params
    lfc_column <- additional_params[1]

    # fgsea
    run_gsea(c(de_file, geneset_files), outfile, additional_params)

    # Ranks
    ranking <- get_ranking(de_file, lfc_column)
    rank_vector <- rank(ranking)
    nr_genes <- length(rank_vector)

    # Rank-biserial
    geneset_dataframe <- rbindlist(lapply(geneset_files, function(x) fread(x, select=c('set_name', 'gene')))) %>%
        filter(gene %in% names(rank_vector)) %>%
        distinct(set_name, gene)
    result_dataframe <- geneset_dataframe %>%
        mutate(rank=rank_vector[gene]) %>%
        group_by(gene_set=set_name) %>%
        summarize(size=n(), rank_sum=sum(rank), .groups='drop') %>%
        mutate(rank_biserial=2 * (rank_sum - size * (size + 1) / 2) / (size * (nr_genes - size)) - 1) %>%
        mutate(source=basename(dirname(dirname(outfile))), comparison_id=basename(dirname(outfile)), nr_ranked_genes=nr_genes) %>%
        dplyr::select(source, comparison_id, gene_set, size, rank_biserial, nr_ranked_genes)

    # Write
    fwrite(result_dataframe, sub('-null_scores.tsv$', '-rank_biserial.tsv', outfile), sep='\t')

}

#############################################
########## 3. Tests
#############################################
# Mesendoderm (a) vs Neuroectoderm (b), two-sided, over the primed loss-of-function comparisons.
#   Categorical: a set is up at NES > CALL_NES and padj < CALL_PADJ (S3 padj, BH within comparison x collection)
#     C1. Primary: exact McNemar on the discordant calls (conditional odds ratio a-only / b-only)
#     C2. Logistic mixed model: up ~ lineage + (1 | comparison) + (1 | series)
#     C3. C1 over CALL_GRID; C4. C1 without the comparisons in additional_params; C5. C1 leaving out one series at a time
#     C6. C1 with one row per target gene set, a set up when called up in at least half of the target's comparisons
#   Continuous: rank-biserial of each set against every other ranked gene
#     R1. Primary: Wilcoxon signed-rank of rank-biserial a - b (Hodges-Lehmann pseudomedian)
#     R2. Linear mixed model: rank-biserial a - b ~ 1 + (1 | series), likelihood-ratio
#     R3. R1 on the gap minus the mean gap of the paired matched null sets (null i of a minus null i of b)
#     R4. Each set's rank-biserial against 0; R5. R1 without the comparisons in additional_params; R6. R1 leaving out one series at a time
#     R7. R1 with one row per target gene set, the median gap of the target's comparisons
#     R8. The R1 estimate computed on each matched null pair in place of the lineage sets: median and 95% range over the pairs,
#         and the empirical two-sided p of the observed estimate against them
# The ES SOX4/SOX11 KOs are scored the same way and reported in -comparisons.tsv only.

# Wilcoxon signed-rank test against 0 (normal approximation), with the Hodges-Lehmann pseudomedian and its 95% CI
lineage_signed_rank <- function(x) {
    x <- x[!is.na(x)]
    test <- wilcox.test(x, mu=0, conf.int=TRUE, exact=FALSE)
    list(estimate=unname(test$estimate), ci_low=test$conf.int[1], ci_high=test$conf.int[2], p_value=test$p.value)
}

# Exact McNemar test (binomial on the a-only out of the discordant pairs), with the conditional odds ratio a-only / b-only and its exact 95% CI
lineage_mcnemar <- function(a_up, b_up) {
    a_only <- sum(a_up & !b_up)
    b_only <- sum(!a_up & b_up)
    test <- binom.test(a_only, a_only + b_only)
    list(a_only=a_only, b_only=b_only, estimate=a_only / b_only, ci_low=test$conf.int[1] / (1 - test$conf.int[1]), ci_high=test$conf.int[2] / (1 - test$conf.int[2]), p_value=test$p.value)
}

test_lineage_asymmetry <- function(infiles, outfile, additional_params) {

    # Library
    library(lme4)
    library(jsonlite)

    # Parameters
    excluded_comparisons <- additional_params
    set_a <- LINEAGE_SETS[1]
    set_b <- LINEAGE_SETS[2]

    # Split infiles
    merged_file  <- infiles[grepl('gsea_scores-merged.tsv.gz', infiles)]
    null_files   <- infiles[grepl('-null_scores.tsv', infiles)]
    review_files <- infiles[grepl('.json$', infiles)]

    # Primed loss-of-function comparisons, with series and targets
    comparison_dataframe <- rbindlist(lapply(review_files, function(x) {
        review <- fromJSON(x, simplifyVector=FALSE)
        rbindlist(lapply(Filter(function(y) isTRUE(y$primed_lof), review$comparisons), function(y) {
            data.table(comparison_id=y$id, series_key=review$series_key, target_genes=paste(unlist(y$target_genes), collapse=';'))
        }))
    }))
    stopifnot(!anyDuplicated(comparison_dataframe$comparison_id))

    # Observed NES and padj, S3
    observed_dataframe <- fread(merged_file) %>%
        filter(collection == 'lineage_stage_v18-gene_sets', gene_set %in% LINEAGE_SETS) %>%
        filter((source == 'archs4' & comparison_id %in% comparison_dataframe$comparison_id) | source == 'sox_archs4') %>%
        mutate(set=ifelse(gene_set == set_a, 'a', 'b')) %>%
        dplyr::select(source, comparison_id, set, nes=NES, padj) %>%
        pivot_wider(names_from=set, values_from=c(nes, padj))

    # Rank-biserial of the lineage and null sets
    rb_dataframe <- rbindlist(lapply(sub('-null_scores.tsv$', '-rank_biserial.tsv', null_files), fread, select=c('source', 'comparison_id', 'gene_set', 'rank_biserial')))
    pair_dataframe <- rb_dataframe %>%
        filter(grepl('^Null_', gene_set)) %>%
        mutate(set=ifelse(grepl(glue('^Null_{set_a}_'), gene_set), 'a', 'b'), index=sub('.*_', '', gene_set)) %>%
        dplyr::select(source, comparison_id, set, index, rank_biserial) %>%
        pivot_wider(names_from=set, values_from=rank_biserial)
    null_dataframe <- pair_dataframe %>%
        group_by(source, comparison_id) %>%
        summarize(nr_null=n(), rb_gap_null_mean=mean(a - b), rb_gap_null_sd=sd(a - b), .groups='drop')

    # One row per comparison
    call_up <- function(nes, padj, nes_cutoff, padj_cutoff) coalesce(nes > nes_cutoff & padj < padj_cutoff, FALSE)
    result_dataframe <- observed_dataframe %>%
        inner_join(rb_dataframe %>% filter(gene_set %in% LINEAGE_SETS) %>% mutate(set=ifelse(gene_set == set_a, 'rb_a', 'rb_b')) %>%
                       dplyr::select(source, comparison_id, set, rank_biserial) %>% pivot_wider(names_from=set, values_from=rank_biserial), by=c('source', 'comparison_id')) %>%
        inner_join(null_dataframe, by=c('source', 'comparison_id')) %>%
        left_join(comparison_dataframe, by='comparison_id') %>%
        mutate(a_up=call_up(nes_a, padj_a, CALL_NES, CALL_PADJ), b_up=call_up(nes_b, padj_b, CALL_NES, CALL_PADJ),
               rb_gap=rb_a - rb_b, z_rb_gap=(rb_gap - rb_gap_null_mean) / rb_gap_null_sd,
               excluded=comparison_id %in% excluded_comparisons)
    primary_dataframe <- result_dataframe %>% filter(source == 'archs4')
    stopifnot(nrow(primary_dataframe) == nrow(comparison_dataframe))

    # Table rows
    rows <- list()
    add_row <- function(type, step, analysis, test, dataframe, estimate_type, result, note='') {
        rows[[length(rows) + 1]] <<- data.table(type=type, step=step, analysis=as.character(analysis), test=test, n=nrow(dataframe), n_series=n_distinct(dataframe$series_key), estimate_type=as.character(estimate_type),
                                                estimate=result$estimate, ci_low=result$ci_low, ci_high=result$ci_high, p_value=result$p_value, note=as.character(note))
    }
    mcnemar_label <- glue('odds ratio {set_a}-only / {set_b}-only up')
    mcnemar_note  <- function(x) glue('{x$a_only} {set_a}-only vs {x$b_only} {set_b}-only')
    rb_label      <- glue('HL pseudomedian rank-biserial {set_a} - {set_b}')

    # C1. McNemar
    mcnemar_result <- lineage_mcnemar(primary_dataframe$a_up, primary_dataframe$b_up)
    add_row('categorical', 'C1', glue('primary (NES > {CALL_NES}, padj < {CALL_PADJ})'), 'exact McNemar', primary_dataframe, mcnemar_label, mcnemar_result,
            glue('{mcnemar_note(mcnemar_result)}; {sum(primary_dataframe$a_up & primary_dataframe$b_up)} both, {sum(!primary_dataframe$a_up & !primary_dataframe$b_up)} neither'))

    # C2. Logistic mixed model
    long_dataframe <- primary_dataframe %>%
        dplyr::select(comparison_id, series_key, a_up, b_up) %>%
        pivot_longer(c(a_up, b_up), names_to='lineage', values_to='up') %>%
        mutate(lineage=factor(lineage, levels=c('b_up', 'a_up')))
    fit_glmm <- glmer(up ~ lineage + (1 | comparison_id) + (1 | series_key), data=long_dataframe, family=binomial, control=glmerControl(optimizer='bobyqa'))
    glmm_coefficients <- summary(fit_glmm)$coefficients['lineagea_up', ]
    add_row('categorical', 'C2', 'mixed model', 'GLMM up ~ lineage + (1|comparison) + (1|series), Wald', primary_dataframe, glue('odds ratio up, {set_a} vs {set_b}'),
            list(estimate=exp(glmm_coefficients[['Estimate']]), ci_low=exp(glmm_coefficients[['Estimate']] - 1.96 * glmm_coefficients[['Std. Error']]),
                 ci_high=exp(glmm_coefficients[['Estimate']] + 1.96 * glmm_coefficients[['Std. Error']]), p_value=glmm_coefficients[['Pr(>|z|)']]),
            glue('singular fit: {isSingular(fit_glmm)}'))

    # C3. Threshold grid
    for (i in seq_len(nrow(CALL_GRID))) {
        grid_result <- with(primary_dataframe, lineage_mcnemar(call_up(nes_a, padj_a, CALL_GRID$nes[i], CALL_GRID$padj[i]), call_up(nes_b, padj_b, CALL_GRID$nes[i], CALL_GRID$padj[i])))
        add_row('categorical', 'C3', glue('NES > {CALL_GRID$nes[i]}, padj < {CALL_GRID$padj[i]}'), 'exact McNemar', primary_dataframe, mcnemar_label, grid_result, mcnemar_note(grid_result))
    }

    # C4. Without the excluded comparisons
    excluded_dataframe <- primary_dataframe %>% filter(!excluded)
    excluded_result <- lineage_mcnemar(excluded_dataframe$a_up, excluded_dataframe$b_up)
    add_row('categorical', 'C4', 'without the archs4-census network exclusions', 'exact McNemar', excluded_dataframe, mcnemar_label, excluded_result, mcnemar_note(excluded_result))

    # C6 and R7. One row per target gene set
    target_dataframe <- primary_dataframe %>%
        mutate(target=sapply(strsplit(target_genes, ';'), function(x) paste(sort(x), collapse=';'))) %>%
        group_by(target) %>%
        summarize(nr_comparisons=n(), series_key=first(series_key), a_up=mean(a_up) >= 0.5, b_up=mean(b_up) >= 0.5, rb_gap=median(rb_gap), .groups='drop')
    target_result <- lineage_mcnemar(target_dataframe$a_up, target_dataframe$b_up)
    target_note <- glue('{nrow(target_dataframe)} targets, {sum(target_dataframe$nr_comparisons > 1)} with more than one comparison')
    add_row('categorical', 'C6', 'collapsed by target', 'exact McNemar', target_dataframe, mcnemar_label, target_result, glue('{mcnemar_note(target_result)}; {target_note}'))
    add_row('continuous', 'R7', 'collapsed by target', 'Wilcoxon signed-rank', target_dataframe, rb_label, lineage_signed_rank(target_dataframe$rb_gap), target_note)

    # R1. Signed-rank
    add_row('continuous', 'R1', 'primary', 'Wilcoxon signed-rank', primary_dataframe, rb_label, lineage_signed_rank(primary_dataframe$rb_gap))

    # R2. Linear mixed model
    fit_1 <- lmer(rb_gap ~ 1 + (1 | series_key), data=primary_dataframe, REML=FALSE)
    fit_0 <- lmer(rb_gap ~ 0 + (1 | series_key), data=primary_dataframe, REML=FALSE)
    lmm_ci <- tryCatch(confint(fit_1, parm='(Intercept)', method='profile', quiet=TRUE), error=function(e) confint(fit_1, parm='(Intercept)', method='Wald'))
    add_row('continuous', 'R2', 'mixed model', 'LMM gap ~ 1 + (1|series), likelihood-ratio', primary_dataframe, glue('mean rank-biserial {set_a} - {set_b}'),
            list(estimate=unname(fixef(fit_1)[1]), ci_low=lmm_ci[1], ci_high=lmm_ci[2], p_value=anova(fit_0, fit_1)$`Pr(>Chisq)`[2]),
            glue('series SD {signif(attr(VarCorr(fit_1)$series_key, "stddev"), 3)}, residual SD {signif(sigma(fit_1), 3)}'))

    # R3. Matched null sets subtracted
    add_row('continuous', 'R3', 'matched null sets subtracted', 'Wilcoxon signed-rank', primary_dataframe, glue('HL pseudomedian rank-biserial {set_a} - {set_b}, minus the mean null gap'), lineage_signed_rank(primary_dataframe$rb_gap - primary_dataframe$rb_gap_null_mean),
            glue('{NULL_NR_SETS} matched null pairs; median null gap {signif(median(primary_dataframe$rb_gap_null_mean), 2)}'))

    # R8. The primary estimate on each matched null pair
    pseudomedian <- function(x) { walsh <- outer(x, x, '+') / 2; median(walsh[upper.tri(walsh, diag=TRUE)]) }
    pair_estimates <- pair_dataframe %>%
        filter(source == 'archs4', comparison_id %in% primary_dataframe$comparison_id) %>%
        group_by(index) %>%
        summarize(estimate=pseudomedian(a - b), .groups='drop') %>%
        pull(estimate)
    observed_estimate <- pseudomedian(primary_dataframe$rb_gap)
    null_center <- median(pair_estimates)
    add_row('continuous', 'R8', 'matched null sets in place of the lineage sets', 'empirical, matched null pairs', primary_dataframe, glue('HL pseudomedian rank-biserial null {set_a} - null {set_b}'),
            list(estimate=null_center, ci_low=unname(quantile(pair_estimates, 0.025)), ci_high=unname(quantile(pair_estimates, 0.975)),
                 p_value=(1 + sum(abs(pair_estimates - null_center) >= abs(observed_estimate - null_center))) / (1 + length(pair_estimates))),
            glue('estimate = median over {length(pair_estimates)} null pairs, CI = their 95% range, p = observed {signif(observed_estimate, 3)} against them'))

    # R4. Each set alone
    add_row('continuous', 'R4', glue('{set_a} alone'), 'Wilcoxon signed-rank', primary_dataframe, glue('HL pseudomedian rank-biserial {set_a}'), lineage_signed_rank(primary_dataframe$rb_a))
    add_row('continuous', 'R4', glue('{set_b} alone'), 'Wilcoxon signed-rank', primary_dataframe, glue('HL pseudomedian rank-biserial {set_b}'), lineage_signed_rank(primary_dataframe$rb_b))

    # R5. Without the excluded comparisons
    add_row('continuous', 'R5', 'without the archs4-census network exclusions', 'Wilcoxon signed-rank', excluded_dataframe, rb_label, lineage_signed_rank(excluded_dataframe$rb_gap),
            glue('{sum(primary_dataframe$excluded)} comparisons removed'))

    # C5 and R6. Leaving out one series at a time
    loso_dataframe <- rbindlist(lapply(sort(unique(primary_dataframe$series_key)), function(x) {
        subset_dataframe <- primary_dataframe %>% filter(series_key != x)
        mcnemar_result <- lineage_mcnemar(subset_dataframe$a_up, subset_dataframe$b_up)
        rb_result <- lineage_signed_rank(subset_dataframe$rb_gap)
        data.table(left_out=x, n=nrow(subset_dataframe), mcnemar_estimate=mcnemar_result$estimate, mcnemar_p=mcnemar_result$p_value, rb_estimate=rb_result$estimate, rb_p=rb_result$p_value)
    }))
    loso_note <- function(x) glue('estimate = median over {nrow(loso_dataframe)} leave-outs, CI = their range, p = the largest (left out {loso_dataframe$left_out[which.max(loso_dataframe[[x]])]})')
    add_row('categorical', 'C5', 'leave one series out', 'exact McNemar', primary_dataframe, mcnemar_label,
            list(estimate=median(loso_dataframe$mcnemar_estimate), ci_low=min(loso_dataframe$mcnemar_estimate), ci_high=max(loso_dataframe$mcnemar_estimate), p_value=max(loso_dataframe$mcnemar_p)), loso_note('mcnemar_p'))
    add_row('continuous', 'R6', 'leave one series out', 'Wilcoxon signed-rank', primary_dataframe, rb_label,
            list(estimate=median(loso_dataframe$rb_estimate), ci_low=min(loso_dataframe$rb_estimate), ci_high=max(loso_dataframe$rb_estimate), p_value=max(loso_dataframe$rb_p)), loso_note('rb_p'))

    # Write
    fwrite(rbindlist(rows) %>% arrange(type, step), outfile, sep='\t')
    fwrite(result_dataframe %>% arrange(source, desc(rb_gap)), sub('.tsv$', '-comparisons.tsv', outfile), sep='\t')
    fwrite(loso_dataframe, sub('.tsv$', '-leave_one_series_out.tsv', outfile), sep='\t')

}

#######################################################
#######################################################
########## S. 
#######################################################
#######################################################

#############################################
########## . 
#############################################