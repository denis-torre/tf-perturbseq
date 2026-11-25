#################################################################
#################################################################
############### Lineage Scores - R Support #################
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

##### 3. Seed #####
# Single seed for every random step below (null set sampling, fgsea, bootstrap, label placement)
SEED <- 42

#######################################################
#######################################################
########## S1. Gene sets
#######################################################
#######################################################

#############################################
########## 1. MSigDB gene sets
#############################################

get_msigdb_genesets <- function(infile, outfile, additional_params) {

    # Library
    library(msigdbr)

    # Get
    result_dataframe <- msigdbr(species='Homo sapiens', collection='C2') %>%
        filter(gs_name %in% additional_params) %>%
        transmute(gene_name=gene_symbol, gene_set=gs_name) %>%
        distinct()

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 2. Hotspot gene sets
#############################################

get_hotspot_genesets <- function(infile, outfile, additional_params) {

    # Read
    hotspot_dataframe <- fread(infile, select=c('gene_name', 'submodule'))

    # Filter
    result_dataframe <- hotspot_dataframe %>%
        filter(submodule %in% additional_params) %>%
        transmute(gene_name, gene_set=submodule)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 3. Stage gene sets
#############################################
# Induced (padj < 0.05, shrunk log2FC > 1, mean TPM >= 5) and first-activation calls come from the sandbox053 gene tables
# Lineage sets: protein-coding, induced in their lineage, peaking at >= STAGE_MIN_PEAK_TPM and >= STAGE_MIN_FOLD above both the hPSC baseline and the other-lineage peak
# Sets are ranked by log2 of the own-lineage peak over the larger of the hPSC baseline and the other-lineage peak
STAGE_MIN_PEAK_TPM      <- 10     # own-lineage peak
STAGE_MIN_FOLD          <- 10     # own-lineage peak over the hPSC baseline (highest of our ES 0h, our E8 0h and Xu d0) and over the other-lineage peak
STAGE_DE_EARLY_MAX_H    <- 24     # Mesendoderm: first induced in our DE by 24h
STAGE_DE_LATE_MIN_H     <- 36     # Definitive_endoderm: first induced in our DE at 36-72h
STAGE_NE_EARLY_MAX_H    <- 48     # Early_neuroectoderm: first induced in Xu NE by day 2, and induced in our NE
STAGE_NP_MIN_H          <- 72     # Neural_progenitor: first induced in Xu NE at days 3-6
STAGE_NP_MAX_H          <- 144
STAGE_PLURI_MIN_TPM     <- 10     # Pluripotency: expressed in all three hPSC baselines
STAGE_PLURI_MAX_LFC     <- -1     # and down at the last timepoint of our DE and of Xu NE
STAGE_PADJ              <- 0.05
STAGE_SIZES             <- c(25, 50, 100)
STAGE_NULL_N            <- 100
STAGE_NULL_SIZE         <- 50
STAGE_NULL_BINS         <- 5      # hPSC baseline quantile bins of each set's genes; null genes are also matched on Polycomb status
STAGE_POLYCOMB_MARKS    <- 'H3K27me3'              # Polycomb target in hPSCs: this mark, or one of these factors, at the promoter in H1
STAGE_POLYCOMB_FACTORS  <- c('SUZ12', 'EZH2')

get_stage_genesets <- function(infiles, outfile) {

    # Split infiles
    our_table_file   <- infiles[grepl('s04-lineage_assignment.dir', infiles)]
    xu_table_file    <- infiles[grepl('s12-lineage_assignment_xu.dir', infiles)]
    de_tpm_file      <- infiles[grepl('DE-timepoint_tpm', infiles)]
    xu_tpm_file      <- infiles[grepl('NE_ext-timepoint_tpm', infiles)]
    expression_files <- infiles[grepl('merged_expression', infiles)]
    histone_file     <- infiles[grepl('h1_histone_chip_tss_window', infiles)]
    factor_file      <- infiles[grepl('h1_chip_tss_window', infiles)]

    # Read
    our_dataframe <- fread(our_table_file)
    xu_dataframe  <- fread(xu_table_file)
    biotype_dataframe <- lapply(expression_files, function(x) unique(fread(x, select=c('gene_id', 'gene_biotype')))) %>%
        bind_rows() %>%
        distinct(gene_id, .keep_all=TRUE)

    # Get the last-timepoint column of a series
    last_column <- function(dataframe, prefix) {
        columns <- grep(paste0('^', prefix, '_\\d+h$'), names(dataframe), value=TRUE)
        columns[which.max(as.integer(sub('.*_(\\d+)h$', '\\1', columns)))]
    }

    # Get last-timepoint expression of our DE and Xu NE, for the pluripotency score
    end_dataframe <- fread(de_tpm_file, select=c('gene_id', 'timepoint_h', 'mean_tpm')) %>%
        filter(timepoint_h == max(timepoint_h)) %>%
        dplyr::select(gene_id, de_tpm_end=mean_tpm) %>%
        full_join(fread(xu_tpm_file, select=c('gene_id', 'timepoint_h', 'mean_tpm')) %>% filter(timepoint_h == max(timepoint_h)) %>% dplyr::select(gene_id, xu_tpm_end=mean_tpm), by='gene_id')

    # Get per-series statistics: our DE and our NE from our gene table, Xu NE from the version B gene table (where ne_ = Xu)
    our_dataframe <- our_dataframe %>%
        transmute(gene_id, gene_our=gene,
                  de_induced=de_is_induced, de_first=de_first_activation, de_peak=de_max_tpm, de_base=de_baseline_expr,
                  de_lfc_end=.data[[last_column(our_dataframe, 'de_lfc')]], de_padj_end=.data[[last_column(our_dataframe, 'de_padj')]],
                  ourne_induced=ne_is_induced, ourne_peak=ne_max_tpm, ourne_base=ne_baseline_expr)
    xu_dataframe <- xu_dataframe %>%
        transmute(gene_id, gene_xu=gene,
                  xu_induced=ne_is_induced, xu_first=ne_first_activation, xu_peak=ne_max_tpm, xu_base=ne_baseline_expr,
                  xu_lfc_end=.data[[last_column(xu_dataframe, 'ne_lfc')]], xu_padj_end=.data[[last_column(xu_dataframe, 'ne_padj')]])

    # Merge; a gene filtered out of a series counts as not induced and at 0 TPM there
    merged_dataframe <- our_dataframe %>%
        full_join(xu_dataframe, by='gene_id') %>%
        left_join(end_dataframe, by='gene_id') %>%
        left_join(biotype_dataframe, by='gene_id') %>%
        mutate(
            gene = coalesce(gene_our, gene_xu),
            across(c(de_induced, ourne_induced, xu_induced), ~ coalesce(.x, FALSE)),
            across(c(de_peak, de_base, ourne_peak, ourne_base, xu_peak, xu_base, de_tpm_end, xu_tpm_end), ~ coalesce(.x, 0))
        ) %>%
        dplyr::select(-gene_our, -gene_xu)

    # Apply the stage rules; the case_when order makes the sets mutually exclusive
    candidate_dataframe <- merged_dataframe %>%
        mutate(
            gene_ok      = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding',
            baseline_max = pmax(de_base, ourne_base, xu_base),
            baseline_min = pmin(de_base, ourne_base, xu_base),
            ne_peak      = pmax(ourne_peak, xu_peak),
            de_ok        = de_peak >= STAGE_MIN_PEAK_TPM & de_peak >= STAGE_MIN_FOLD * pmax(baseline_max, ne_peak),
            ne_ok        = ne_peak >= STAGE_MIN_PEAK_TPM & ne_peak >= STAGE_MIN_FOLD * pmax(baseline_max, de_peak),
            pluri_ok     = baseline_min >= STAGE_PLURI_MIN_TPM &
                           coalesce(de_padj_end < STAGE_PADJ & de_lfc_end < STAGE_PLURI_MAX_LFC, FALSE) &
                           coalesce(xu_padj_end < STAGE_PADJ & xu_lfc_end < STAGE_PLURI_MAX_LFC, FALSE),
            set_name = case_when(
                !gene_ok                                                                                                   ~ 'none',
                de_induced & de_ok & de_first <= STAGE_DE_EARLY_MAX_H                                                      ~ 'Mesendoderm',
                de_induced & de_ok & de_first >= STAGE_DE_LATE_MIN_H                                                       ~ 'Definitive_endoderm',
                xu_induced & ourne_induced & ne_ok & xu_first <= STAGE_NE_EARLY_MAX_H                                       ~ 'Early_neuroectoderm',
                xu_induced & ne_ok & xu_first >= STAGE_NP_MIN_H & xu_first <= STAGE_NP_MAX_H                               ~ 'Neural_progenitor',
                de_induced & xu_induced & de_peak >= STAGE_MIN_PEAK_TPM & xu_peak >= STAGE_MIN_PEAK_TPM &
                    de_peak * STAGE_MIN_FOLD > ne_peak & ne_peak * STAGE_MIN_FOLD > de_peak                                 ~ 'Shared',
                pluri_ok                                                                                                   ~ 'Pluripotency',
                !de_induced & !ourne_induced & !xu_induced                                                                 ~ 'Null_pool',
                TRUE                                                                                                       ~ 'none'
            ),
            score = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')        ~ log2((de_peak + 1) / (pmax(baseline_max, ne_peak) + 1)),
                set_name %in% c('Early_neuroectoderm', 'Neural_progenitor') ~ log2((ne_peak + 1) / (pmax(baseline_max, de_peak) + 1)),
                set_name == 'Shared'                                        ~ log2((pmin(de_peak, ne_peak) + 1) / (baseline_max + 1)),
                set_name == 'Pluripotency'                                  ~ log2((baseline_min + 1) / (pmax(de_tpm_end, xu_tpm_end) + 1))
            )
        )

    # Flag Polycomb targets in hPSCs
    polycomb_ids <- union(fread(histone_file)[histone_mark %in% STAGE_POLYCOMB_MARKS]$gene_id, fread(factor_file)[tf_gene_name %in% STAGE_POLYCOMB_FACTORS]$gene_id)
    candidate_dataframe <- candidate_dataframe %>% mutate(polycomb=gene_id %in% polycomb_ids)

    # Rank each set by its score, one gene per symbol
    set_levels <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Early_neuroectoderm', 'Neural_progenitor', 'Shared')
    ranked_dataframe <- candidate_dataframe %>%
        filter(set_name %in% set_levels) %>%
        group_by(set_name, gene) %>%
        slice_max(score, n=1, with_ties=FALSE) %>%
        group_by(set_name) %>%
        arrange(desc(score), .by_group=TRUE) %>%
        mutate(rank=row_number()) %>%
        ungroup()

    # Get top-N sets for every size
    result_dataframe <- lapply(STAGE_SIZES, function(n) ranked_dataframe %>% filter(rank <= n) %>% mutate(N=n)) %>%
        bind_rows() %>%
        transmute(set_name, N, gene, gene_id, rank, score) %>%
        arrange(factor(set_name, levels=set_levels), N, rank)

    # Sample null sets for each stage set from genes induced in no series, matched to the set's top STAGE_NULL_SIZE genes
    # on hPSC baseline (quantile bins of the set's own genes) and Polycomb status, so each set is compared with equally silenced, equally Polycomb-marked genes
    pool_dataframe <- candidate_dataframe %>%
        filter(set_name == 'Null_pool', gene_ok) %>%
        distinct(gene, .keep_all=TRUE)
    set.seed(SEED)
    null_dataframe <- lapply(set_levels, function(set) {
        set_dataframe <- ranked_dataframe %>% filter(set_name == set, rank <= STAGE_NULL_SIZE)
        breaks <- unique(quantile(log10(set_dataframe$baseline_max + 0.01), probs=seq(0, 1, length.out=STAGE_NULL_BINS + 1)))
        stratum_of <- function(dataframe) paste(findInterval(log10(dataframe$baseline_max + 0.01), breaks[-c(1, length(breaks))]), dataframe$polycomb)
        target_vec <- table(stratum_of(set_dataframe))
        strata <- split(pool_dataframe, stratum_of(pool_dataframe))
        lapply(seq_len(STAGE_NULL_N), function(i) {
            lapply(names(target_vec), function(k) {
                stratum_dataframe <- strata[[k]]
                if (is.null(stratum_dataframe)) return(NULL)
                stratum_dataframe[sample(nrow(stratum_dataframe), min(target_vec[[k]], nrow(stratum_dataframe))), ]
            }) %>%
                bind_rows() %>%
                transmute(set_name=sprintf('Null_%s_%03d', set, i), N=STAGE_NULL_SIZE, gene, gene_id, rank=row_number(), score=NA_real_)
        }) %>%
            bind_rows()
    }) %>%
        bind_rows()

    # Export null sets
    null_outfile <- gsub('gene_sets.tsv', 'null_sets.tsv', outfile)
    fwrite(null_dataframe, null_outfile, sep='\t')

    # Export candidate table
    candidate_outfile <- gsub('gene_sets.tsv', 'candidates.tsv.gz', outfile)
    fwrite(candidate_dataframe %>% relocate(gene_id, gene, gene_biotype, set_name, score) %>% arrange(set_name, desc(score)), candidate_outfile, sep='\t')

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 4. Stage gene sets, version 2
#############################################
# Seven non-overlapping sets of STAGE_V2_SIZE genes, each defined in one series:
# Pluripotency (all three hPSC baselines, lost in our DE, our NE and Xu by 72h), Mesendoderm and Definitive_endoderm (our DE,
# split by onset and 72h retention), Neuroectoderm (our NE; in the 'rep' version also induced in Xu by day 3), Neuroepithelium and
# Neural_progenitor (Xu, first induced from day 3, split by the day expression first reaches half its peak: by day 6 vs later,
# matching the Xu mfuzz k=8 C7/C8 shapes), and Shared (induced in our DE and our NE, peaks
# within STAGE_V2_MIN_FOLD of each other). Pluripotency is ranked by baseline over the highest 72h TPM, without a floor. Specificity is the own-lineage peak over the highest hPSC baseline and the other
# lineage's peak; Xu enters the DE comparison over days 0-3 only, the window our DE covers. Each set is the top STAGE_V2_SIZE
# genes by log2 specificity, above a STAGE_V2_MIN_FOLD floor
STAGE_V2_SIZE          <- 50
STAGE_V2_MIN_PEAK_TPM  <- 10     # own-lineage peak (Pluripotency: every hPSC baseline)
STAGE_V2_MIN_FOLD      <- 2      # specificity floor, Shared peak ratio and Pluripotency loss
STAGE_V2_ME_MAX_ONSET  <- 24     # Mesendoderm: first induced in our DE by 24h, peaks by 36h, at 72h at most half its peak
STAGE_V2_ME_MAX_PEAK_H <- 36
STAGE_V2_DE_MAX_ONSET  <- 48     # Definitive_endoderm: first induced in our DE by 48h, at 72h above half its peak
STAGE_V2_RETENTION     <- 0.5
STAGE_V2_EARLY_MAX_H   <- 72     # matched window: our DE and NE end, Xu day 3
STAGE_V2_PAX6_MAX_H    <- 144    # Neuroepithelium: reaches half its Xu peak by day 6; Neural_progenitor: from day 7

get_stage_genesets_v2 <- function(infiles, outfile, additional_params) {

    # Version: 'ours' (Neuroectoderm and Shared from our NE only) or 'rep' (also induced in Xu by day 3)
    version <- additional_params[1]
    stopifnot(version %in% c('ours', 'rep'))

    # Split infiles
    our_table_file   <- infiles[grepl('s04-lineage_assignment.dir', infiles)]
    xu_table_file    <- infiles[grepl('s12-lineage_assignment_xu.dir', infiles)]
    de_tpm_file      <- infiles[grepl('/DE-timepoint_tpm', infiles)]
    ourne_tpm_file   <- infiles[grepl('/NE-timepoint_tpm', infiles)]
    xu_tpm_file      <- infiles[grepl('NE_ext-timepoint_tpm', infiles)]
    expression_files <- infiles[grepl('merged_expression', infiles)]
    histone_file     <- infiles[grepl('h1_histone_chip_tss_window', infiles)]
    factor_file      <- infiles[grepl('h1_chip_tss_window', infiles)]

    # Read
    our_dataframe <- fread(our_table_file)
    xu_dataframe  <- fread(xu_table_file)
    biotype_dataframe <- lapply(expression_files, function(x) unique(fread(x, select=c('gene_id', 'gene_biotype')))) %>%
        bind_rows() %>%
        distinct(gene_id, .keep_all=TRUE)

    # Get per-series TPM summaries: time of peak, first time at half the peak, TPM at 72h and peak over 0-72h
    tpm_summary <- function(tpm_file, prefix) {
        fread(tpm_file, select=c('gene_id', 'timepoint_h', 'mean_tpm')) %>%
            arrange(gene_id, timepoint_h) %>%
            group_by(gene_id) %>%
            summarize(peak_h=timepoint_h[which.max(mean_tpm)], half_h=timepoint_h[which(mean_tpm >= max(mean_tpm) / 2)[1]], end=mean_tpm[timepoint_h == STAGE_V2_EARLY_MAX_H][1],
                      peak_early=max(mean_tpm[timepoint_h <= STAGE_V2_EARLY_MAX_H]), .groups='drop') %>%
            rename_with(~ paste0(prefix, '_', .x), -gene_id)
    }
    tpm_dataframe <- tpm_summary(de_tpm_file, 'de') %>%
        full_join(tpm_summary(ourne_tpm_file, 'ourne'), by='gene_id') %>%
        full_join(tpm_summary(xu_tpm_file, 'xu'), by='gene_id')

    # Get per-series statistics: our DE and our NE from our gene table, Xu NE from the version B gene table (where ne_ = Xu)
    our_dataframe <- our_dataframe %>%
        transmute(gene_id, gene_our=gene,
                  de_induced=de_is_induced, de_first=de_first_activation, de_peak=de_max_tpm, de_base=de_baseline_expr, de_lfc_end=de_lfc_72h, de_padj_end=de_padj_72h,
                  ourne_induced=ne_is_induced, ourne_peak=ne_max_tpm, ourne_base=ne_baseline_expr, ourne_lfc_end=ne_lfc_72h, ourne_padj_end=ne_padj_72h)
    xu_dataframe <- xu_dataframe %>%
        transmute(gene_id, gene_xu=gene,
                  xu_induced=ne_is_induced, xu_first=ne_first_activation, xu_peak=ne_max_tpm, xu_base=ne_baseline_expr, xu_lfc_end=ne_lfc_72h, xu_padj_end=ne_padj_72h)

    # Merge; a gene filtered out of a series counts as not induced and at 0 TPM there
    merged_dataframe <- our_dataframe %>%
        full_join(xu_dataframe, by='gene_id') %>%
        left_join(tpm_dataframe, by='gene_id') %>%
        left_join(biotype_dataframe, by='gene_id') %>%
        mutate(
            gene = coalesce(gene_our, gene_xu),
            across(c(de_induced, ourne_induced, xu_induced), ~ coalesce(.x, FALSE)),
            across(c(de_peak, de_base, ourne_peak, ourne_base, xu_peak, xu_base, de_end, ourne_end, xu_end, xu_peak_early), ~ coalesce(.x, 0))
        ) %>%
        dplyr::select(-gene_our, -gene_xu)

    # Get rule quantities
    lost_in <- function(padj, lfc) coalesce(padj < 0.05 & lfc < -log2(STAGE_V2_MIN_FOLD), FALSE)
    candidate_dataframe <- merged_dataframe %>%
        mutate(
            gene_ok       = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding',
            baseline_max  = pmax(de_base, ourne_base, xu_base),
            baseline_min  = pmin(de_base, ourne_base, xu_base),
            ne_peak_early = pmax(ourne_peak, xu_peak_early),
            de_retention  = de_end / pmax(de_peak, 1e-9),
            xu_by_day3    = xu_induced & coalesce(xu_first <= STAGE_V2_EARLY_MAX_H, FALSE),
            ne_induced    = if (version == 'rep') ourne_induced & xu_by_day3 else ourne_induced,
            de_fold       = (de_peak + 1) / (pmax(baseline_max, ne_peak_early) + 1),
            ne_fold       = (ourne_peak + 1) / (pmax(baseline_max, de_peak) + 1),
            xu_fold       = (xu_peak + 1) / (pmax(baseline_max, de_peak) + 1),
            shared_fold   = (pmin(de_peak, ourne_peak) + 1) / (baseline_max + 1),
            shared_ratio  = (pmax(de_peak, ourne_peak) + 1) / (pmin(de_peak, ourne_peak) + 1),
            pluri_fold    = (baseline_min + 1) / (pmax(de_end, ourne_end, xu_end) + 1),
            pluri_ok      = baseline_min >= STAGE_V2_MIN_PEAK_TPM & lost_in(de_padj_end, de_lfc_end) & lost_in(ourne_padj_end, ourne_lfc_end) & lost_in(xu_padj_end, xu_lfc_end)
        )

    # Apply the stage rules; the case_when order makes the sets mutually exclusive
    candidate_dataframe <- candidate_dataframe %>%
        mutate(
            set_name = case_when(
                !gene_ok ~ 'none',
                de_induced & de_peak >= STAGE_V2_MIN_PEAK_TPM & de_fold >= STAGE_V2_MIN_FOLD & de_first <= STAGE_V2_ME_MAX_ONSET &
                    de_peak_h <= STAGE_V2_ME_MAX_PEAK_H & de_retention <= STAGE_V2_RETENTION                                         ~ 'Mesendoderm',
                de_induced & de_peak >= STAGE_V2_MIN_PEAK_TPM & de_fold >= STAGE_V2_MIN_FOLD & de_first <= STAGE_V2_DE_MAX_ONSET &
                    de_retention > STAGE_V2_RETENTION                                                                               ~ 'Definitive_endoderm',
                ne_induced & ourne_peak >= STAGE_V2_MIN_PEAK_TPM & ne_fold >= STAGE_V2_MIN_FOLD                                    ~ 'Neuroectoderm',
                xu_induced & xu_peak >= STAGE_V2_MIN_PEAK_TPM & xu_fold >= STAGE_V2_MIN_FOLD & xu_first >= STAGE_V2_EARLY_MAX_H &
                    xu_half_h <= STAGE_V2_PAX6_MAX_H                                                                                ~ 'Neuroepithelium',
                xu_induced & xu_peak >= STAGE_V2_MIN_PEAK_TPM & xu_fold >= STAGE_V2_MIN_FOLD & xu_first >= STAGE_V2_EARLY_MAX_H &
                    xu_half_h > STAGE_V2_PAX6_MAX_H                                                                                 ~ 'Neural_progenitor',
                de_induced & ne_induced & de_peak >= STAGE_V2_MIN_PEAK_TPM & ourne_peak >= STAGE_V2_MIN_PEAK_TPM &
                    shared_ratio < STAGE_V2_MIN_FOLD & shared_fold >= STAGE_V2_MIN_FOLD                                            ~ 'Shared',
                pluri_ok                                                                                                          ~ 'Pluripotency',
                !de_induced & !ourne_induced & !xu_induced                                                                         ~ 'Null_pool',
                TRUE                                                                                                               ~ 'none'
            ),
            score = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm') ~ log2(de_fold),
                set_name == 'Neuroectoderm'                           ~ log2(ne_fold),
                set_name %in% c('Neuroepithelium', 'Neural_progenitor') ~ log2(xu_fold),
                set_name == 'Shared'                                  ~ log2(shared_fold),
                set_name == 'Pluripotency'                            ~ log2(pluri_fold)
            )
        )

    # Flag Polycomb targets in hPSCs
    polycomb_ids <- union(fread(histone_file)[histone_mark %in% STAGE_POLYCOMB_MARKS]$gene_id, fread(factor_file)[tf_gene_name %in% STAGE_POLYCOMB_FACTORS]$gene_id)
    candidate_dataframe <- candidate_dataframe %>% mutate(polycomb=gene_id %in% polycomb_ids)

    # Rank each set by its score, one gene per symbol
    set_levels <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Neuroectoderm', 'Neuroepithelium', 'Neural_progenitor', 'Shared')
    ranked_dataframe <- candidate_dataframe %>%
        filter(set_name %in% set_levels) %>%
        group_by(set_name, gene) %>%
        slice_max(score, n=1, with_ties=FALSE) %>%
        group_by(set_name) %>%
        arrange(desc(score), .by_group=TRUE) %>%
        mutate(rank=row_number()) %>%
        ungroup()

    # Get the top-N set
    result_dataframe <- ranked_dataframe %>%
        filter(rank <= STAGE_V2_SIZE) %>%
        transmute(set_name, N=STAGE_V2_SIZE, gene, gene_id, rank, score) %>%
        arrange(factor(set_name, levels=set_levels), rank)

    # Sample null sets for each stage set from genes induced in no series, matched to the set on hPSC baseline (quantile bins
    # of the set's own genes) and Polycomb status, as in get_stage_genesets
    pool_dataframe <- candidate_dataframe %>%
        filter(set_name == 'Null_pool', gene_ok) %>%
        distinct(gene, .keep_all=TRUE)
    set.seed(SEED)
    null_dataframe <- lapply(set_levels, function(set) {
        set_dataframe <- ranked_dataframe %>% filter(set_name == set, rank <= STAGE_V2_SIZE)
        breaks <- unique(quantile(log10(set_dataframe$baseline_max + 0.01), probs=seq(0, 1, length.out=STAGE_NULL_BINS + 1)))
        stratum_of <- function(dataframe) paste(findInterval(log10(dataframe$baseline_max + 0.01), breaks[-c(1, length(breaks))]), dataframe$polycomb)
        target_vec <- table(stratum_of(set_dataframe))
        strata <- split(pool_dataframe, stratum_of(pool_dataframe))
        lapply(seq_len(STAGE_NULL_N), function(i) {
            lapply(names(target_vec), function(k) {
                stratum_dataframe <- strata[[k]]
                if (is.null(stratum_dataframe)) return(NULL)
                stratum_dataframe[sample(nrow(stratum_dataframe), min(target_vec[[k]], nrow(stratum_dataframe))), ]
            }) %>%
                bind_rows() %>%
                transmute(set_name=sprintf('Null_%s_%03d', set, i), N=STAGE_V2_SIZE, gene, gene_id, rank=row_number(), score=NA_real_)
        }) %>%
            bind_rows()
    }) %>%
        bind_rows()

    # Export null sets
    null_outfile <- gsub('gene_sets.tsv', 'null_sets.tsv', outfile)
    fwrite(null_dataframe, null_outfile, sep='\t')

    # Export set summary: candidates per set, specificity at the last rank, Polycomb targets in the set
    summary_dataframe <- ranked_dataframe %>%
        group_by(set_name) %>%
        summarize(nr_candidates=n(), nr_genes=min(n(), STAGE_V2_SIZE), fold_at_last_rank=round(2^score[min(n(), STAGE_V2_SIZE)], 2),
                  nr_polycomb=sum(polycomb[rank <= STAGE_V2_SIZE]), .groups='drop') %>%
        arrange(factor(set_name, levels=set_levels))
    summary_outfile <- gsub('gene_sets.tsv', 'summary.txt', outfile)
    fwrite(summary_dataframe, summary_outfile, sep='\t')

    # Export candidate table
    candidate_outfile <- gsub('gene_sets.tsv', 'candidates.tsv.gz', outfile)
    fwrite(candidate_dataframe %>% relocate(gene_id, gene, gene_biotype, set_name, score) %>% arrange(set_name, desc(score)), candidate_outfile, sep='\t')

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 5. Stage gene sets, version 3
#############################################
# Six non-overlapping sets from our DE and our NE alone, fit in one DESeq2 model (~ condition) on the bulk-rnaseq counts, with the DE ES 0h
# and NE E8 0h samples pooled as one hPSC baseline (they overlap in a joint PCA) and the GEO-batch NE samples dropped. Each series timepoint
# is compared to the baseline, and DE to NE at each matched timepoint, with ashr-shrunken log2 fold changes. A gene is up at a timepoint
# at padj < STAGE_V3_PADJ and shrunken LFC > STAGE_V3_MIN_LFC over the baseline. Lineage specificity is the DE-vs-NE LFC at the
# series' own peak, above STAGE_V3_MIN_LFC at padj < STAGE_V3_PADJ:
# Mesendoderm (DE, up by 24h, peaks by 36h, at 72h below half its peak), Definitive_endoderm (DE, up by 48h, at 72h at least half its peak),
# Early_neuroectoderm (NE, same timing as Mesendoderm), Anterior_neuroectoderm (NE, at 72h at least half its peak), Shared_exit (up in both,
# peaks within STAGE_V3_MIN_LFC of each other and specific to neither) and Pluripotency (up in neither, down in both at 72h, expressed at
# baseline). A gene specific to both lineages goes to the more specific one. Genes must be protein-coding and pass the ES expression filter.
# Each set is the top STAGE_V3_SIZE genes by score
STAGE_V3_SIZE          <- 50
STAGE_V3_PADJ          <- 0.05
STAGE_V3_MIN_LFC       <- 1      # up/down over the baseline, lineage specificity and the Shared_exit peak difference (log2)
STAGE_V3_EARLY_MAX_H   <- 24     # Mesendoderm and Early_neuroectoderm: first up by 24h, peak by 36h
STAGE_V3_EARLY_PEAK_H  <- 36
STAGE_V3_DE_MAX_ONSET  <- 48     # Definitive_endoderm: first up by 48h
STAGE_V3_END_H         <- 72
STAGE_V3_PLURI_MIN_TPM <- 10     # Pluripotency: mean baseline TPM
STAGE_V3_ES_MIN_TPM    <- 1      # ES expression filter: at least this TPM in at least STAGE_V3_ES_MIN_N of the ES 0h samples
STAGE_V3_ES_MIN_N      <- 2
STAGE_V3_MIN_COUNTS    <- 10     # DESeq2 gene filter: at least this many counts in at least STAGE_V3_MIN_SAMPLES samples
STAGE_V3_MIN_SAMPLES   <- 3

get_stage_genesets_v3 <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(DESeq2))

    # Split infiles
    de_file      <- infiles[grepl('ESC_DE-merged_expression', infiles)]
    ne_file      <- infiles[grepl('NE_differentiation-merged_expression', infiles)]
    histone_file <- infiles[grepl('h1_histone_chip_tss_window', infiles)]
    factor_file  <- infiles[grepl('h1_chip_tss_window', infiles)]

    # Read; drop the GEO-batch NE samples
    expression_dataframe <- bind_rows(fread(de_file), fread(ne_file)) %>%
        filter(!grepl('GSM', sample))

    # Get sample table: series, timepoint and condition, with both 0h groups pooled as the hPSC baseline
    sample_dataframe <- expression_dataframe %>%
        distinct(sample) %>%
        mutate(series=ifelse(grepl('^Sample_', sample), 'NE', 'DE'),
               timepoint_h=as.integer(sub('.*?(\\d+)h.*', '\\1', sample)),
               condition=ifelse(timepoint_h == 0, 'hPSC_0h', paste0(series, '_', timepoint_h, 'h'))) %>%
        as.data.frame()
    rownames(sample_dataframe) <- sample_dataframe$sample
    timepoints <- sort(setdiff(unique(sample_dataframe$timepoint_h), 0))

    # Get count matrix over the union of genes; a gene missing from one table was filtered there for low counts, so it counts as 0
    count_matrix <- expression_dataframe %>%
        dplyr::select(gene_id, sample, counts) %>%
        pivot_wider(names_from=sample, values_from=counts, values_fill=0) %>%
        column_to_rownames('gene_id') %>%
        as.matrix()
    count_matrix <- round(count_matrix[, sample_dataframe$sample])

    # Fit
    dds <- DESeqDataSetFromMatrix(count_matrix, sample_dataframe, design=~ condition)
    dds <- dds[rowSums(counts(dds) >= STAGE_V3_MIN_COUNTS) >= STAGE_V3_MIN_SAMPLES, ]
    dds <- DESeq(dds, quiet=TRUE)

    # Get shrunken contrasts: each series timepoint over the baseline, and DE over NE at each timepoint
    shrink_contrast <- function(numerator, denominator) {
        lfcShrink(dds, contrast=c('condition', numerator, denominator), type='ashr', quiet=TRUE) %>%
            as.data.frame() %>%
            rownames_to_column('gene_id') %>%
            transmute(gene_id, lfc=log2FoldChange, padj)
    }
    contrast_dataframe <- lapply(timepoints, function(t) {
        bind_rows(shrink_contrast(paste0('DE_', t, 'h'), 'hPSC_0h') %>% mutate(comparison='de'),
                  shrink_contrast(paste0('NE_', t, 'h'), 'hPSC_0h') %>% mutate(comparison='ne'),
                  shrink_contrast(paste0('DE_', t, 'h'), paste0('NE_', t, 'h')) %>% mutate(comparison='dn')) %>%
            mutate(timepoint_h=t)
    }) %>%
        bind_rows()

    # Get gene annotation, mean baseline TPM and the ES expression filter
    annotation_dataframe <- expression_dataframe %>%
        distinct(gene_id, gene=gene_name, gene_biotype) %>%
        distinct(gene_id, .keep_all=TRUE)
    baseline_dataframe <- expression_dataframe %>%
        filter(sample %in% sample_dataframe$sample[sample_dataframe$condition == 'hPSC_0h']) %>%
        group_by(gene_id) %>%
        summarize(baseline_tpm=mean(tpm), es_ok=sum(tpm[grepl('^ES_0h', sample)] >= STAGE_V3_ES_MIN_TPM) >= STAGE_V3_ES_MIN_N, .groups='drop')

    # Get per-gene trajectory statistics; a series' specificity is the DE-vs-NE LFC at its own peak
    is_up   <- function(lfc, padj) coalesce(padj < STAGE_V3_PADJ & lfc > STAGE_V3_MIN_LFC, FALSE)
    is_down <- function(lfc, padj) coalesce(padj < STAGE_V3_PADJ & lfc < -STAGE_V3_MIN_LFC, FALSE)
    first_up <- function(timepoint_h, up) if (any(up)) min(timepoint_h[up]) else NA_real_
    gene_dataframe <- contrast_dataframe %>%
        pivot_wider(id_cols=c(gene_id, timepoint_h), names_from=comparison, values_from=c(lfc, padj), names_glue='{comparison}_{.value}') %>%
        arrange(gene_id, timepoint_h) %>%
        group_by(gene_id) %>%
        summarize(
            de_induced=any(is_up(de_lfc, de_padj)), de_onset=first_up(timepoint_h, is_up(de_lfc, de_padj)),
            de_peak=max(de_lfc, na.rm=TRUE), de_peak_h=timepoint_h[which.max(de_lfc)],
            de_end=de_lfc[timepoint_h == STAGE_V3_END_H], de_end_padj=de_padj[timepoint_h == STAGE_V3_END_H],
            de_spec=dn_lfc[which.max(de_lfc)], de_spec_padj=dn_padj[which.max(de_lfc)],
            ne_induced=any(is_up(ne_lfc, ne_padj)), ne_onset=first_up(timepoint_h, is_up(ne_lfc, ne_padj)),
            ne_peak=max(ne_lfc, na.rm=TRUE), ne_peak_h=timepoint_h[which.max(ne_lfc)],
            ne_end=ne_lfc[timepoint_h == STAGE_V3_END_H], ne_end_padj=ne_padj[timepoint_h == STAGE_V3_END_H],
            ne_spec=-dn_lfc[which.max(ne_lfc)], ne_spec_padj=dn_padj[which.max(ne_lfc)],
            changed=any(is_up(de_lfc, de_padj) | is_down(de_lfc, de_padj) | is_up(ne_lfc, ne_padj) | is_down(ne_lfc, ne_padj)),
            .groups='drop'
        ) %>%
        left_join(annotation_dataframe, by='gene_id') %>%
        left_join(baseline_dataframe, by='gene_id')

    # Apply the stage rules: each series' set first, then the more specific series where both apply
    candidate_dataframe <- gene_dataframe %>%
        mutate(
            gene_ok    = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding' & coalesce(es_ok, FALSE),
            de_ok      = coalesce(de_spec > STAGE_V3_MIN_LFC & de_spec_padj < STAGE_V3_PADJ, FALSE),
            ne_ok      = coalesce(ne_spec > STAGE_V3_MIN_LFC & ne_spec_padj < STAGE_V3_PADJ, FALSE),
            de_kept    = de_end >= de_peak - 1,
            ne_kept    = ne_end >= ne_peak - 1,
            de_set     = case_when(
                de_induced & de_ok & de_onset <= STAGE_V3_EARLY_MAX_H & de_peak_h <= STAGE_V3_EARLY_PEAK_H & !de_kept ~ 'Mesendoderm',
                de_induced & de_ok & de_onset <= STAGE_V3_DE_MAX_ONSET & de_kept                                     ~ 'Definitive_endoderm'
            ),
            ne_set     = case_when(
                ne_induced & ne_ok & ne_onset <= STAGE_V3_EARLY_MAX_H & ne_peak_h <= STAGE_V3_EARLY_PEAK_H & !ne_kept ~ 'Early_neuroectoderm',
                ne_induced & ne_ok & ne_kept                                                                         ~ 'Anterior_neuroectoderm'
            ),
            shared_ok  = de_induced & ne_induced & abs(de_peak - ne_peak) < STAGE_V3_MIN_LFC & coalesce(abs(de_spec) < STAGE_V3_MIN_LFC & abs(ne_spec) < STAGE_V3_MIN_LFC, FALSE),
            pluri_ok   = !de_induced & !ne_induced & is_down(de_end, de_end_padj) & is_down(ne_end, ne_end_padj) & baseline_tpm >= STAGE_V3_PLURI_MIN_TPM,
            set_name   = case_when(
                !gene_ok                                                  ~ 'none',
                !is.na(de_set) & (is.na(ne_set) | de_spec >= ne_spec)     ~ de_set,
                !is.na(ne_set)                                            ~ ne_set,
                shared_ok                                                 ~ 'Shared_exit',
                pluri_ok                                                  ~ 'Pluripotency',
                !changed                                                  ~ 'Null_pool',
                TRUE                                                      ~ 'none'
            ),
            score      = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')              ~ de_spec,
                set_name %in% c('Early_neuroectoderm', 'Anterior_neuroectoderm')   ~ ne_spec,
                set_name == 'Shared_exit'                                          ~ pmin(de_peak, ne_peak),
                set_name == 'Pluripotency'                                         ~ -pmax(de_end, ne_end)
            )
        )

    # Flag Polycomb targets in hPSCs
    polycomb_ids <- union(fread(histone_file)[histone_mark %in% STAGE_POLYCOMB_MARKS]$gene_id, fread(factor_file)[tf_gene_name %in% STAGE_POLYCOMB_FACTORS]$gene_id)
    candidate_dataframe <- candidate_dataframe %>% mutate(polycomb=gene_id %in% polycomb_ids)

    # Rank each set by its score, one gene per symbol
    set_levels <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Early_neuroectoderm', 'Anterior_neuroectoderm', 'Shared_exit')
    ranked_dataframe <- candidate_dataframe %>%
        filter(set_name %in% set_levels) %>%
        group_by(set_name, gene) %>%
        slice_max(score, n=1, with_ties=FALSE) %>%
        group_by(set_name) %>%
        arrange(desc(score), .by_group=TRUE) %>%
        mutate(rank=row_number()) %>%
        ungroup()

    # Get the top-N set
    result_dataframe <- ranked_dataframe %>%
        filter(rank <= STAGE_V3_SIZE) %>%
        transmute(set_name, N=STAGE_V3_SIZE, gene, gene_id, rank, score) %>%
        arrange(factor(set_name, levels=set_levels), rank)

    # Sample null sets for each stage set from unchanged genes, matched to the set on baseline TPM (quantile bins of the set's own genes)
    # and Polycomb status, as in get_stage_genesets
    pool_dataframe <- candidate_dataframe %>%
        filter(set_name == 'Null_pool') %>%
        distinct(gene, .keep_all=TRUE)
    set.seed(SEED)
    null_dataframe <- lapply(intersect(set_levels, unique(result_dataframe$set_name)), function(set) {
        set_dataframe <- ranked_dataframe %>% filter(set_name == set, rank <= STAGE_V3_SIZE)
        breaks <- unique(quantile(log10(set_dataframe$baseline_tpm + 0.01), probs=seq(0, 1, length.out=STAGE_NULL_BINS + 1)))
        stratum_of <- function(dataframe) paste(findInterval(log10(dataframe$baseline_tpm + 0.01), breaks[-c(1, length(breaks))]), dataframe$polycomb)
        target_vec <- table(stratum_of(set_dataframe))
        strata <- split(pool_dataframe, stratum_of(pool_dataframe))
        lapply(seq_len(STAGE_NULL_N), function(i) {
            lapply(names(target_vec), function(k) {
                stratum_dataframe <- strata[[k]]
                if (is.null(stratum_dataframe)) return(NULL)
                stratum_dataframe[sample(nrow(stratum_dataframe), min(target_vec[[k]], nrow(stratum_dataframe))), ]
            }) %>%
                bind_rows() %>%
                transmute(set_name=sprintf('Null_%s_%03d', set, i), N=STAGE_V3_SIZE, gene, gene_id, rank=row_number(), score=NA_real_)
        }) %>%
            bind_rows()
    }) %>%
        bind_rows()

    # Export null sets
    null_outfile <- gsub('gene_sets.tsv', 'null_sets.tsv', outfile)
    fwrite(null_dataframe, null_outfile, sep='\t')

    # Export set summary: candidates per set, score at the last rank, Polycomb targets in the set
    summary_dataframe <- ranked_dataframe %>%
        group_by(set_name) %>%
        summarize(nr_candidates=n(), nr_genes=min(n(), STAGE_V3_SIZE), score_at_last_rank=round(score[min(n(), STAGE_V3_SIZE)], 2),
                  nr_polycomb=sum(polycomb[rank <= STAGE_V3_SIZE]), .groups='drop') %>%
        arrange(factor(set_name, levels=set_levels))
    summary_outfile <- gsub('gene_sets.tsv', 'summary.txt', outfile)
    fwrite(summary_dataframe, summary_outfile, sep='\t')

    # Export shrunken contrasts and candidate table
    contrast_outfile <- gsub('gene_sets.tsv', 'contrasts.tsv.gz', outfile)
    fwrite(contrast_dataframe %>% relocate(comparison, timepoint_h, gene_id), contrast_outfile, sep='\t')
    candidate_outfile <- gsub('gene_sets.tsv', 'candidates.tsv.gz', outfile)
    fwrite(candidate_dataframe %>% relocate(gene_id, gene, gene_biotype, set_name, score) %>% arrange(set_name, desc(score)), candidate_outfile, sep='\t')

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 6. Stage contrasts (shared by versions 4-7)
#############################################
# One joint DESeq2 model (~ condition) over our DE and NE timecourses, from the Ensembl 112 kallisto merges, with the four hESC libraries (DE ESC_1/2,
# NE E8_0h_1/2) pooled as the hPSC_0h baseline. Each series timepoint is compared to the baseline, and DE to NE at each matched timepoint, with
# ashr-shrunken log2 fold changes. Also writes mean TPM per series and timepoint and a per-gene table (annotation, baseline TPM, ES expression
# flag, Polycomb flag). Every version 4-6 parameter combination reads these, so the model is fit once
STAGE_CONTRASTS_MIN_COUNTS  <- 10     # DESeq2 gene filter: at least this many counts in at least STAGE_CONTRASTS_MIN_SAMPLES samples
STAGE_CONTRASTS_MIN_SAMPLES <- 3
STAGE_ES_MIN_TPM            <- 1      # ES expression flag: at least this TPM in at least STAGE_ES_MIN_N of the four baseline libraries
STAGE_ES_MIN_N              <- 2

get_stage_contrasts <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(DESeq2))

    # Split infiles
    de_file      <- infiles[grepl('DE_timecourse-merged_expression', infiles)]
    ne_file      <- infiles[grepl('NE_timecourse-merged_expression', infiles)]
    histone_file <- infiles[grepl('h1_histone_chip_tss_window', infiles)]
    factor_file  <- infiles[grepl('h1_chip_tss_window', infiles)]

    # Read
    expression_dataframe <- bind_rows(fread(de_file) %>% mutate(series='DE'), fread(ne_file) %>% mutate(series='NE'))

    # Get sample table: baseline libraries (ESC_*, E8_0h_*) pooled as hPSC_0h, otherwise <series>_<h>h
    sample_dataframe <- expression_dataframe %>%
        distinct(sample, series) %>%
        mutate(baseline=grepl('^(ESC|E8_0h)_\\d+$', sample),
               timepoint_h=ifelse(baseline, 0, as.integer(sub('^(DE|NE)_(\\d+)h_\\d+$', '\\2', sample))),
               condition=ifelse(baseline, 'hPSC_0h', paste0(series, '_', timepoint_h, 'h'))) %>%
        as.data.frame()
    stopifnot(!anyNA(sample_dataframe$timepoint_h), sum(sample_dataframe$baseline) == 4)
    rownames(sample_dataframe) <- sample_dataframe$sample
    timepoints <- sort(setdiff(unique(sample_dataframe$timepoint_h), 0))

    # Get count matrix over the union of genes; a gene missing from one merge was filtered there for low counts, so it counts as 0
    count_matrix <- expression_dataframe %>%
        dplyr::select(gene_id, sample, counts) %>%
        pivot_wider(names_from=sample, values_from=counts, values_fill=0) %>%
        column_to_rownames('gene_id') %>%
        as.matrix()
    count_matrix <- round(count_matrix[, sample_dataframe$sample])

    # Fit
    dds <- DESeqDataSetFromMatrix(count_matrix, sample_dataframe, design=~ condition)
    dds <- dds[rowSums(counts(dds) >= STAGE_CONTRASTS_MIN_COUNTS) >= STAGE_CONTRASTS_MIN_SAMPLES, ]
    dds <- DESeq(dds, quiet=TRUE)

    # Get shrunken contrasts: each series timepoint over the baseline (de, ne), and DE over NE at each timepoint (dn)
    shrink_contrast <- function(numerator, denominator) {
        lfcShrink(dds, contrast=c('condition', numerator, denominator), type='ashr', quiet=TRUE) %>%
            as.data.frame() %>%
            rownames_to_column('gene_id') %>%
            transmute(gene_id, lfc=log2FoldChange, padj)
    }
    contrast_dataframe <- lapply(timepoints, function(t) {
        bind_rows(shrink_contrast(paste0('DE_', t, 'h'), 'hPSC_0h') %>% mutate(comparison='de'),
                  shrink_contrast(paste0('NE_', t, 'h'), 'hPSC_0h') %>% mutate(comparison='ne'),
                  shrink_contrast(paste0('DE_', t, 'h'), paste0('NE_', t, 'h')) %>% mutate(comparison='dn')) %>%
            mutate(timepoint_h=t)
    }) %>%
        bind_rows()

    # Get mean TPM per series and timepoint (series hPSC at 0h for the baseline); a gene missing from one merge is at 0 TPM there
    tpm_dataframe <- expression_dataframe %>%
        inner_join(sample_dataframe %>% dplyr::select(sample, baseline, timepoint_h), by='sample') %>%
        mutate(series=ifelse(baseline, 'hPSC', series)) %>%
        complete(gene_id, nesting(sample, series, timepoint_h), fill=list(tpm=0)) %>%
        group_by(gene_id, series, timepoint_h) %>%
        summarize(mean_tpm=mean(tpm), .groups='drop')

    # Get per-gene table: annotation, mean baseline TPM, ES expression flag and Polycomb target flag in hPSCs
    polycomb_ids <- union(fread(histone_file)[histone_mark %in% STAGE_POLYCOMB_MARKS]$gene_id, fread(factor_file)[tf_gene_name %in% STAGE_POLYCOMB_FACTORS]$gene_id)
    gene_dataframe <- expression_dataframe %>%
        distinct(gene_id, gene=gene_name, gene_biotype) %>%
        distinct(gene_id, .keep_all=TRUE) %>%
        left_join(expression_dataframe %>%
                      filter(sample %in% sample_dataframe$sample[sample_dataframe$baseline]) %>%
                      group_by(gene_id) %>%
                      summarize(baseline_tpm=sum(tpm) / 4, es_ok=sum(tpm >= STAGE_ES_MIN_TPM) >= STAGE_ES_MIN_N, .groups='drop'),
                  by='gene_id') %>%
        mutate(baseline_tpm=coalesce(baseline_tpm, 0), es_ok=coalesce(es_ok, FALSE), polycomb=gene_id %in% polycomb_ids)

    # Write
    fwrite(contrast_dataframe %>% relocate(comparison, timepoint_h, gene_id), outfile, sep='\t')
    fwrite(tpm_dataframe, gsub('contrasts.tsv.gz', 'timepoint_tpm.tsv.gz', outfile), sep='\t')
    fwrite(gene_dataframe, gsub('contrasts.tsv.gz', 'genes.tsv.gz', outfile), sep='\t')

}

#############################################
########## 7. Shared helpers for versions 4-7
#############################################
# Sets of the version 4-8 runs: versions 4-7 split our NE into Early_ and Late_neuroectoderm, version 8 has a single Neuroectoderm set
STAGE_SET_LEVELS <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Early_neuroectoderm', 'Late_neuroectoderm', 'Neuroectoderm', 'Shared_exit')
STAGE_PADJ_V4    <- 0.05
STAGE_END_H      <- 72

# Parse key=value parameter strings into a named list, numbers converted
parse_stage_params <- function(additional_params) {
    pairs <- strsplit(additional_params, '=')
    setNames(lapply(pairs, function(x) type.convert(x[2], as.is=TRUE)), sapply(pairs, `[`, 1))
}

# Read the stage contrasts outputs
read_stage_contrasts <- function(infiles) {
    list(contrasts=fread(infiles[grepl('stage_contrasts-contrasts', infiles)]),
         tpm=fread(infiles[grepl('stage_contrasts-timepoint_tpm', infiles)]),
         genes=fread(infiles[grepl('stage_contrasts-genes', infiles)]))
}

# Per-gene trajectory statistics from the shrunken contrasts, as in get_stage_genesets_v3: induced/onset/peak/end per series, and each series'
# specificity, the DE-vs-NE LFC at its own peak. changed (any significant change in either series at |LFC| > 1) defines the null pool for every
# version and parameter combination, so nulls stay comparable
get_stage_gene_statistics <- function(contrast_dataframe, min_lfc) {
    is_up    <- function(lfc, padj, cutoff) coalesce(padj < STAGE_PADJ_V4 & lfc > cutoff, FALSE)
    is_down  <- function(lfc, padj, cutoff) coalesce(padj < STAGE_PADJ_V4 & lfc < -cutoff, FALSE)
    first_up <- function(timepoint_h, up) if (any(up)) min(timepoint_h[up]) else NA_real_
    contrast_dataframe %>%
        pivot_wider(id_cols=c(gene_id, timepoint_h), names_from=comparison, values_from=c(lfc, padj), names_glue='{comparison}_{.value}') %>%
        arrange(gene_id, timepoint_h) %>%
        group_by(gene_id) %>%
        summarize(
            de_induced=any(is_up(de_lfc, de_padj, min_lfc)), de_onset=first_up(timepoint_h, is_up(de_lfc, de_padj, min_lfc)),
            de_peak=max(de_lfc, na.rm=TRUE), de_peak_h=timepoint_h[which.max(de_lfc)],
            de_end=de_lfc[timepoint_h == STAGE_END_H], de_end_padj=de_padj[timepoint_h == STAGE_END_H],
            de_spec=dn_lfc[which.max(de_lfc)], de_spec_padj=dn_padj[which.max(de_lfc)],
            ne_induced=any(is_up(ne_lfc, ne_padj, min_lfc)), ne_onset=first_up(timepoint_h, is_up(ne_lfc, ne_padj, min_lfc)),
            ne_peak=max(ne_lfc, na.rm=TRUE), ne_peak_h=timepoint_h[which.max(ne_lfc)],
            ne_end=ne_lfc[timepoint_h == STAGE_END_H], ne_end_padj=ne_padj[timepoint_h == STAGE_END_H],
            ne_spec=-dn_lfc[which.max(ne_lfc)], ne_spec_padj=dn_padj[which.max(ne_lfc)],
            de_down_end=is_down(de_end, de_end_padj, min_lfc), ne_down_end=is_down(ne_end, ne_end_padj, min_lfc),
            changed=any(is_up(de_lfc, de_padj, 1) | is_down(de_lfc, de_padj, 1) | is_up(ne_lfc, ne_padj, 1) | is_down(ne_lfc, ne_padj, 1)),
            .groups='drop'
        )
}

# Rank each set by score (one gene per symbol), keep the top size genes, sample matched nulls from unchanged genes and write the four outputs
# (gene sets, null sets, candidates, summary). Nulls: STAGE_NULL_N sets per stage set, matched on baseline TPM (quantile bins of the set's own
# genes) and Polycomb status, as in get_stage_genesets. With min_score set (version 7), a set keeps the genes scoring >= min_score, at least
# min_size and at most size, N is each set's own size, and a score profile (score at every 10th rank) is written too. min_score can also be a
# named vector with one threshold per set (version 8). Genes tied on score are ranked by tie_score when the candidates have one (version 18),
# otherwise they keep their candidate order
write_stage_outputs <- function(candidate_dataframe, size, outfile, min_score=-Inf, min_size=size) {

    # Rank
    if (!'tie_score' %in% colnames(candidate_dataframe)) candidate_dataframe$tie_score <- NA_real_
    ranked_dataframe <- candidate_dataframe %>%
        filter(set_name %in% STAGE_SET_LEVELS) %>%
        group_by(set_name, gene) %>%
        slice_max(score, n=1, with_ties=FALSE) %>%
        group_by(set_name) %>%
        arrange(desc(score), desc(tie_score), .by_group=TRUE) %>%
        mutate(rank=row_number()) %>%
        ungroup()
    adaptive <- any(is.finite(min_score))
    ranked_dataframe <- ranked_dataframe %>%
        mutate(threshold=if (length(min_score) > 1) min_score[set_name] else min_score,
               kept=rank <= size & (score >= threshold | rank <= min_size)) %>%
        group_by(set_name) %>%
        mutate(set_size=sum(kept)) %>%
        ungroup()
    result_dataframe <- ranked_dataframe %>%
        filter(kept) %>%
        transmute(set_name, N=if (adaptive) set_size else size, gene, gene_id, rank, score) %>%
        arrange(factor(set_name, levels=STAGE_SET_LEVELS), rank)

    # Sample nulls
    pool_dataframe <- candidate_dataframe %>%
        filter(!changed, gene_biotype %in% 'protein_coding', !is.na(gene), gene != '') %>%
        distinct(gene, .keep_all=TRUE)
    set.seed(SEED)
    null_dataframe <- lapply(intersect(STAGE_SET_LEVELS, unique(result_dataframe$set_name)), function(set) {
        set_dataframe <- ranked_dataframe %>% filter(set_name == set, kept)
        breaks <- unique(quantile(log10(set_dataframe$baseline_tpm + 0.01), probs=seq(0, 1, length.out=STAGE_NULL_BINS + 1)))
        stratum_of <- function(dataframe) paste(findInterval(log10(dataframe$baseline_tpm + 0.01), breaks[-c(1, length(breaks))]), dataframe$polycomb)
        target_vec <- table(stratum_of(set_dataframe))
        strata <- split(pool_dataframe, stratum_of(pool_dataframe))
        lapply(seq_len(STAGE_NULL_N), function(i) {
            lapply(names(target_vec), function(k) {
                stratum_dataframe <- strata[[k]]
                if (is.null(stratum_dataframe)) return(NULL)
                stratum_dataframe[sample(nrow(stratum_dataframe), min(target_vec[[k]], nrow(stratum_dataframe))), ]
            }) %>%
                bind_rows() %>%
                transmute(set_name=sprintf('Null_%s_%03d', set, i), N=if (adaptive) nrow(set_dataframe) else size, gene, gene_id, rank=row_number(), score=NA_real_)
        }) %>%
            bind_rows()
    }) %>%
        bind_rows()

    # Get summary: candidates per set, score at the last rank, Polycomb targets (and neural genes, if flagged) in the set
    summary_dataframe <- ranked_dataframe %>%
        group_by(set_name) %>%
        summarize(nr_candidates=n(), nr_genes=sum(kept), score_at_last_rank=round(score[sum(kept)], 3),
                  nr_polycomb=sum(polycomb[kept]), .groups='drop') %>%
        arrange(factor(set_name, levels=STAGE_SET_LEVELS))
    if ('neural' %in% colnames(ranked_dataframe)) {
        summary_dataframe <- summary_dataframe %>%
            left_join(ranked_dataframe %>% group_by(set_name) %>% summarize(nr_neural=sum(neural[kept]), .groups='drop'), by='set_name')
    }

    # Write the score profile: score at every 10th rank of each set's candidates
    if (adaptive) {
        profile_dataframe <- ranked_dataframe %>%
            filter(rank %% 10 == 0) %>%
            transmute(set_name, rank, score=round(score, 3), kept)
        fwrite(profile_dataframe, gsub('gene_sets.tsv', 'score_profile.tsv', outfile), sep='\t')
    }

    # Write
    fwrite(null_dataframe, gsub('gene_sets.tsv', 'null_sets.tsv', outfile), sep='\t')
    fwrite(summary_dataframe, gsub('gene_sets.tsv', 'summary.txt', outfile), sep='\t')
    fwrite(candidate_dataframe %>% relocate(gene_id, gene, gene_biotype, set_name, score) %>% arrange(set_name, desc(score)), gsub('gene_sets.tsv', 'candidates.tsv.gz', outfile), sep='\t')
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 8. Stage gene sets, version 4 (contrast rules)
#############################################
# v3's rules on the kallisto data, with every threshold a parameter: up = padj < 0.05 and shrunken LFC > min_lfc over the baseline; lineage
# specificity = DE-vs-NE LFC at the series' own peak > min_lfc. Mesendoderm / Early_neuroectoderm: first up by early_onset_h, peak by early_peak_h,
# at 72h below retention x peak; Definitive_endoderm / Late_neuroectoderm: first up by late_onset_h, at 72h at least retention x peak.
# Shared_exit: up in both, peaks within min_lfc, specific to neither. Pluripotency: up in neither, down at 72h in both, baseline >= pluri_min_tpm.
# A gene specific to both series goes to the more specific one. es_filter=on keeps only genes expressed in the hESC baseline

get_stage_genesets_v4 <- function(infiles, outfile, additional_params) {

    # Read
    params <- parse_stage_params(additional_params)
    stage <- read_stage_contrasts(infiles)
    log2_retention <- log2(params$retention)

    # Apply the rules
    candidate_dataframe <- get_stage_gene_statistics(stage$contrasts, params$min_lfc) %>%
        left_join(stage$genes, by='gene_id') %>%
        mutate(
            gene_ok   = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding' & (params$es_filter == 'off' | es_ok),
            de_ok     = coalesce(de_spec > params$min_lfc & de_spec_padj < STAGE_PADJ_V4, FALSE),
            ne_ok     = coalesce(ne_spec > params$min_lfc & ne_spec_padj < STAGE_PADJ_V4, FALSE),
            de_kept   = de_end >= de_peak + log2_retention,
            ne_kept   = ne_end >= ne_peak + log2_retention,
            de_set    = case_when(
                de_induced & de_ok & de_onset <= params$early_onset_h & de_peak_h <= params$early_peak_h & !de_kept ~ 'Mesendoderm',
                de_induced & de_ok & de_onset <= params$late_onset_h & de_kept                                      ~ 'Definitive_endoderm'
            ),
            ne_set    = case_when(
                ne_induced & ne_ok & ne_onset <= params$early_onset_h & ne_peak_h <= params$early_peak_h & !ne_kept ~ 'Early_neuroectoderm',
                ne_induced & ne_ok & ne_onset <= params$late_onset_h & ne_kept                                      ~ 'Late_neuroectoderm'
            ),
            shared_ok = de_induced & ne_induced & abs(de_peak - ne_peak) < params$min_lfc & coalesce(abs(de_spec) < params$min_lfc & abs(ne_spec) < params$min_lfc, FALSE),
            pluri_ok  = !de_induced & !ne_induced & de_down_end & ne_down_end & baseline_tpm >= params$pluri_min_tpm,
            set_name  = case_when(
                !gene_ok                                              ~ 'none',
                !is.na(de_set) & (is.na(ne_set) | de_spec >= ne_spec) ~ de_set,
                !is.na(ne_set)                                        ~ ne_set,
                shared_ok                                             ~ 'Shared_exit',
                pluri_ok                                              ~ 'Pluripotency',
                TRUE                                                  ~ 'none'
            ),
            score     = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')           ~ de_spec,
                set_name %in% c('Early_neuroectoderm', 'Late_neuroectoderm')    ~ ne_spec,
                set_name == 'Shared_exit'                                       ~ pmin(de_peak, ne_peak),
                set_name == 'Pluripotency'                                      ~ -pmax(de_end, ne_end)
            )
        )

    # Write
    write_stage_outputs(candidate_dataframe, params$size, outfile)

}

#############################################
########## 9. Stage gene sets, version 5 (mfuzz-anchored)
#############################################
# Sets taken from the mfuzz clusters of each timecourse (DE at de_k, NE at ne_k): each set is the cluster holding the most of its anchor genes
# (ties broken by summed membership). Mesendoderm and Definitive_endoderm come from DE clusters, Early_ and Late_neuroectoderm from NE clusters,
# each keeping members with membership >= min_membership and lineage specificity (DE-vs-NE LFC at the series' own peak, from the stage contrasts)
# >= min_spec, ranked by membership. Pluripotency: members of the pluripotency cluster in both series, ranked by the lower membership.
# Shared_exit: as in version 4 (up in both at |LFC| > 1, peaks within 1, specific to neither). A gene in a DE and an NE set goes to the more specific one
STAGE_V5_ANCHORS <- list(
    Pluripotency        = c('NANOG', 'POU5F1', 'PRDM14', 'ZFP42'),
    Mesendoderm         = c('TBXT', 'MIXL1', 'EOMES', 'MESP1'),
    Definitive_endoderm = c('SOX17', 'FOXA2', 'CXCR4', 'PRDM1'),
    Early_neuroectoderm = c('BMP4', 'NES', 'FEZF1'),
    Late_neuroectoderm  = c('SOX1', 'OTX2', 'SIX3', 'ZIC1', 'PAX3', 'POU3F1')
)

get_stage_genesets_v5 <- function(infiles, outfile, additional_params) {

    # Read
    params <- parse_stage_params(additional_params)
    stage <- read_stage_contrasts(infiles)
    de_membership <- fread(infiles[grepl(glue('DE_timecourse-gene_clustering_data_var0.3_k{params$de_k}.tsv'), infiles)])
    ne_membership <- fread(infiles[grepl(glue('NE_timecourse-gene_clustering_data_var0.3_k{params$ne_k}.tsv'), infiles)])

    # Get each set's cluster: the one with the most anchor genes, then the highest summed membership
    anchor_cluster <- function(membership_dataframe, anchors) {
        membership_dataframe %>%
            filter(gene_name %in% anchors) %>%
            group_by(cluster) %>%
            summarize(nr_anchors=n(), membership_sum=sum(membership_score), .groups='drop') %>%
            arrange(desc(nr_anchors), desc(membership_sum)) %>%
            pull(cluster) %>%
            head(1)
    }
    de_clusters <- sapply(c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm'), function(set) anchor_cluster(de_membership, STAGE_V5_ANCHORS[[set]]))
    ne_clusters <- sapply(c('Pluripotency', 'Early_neuroectoderm', 'Late_neuroectoderm'), function(set) anchor_cluster(ne_membership, STAGE_V5_ANCHORS[[set]]))
    message(glue('DE k={params$de_k}: {paste(names(de_clusters), de_clusters, sep="=C", collapse=", ")}; NE k={params$ne_k}: {paste(names(ne_clusters), ne_clusters, sep="=C", collapse=", ")}'))

    # Get each gene's DE and NE cluster set (membership >= min_membership)
    cluster_set <- function(membership_dataframe, clusters) {
        membership_dataframe %>%
            filter(membership_score >= params$min_membership, cluster %in% clusters) %>%
            transmute(gene_id, set=names(clusters)[match(cluster, clusters)], membership=membership_score)
    }
    de_set_dataframe <- cluster_set(de_membership, de_clusters) %>% dplyr::rename(de_set=set, de_membership=membership)
    ne_set_dataframe <- cluster_set(ne_membership, ne_clusters) %>% dplyr::rename(ne_set=set, ne_membership=membership)

    # Apply the rules
    candidate_dataframe <- get_stage_gene_statistics(stage$contrasts, 1) %>%
        left_join(stage$genes, by='gene_id') %>%
        left_join(de_set_dataframe, by='gene_id') %>%
        left_join(ne_set_dataframe, by='gene_id') %>%
        mutate(
            gene_ok   = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding' & (params$es_filter == 'off' | es_ok),
            de_line   = de_set %in% c('Mesendoderm', 'Definitive_endoderm') & coalesce(de_spec >= params$min_spec, FALSE),
            ne_line   = ne_set %in% c('Early_neuroectoderm', 'Late_neuroectoderm') & coalesce(ne_spec >= params$min_spec, FALSE),
            shared_ok = de_induced & ne_induced & abs(de_peak - ne_peak) < 1 & coalesce(abs(de_spec) < 1 & abs(ne_spec) < 1, FALSE),
            pluri_ok  = de_set %in% 'Pluripotency' & ne_set %in% 'Pluripotency',
            set_name  = case_when(
                !gene_ok                                  ~ 'none',
                de_line & (!ne_line | de_spec >= ne_spec) ~ de_set,
                ne_line                                   ~ ne_set,
                pluri_ok                                  ~ 'Pluripotency',
                shared_ok                                 ~ 'Shared_exit',
                TRUE                                      ~ 'none'
            ),
            score     = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')        ~ de_membership,
                set_name %in% c('Early_neuroectoderm', 'Late_neuroectoderm') ~ ne_membership,
                set_name == 'Pluripotency'                                   ~ pmin(de_membership, ne_membership),
                set_name == 'Shared_exit'                                    ~ pmin(de_peak, ne_peak)
            )
        )

    # Write
    write_stage_outputs(candidate_dataframe, params$size, outfile)

}

#############################################
########## 10. Stage gene sets, version 6 (TPM ratios)
#############################################
# Version 2's TPM rules on our two series only, from the mean TPM per timepoint: a series induces a gene if its peak is >= min_peak_tpm and
# (peak + 1) / (baseline + 1) >= min_fold; onset is the first timepoint at that fold; specificity = (peak + 1) / (max(baseline, other series'
# peak over the same 0-72h window) + 1) >= min_fold. Timing and retention rules as version 4, on TPM (72h >= retention x peak).
# Pluripotency: baseline >= min_peak_tpm, induced in neither, (baseline + 1) / (72h + 1) >= min_fold in both. Shared_exit: induced in both,
# peaks within min_fold of each other, specific to neither. Scores are log2 folds

get_stage_genesets_v6 <- function(infiles, outfile, additional_params) {

    # Read
    params <- parse_stage_params(additional_params)
    stage <- read_stage_contrasts(infiles)

    # Get per-gene TPM statistics per series
    baseline_dataframe <- stage$tpm %>% filter(series == 'hPSC') %>% transmute(gene_id, base=mean_tpm)
    series_dataframe <- stage$tpm %>%
        filter(series != 'hPSC') %>%
        inner_join(baseline_dataframe, by='gene_id') %>%
        arrange(gene_id, series, timepoint_h) %>%
        group_by(gene_id, series) %>%
        summarize(peak=max(mean_tpm), peak_h=timepoint_h[which.max(mean_tpm)], end=mean_tpm[timepoint_h == STAGE_END_H],
                  onset=if (any((mean_tpm + 1) / (base + 1) >= params$min_fold)) min(timepoint_h[(mean_tpm + 1) / (base + 1) >= params$min_fold]) else NA_real_,
                  base=base[1], .groups='drop') %>%
        mutate(induced=peak >= params$min_peak_tpm & (peak + 1) / (base + 1) >= params$min_fold, kept=end >= params$retention * peak) %>%
        pivot_wider(id_cols=c(gene_id, base), names_from=series, values_from=c(peak, peak_h, end, onset, induced, kept), names_glue='{tolower(series)}_{.value}')

    # Apply the rules
    candidate_dataframe <- series_dataframe %>%
        left_join(get_stage_gene_statistics(stage$contrasts, 1) %>% dplyr::select(gene_id, changed), by='gene_id') %>%
        left_join(stage$genes, by='gene_id') %>%
        mutate(
            changed   = coalesce(changed, FALSE),
            de_spec   = log2((de_peak + 1) / (pmax(base, ne_peak) + 1)),
            ne_spec   = log2((ne_peak + 1) / (pmax(base, de_peak) + 1)),
            gene_ok   = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding' & (params$es_filter == 'off' | es_ok),
            de_ok     = de_spec >= log2(params$min_fold),
            ne_ok     = ne_spec >= log2(params$min_fold),
            de_set    = case_when(
                de_induced & de_ok & de_onset <= params$early_onset_h & de_peak_h <= params$early_peak_h & !de_kept ~ 'Mesendoderm',
                de_induced & de_ok & de_onset <= params$late_onset_h & de_kept                                      ~ 'Definitive_endoderm'
            ),
            ne_set    = case_when(
                ne_induced & ne_ok & ne_onset <= params$early_onset_h & ne_peak_h <= params$early_peak_h & !ne_kept ~ 'Early_neuroectoderm',
                ne_induced & ne_ok & ne_onset <= params$late_onset_h & ne_kept                                      ~ 'Late_neuroectoderm'
            ),
            shared_ok = de_induced & ne_induced & abs(log2((de_peak + 1) / (ne_peak + 1))) < log2(params$min_fold) & !de_ok & !ne_ok,
            pluri_ok  = !de_induced & !ne_induced & base >= params$min_peak_tpm &
                        (base + 1) / (de_end + 1) >= params$min_fold & (base + 1) / (ne_end + 1) >= params$min_fold,
            set_name  = case_when(
                !gene_ok                                              ~ 'none',
                !is.na(de_set) & (is.na(ne_set) | de_spec >= ne_spec) ~ de_set,
                !is.na(ne_set)                                        ~ ne_set,
                shared_ok                                             ~ 'Shared_exit',
                pluri_ok                                              ~ 'Pluripotency',
                TRUE                                                  ~ 'none'
            ),
            score     = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')        ~ de_spec,
                set_name %in% c('Early_neuroectoderm', 'Late_neuroectoderm') ~ ne_spec,
                set_name == 'Shared_exit'                                    ~ log2((pmin(de_peak, ne_peak) + 1) / (base + 1)),
                set_name == 'Pluripotency'                                   ~ log2((base + 1) / (pmax(de_end, ne_end) + 1))
            )
        )

    # Write
    write_stage_outputs(candidate_dataframe, params$size, outfile)

}

#############################################
########## 11. Stage gene sets, version 7 (hybrid)
#############################################
# Version 4's statistics with version 6's expression floor and a capped score. Lineage sets: induced (padj < 0.05, shrunken LFC > min_lfc over the
# baseline), own-series peak >= min_peak_tpm, and DE-vs-NE padj < 0.05 with LFC >= min_spec at the own peak; timing and retention as version 4.
# Score = min(own peak LFC, cap) + min(specificity, cap), so a gene ranks high for being both strongly induced and specific, not only for being
# absent from the other lineage. Pluripotency: baseline >= min_peak_tpm, induced in neither, down at 72h in both; score = the smaller loss.
# Shared_exit: induced in both, both peaks >= min_peak_tpm, |specificity| < min_spec in both, peak LFCs within 1; score = the smaller peak.
# Sets keep the genes scoring >= min_score, at least min_size and at most max_size. Candidates are flagged neural if in GO neurogenesis
# (GO:0022008) or central nervous system development (GO:0007417); GO:0007399 nervous system development is too large to be in MSigDB
STAGE_NEURAL_TERMS <- c('GOBP_NEUROGENESIS', 'GOBP_CENTRAL_NERVOUS_SYSTEM_DEVELOPMENT')

get_stage_genesets_v7 <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(msigdbr))

    # Read
    params <- parse_stage_params(additional_params)
    stage <- read_stage_contrasts(infiles)
    neural_genes <- msigdbr(species='Homo sapiens', collection='C5', subcollection='GO:BP') %>%
        filter(gs_name %in% STAGE_NEURAL_TERMS) %>%
        pull(gene_symbol) %>%
        unique()

    # Get own-series peak TPM
    peak_tpm_dataframe <- stage$tpm %>%
        filter(series != 'hPSC') %>%
        group_by(gene_id, series) %>%
        summarize(peak_tpm=max(mean_tpm), .groups='drop') %>%
        pivot_wider(id_cols=gene_id, names_from=series, values_from=peak_tpm, names_glue='{tolower(series)}_peak_tpm', values_fill=0)

    # Apply the rules
    log2_retention <- log2(params$retention)
    cap <- function(x) pmin(x, params$cap)
    candidate_dataframe <- get_stage_gene_statistics(stage$contrasts, params$min_lfc) %>%
        left_join(peak_tpm_dataframe, by='gene_id') %>%
        left_join(stage$genes, by='gene_id') %>%
        mutate(
            neural    = gene %in% neural_genes,
            gene_ok   = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding' & (params$es_filter == 'off' | es_ok),
            de_ok     = de_induced & coalesce(de_peak_tpm >= params$min_peak_tpm, FALSE) & coalesce(de_spec >= params$min_spec & de_spec_padj < STAGE_PADJ_V4, FALSE),
            ne_ok     = ne_induced & coalesce(ne_peak_tpm >= params$min_peak_tpm, FALSE) & coalesce(ne_spec >= params$min_spec & ne_spec_padj < STAGE_PADJ_V4, FALSE),
            de_kept   = de_end >= de_peak + log2_retention,
            ne_kept   = ne_end >= ne_peak + log2_retention,
            de_set    = case_when(
                de_ok & de_onset <= params$early_onset_h & de_peak_h <= params$early_peak_h & !de_kept ~ 'Mesendoderm',
                de_ok & de_onset <= params$late_onset_h & de_kept                                      ~ 'Definitive_endoderm'
            ),
            ne_set    = case_when(
                ne_ok & ne_onset <= params$early_onset_h & ne_peak_h <= params$early_peak_h & !ne_kept ~ 'Early_neuroectoderm',
                ne_ok & ne_onset <= params$late_onset_h & ne_kept                                      ~ 'Late_neuroectoderm'
            ),
            shared_ok = de_induced & ne_induced & coalesce(de_peak_tpm >= params$min_peak_tpm & ne_peak_tpm >= params$min_peak_tpm, FALSE) &
                        abs(de_peak - ne_peak) < 1 & coalesce(abs(de_spec) < params$min_spec & abs(ne_spec) < params$min_spec, FALSE),
            pluri_ok  = !de_induced & !ne_induced & de_down_end & ne_down_end & baseline_tpm >= params$min_peak_tpm,
            set_name  = case_when(
                !gene_ok                                              ~ 'none',
                !is.na(de_set) & (is.na(ne_set) | de_spec >= ne_spec) ~ de_set,
                !is.na(ne_set)                                        ~ ne_set,
                shared_ok                                             ~ 'Shared_exit',
                pluri_ok                                              ~ 'Pluripotency',
                TRUE                                                  ~ 'none'
            ),
            score     = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')        ~ cap(de_peak) + cap(de_spec),
                set_name %in% c('Early_neuroectoderm', 'Late_neuroectoderm') ~ cap(ne_peak) + cap(ne_spec),
                set_name == 'Shared_exit'                                    ~ cap(pmin(de_peak, ne_peak)),
                set_name == 'Pluripotency'                                   ~ cap(-pmax(de_end, ne_end))
            )
        )

    # Write
    write_stage_outputs(candidate_dataframe, params$max_size, outfile, min_score=params$min_score, min_size=params$min_size)

}

#############################################
########## 12. Per-sample TPM (version 8)
#############################################
# TPM per sample from our DE and NE kallisto merges, with series, timepoint and the baseline flag (ESC_* and E8_0h_* libraries), for version 8's
# replicate check. Kept apart from get_stage_contrasts so the DESeq2 fit behind versions 4-7 is not redone

get_stage_sample_tpm <- function(infiles, outfile) {

    # Read
    expression_dataframe <- bind_rows(fread(infiles[grepl('DE_timecourse-merged_expression', infiles)]) %>% mutate(series='DE'),
                                      fread(infiles[grepl('NE_timecourse-merged_expression', infiles)]) %>% mutate(series='NE'))

    # Get sample annotation
    result_dataframe <- expression_dataframe %>%
        mutate(baseline=grepl('^(ESC|E8_0h)_\\d+$', sample),
               timepoint_h=ifelse(baseline, 0, as.integer(sub('^(DE|NE)_(\\d+)h_\\d+$', '\\2', sample)))) %>%
        transmute(gene_id, sample, series, timepoint_h, baseline, tpm)
    stopifnot(!anyNA(result_dataframe$timepoint_h))

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 12b. Stage contrasts, Xu NE (v18-style external Neuroectoderm)
#############################################
# Inputs for a v18-style Neuroectoderm set from the Xu et al. NE timecourse (GSE279036, NT set1) in place of our NE, scored by the unchanged
# get_stage_genesets_v9 rules. One DESeq2 model (~0 + condition) over our DE timecourse with our four hESC libraries (DE ESC_1/2, NE E8_0h_1/2)
# as its baseline, and the Xu NE timecourse with its own 0h libraries as the Xu baseline. Each series is compared to its own lab's baseline (de, ne),
# and specificity (dn) is the difference of the two inductions, (DE_t - hPSC) - (XuNE_t - Xu_0h), which equals v18's direct DE-vs-NE contrast
# when the baseline is shared and removes the between-lab offset here. Only the timepoints both series have (24, 48, 72h) are used. The per-gene
# baseline TPM (replicate check, null matching) and ES flag are from the Xu 0h libraries, the baseline of the NE series this set is taken from
STAGE_XU_TIMEPOINTS <- c(24, 48, 72)

get_stage_contrasts_xu <- function(infiles, outfile) {

    # Library
    suppressPackageStartupMessages(require(DESeq2))

    # Split infiles
    de_file      <- infiles[grepl('DE_timecourse-merged_expression', infiles)]
    ne_file      <- infiles[grepl('NE_timecourse-merged_expression', infiles)]
    xu_file      <- infiles[grepl('NE_ext-merged_expression', infiles)]
    histone_file <- infiles[grepl('h1_histone_chip_tss_window', infiles)]
    factor_file  <- infiles[grepl('h1_chip_tss_window', infiles)]
    v18_file     <- infiles[grepl('stage_contrasts/stage_contrasts-contrasts', infiles)]

    # Read: our DE timecourse, our NE hESC libraries only, and the Xu NE timecourse
    expression_dataframe <- bind_rows(
        fread(de_file) %>% mutate(series='DE'),
        fread(ne_file) %>% filter(grepl('^E8_0h_\\d+$', sample)) %>% mutate(series='DE'),
        fread(xu_file) %>% mutate(series='NE')
    )

    # Get sample table: our hESC libraries are hPSC_0h, the Xu 0h libraries Xu_0h, otherwise <series>_<h>h at the shared timepoints
    sample_dataframe <- expression_dataframe %>%
        distinct(sample, series) %>%
        mutate(baseline=grepl('^(ESC|E8_0h)_\\d+$|_0h_rep\\d+_', sample),
               timepoint_h=case_when(baseline ~ 0,
                                     series == 'DE' ~ as.numeric(sub('^DE_(\\d+)h_\\d+$', '\\1', sample)),
                                     series == 'NE' ~ as.numeric(sub('^Sample_NT_set1_(\\d+)h_rep\\d+_GSM\\d+$', '\\1', sample))),
               condition=case_when(baseline & series == 'DE' ~ 'hPSC_0h', baseline ~ 'Xu_0h', TRUE ~ paste0(series, '_', timepoint_h, 'h'))) %>%
        filter(baseline | timepoint_h %in% STAGE_XU_TIMEPOINTS) %>%
        as.data.frame()
    stopifnot(!anyNA(sample_dataframe$timepoint_h), sum(sample_dataframe$condition == 'hPSC_0h') == 4, sum(sample_dataframe$condition == 'Xu_0h') == 3)
    rownames(sample_dataframe) <- sample_dataframe$sample

    # Get count matrix over the union of genes; a gene missing from one merge was filtered there for low counts, so it counts as 0
    count_matrix <- expression_dataframe %>%
        filter(sample %in% sample_dataframe$sample) %>%
        dplyr::select(gene_id, sample, counts) %>%
        pivot_wider(names_from=sample, values_from=counts, values_fill=0) %>%
        column_to_rownames('gene_id') %>%
        as.matrix()
    count_matrix <- round(count_matrix[, sample_dataframe$sample])

    # Fit
    dds <- DESeqDataSetFromMatrix(count_matrix, sample_dataframe, design=~ 0 + condition)
    dds <- dds[rowSums(counts(dds) >= STAGE_CONTRASTS_MIN_COUNTS) >= STAGE_CONTRASTS_MIN_SAMPLES, ]
    dds <- DESeq(dds, quiet=TRUE)

    # Get shrunken contrasts from numeric condition weights
    shrink_contrast <- function(weights) {
        contrast_vector <- setNames(rep(0, length(resultsNames(dds))), resultsNames(dds))
        contrast_vector[paste0('condition', names(weights))] <- weights
        lfcShrink(dds, contrast=contrast_vector, type='ashr', quiet=TRUE) %>%
            as.data.frame() %>%
            rownames_to_column('gene_id') %>%
            transmute(gene_id, lfc=log2FoldChange, padj)
    }
    contrast_dataframe <- lapply(STAGE_XU_TIMEPOINTS, function(t) {
        de_condition <- paste0('DE_', t, 'h')
        ne_condition <- paste0('NE_', t, 'h')
        bind_rows(shrink_contrast(setNames(c(1, -1), c(de_condition, 'hPSC_0h'))) %>% mutate(comparison='de'),
                  shrink_contrast(setNames(c(1, -1), c(ne_condition, 'Xu_0h'))) %>% mutate(comparison='ne'),
                  shrink_contrast(setNames(c(1, -1, -1, 1), c(de_condition, 'hPSC_0h', ne_condition, 'Xu_0h'))) %>% mutate(comparison='dn')) %>%
            mutate(timepoint_h=t)
    }) %>%
        bind_rows()

    # Get per-sample and mean TPM per series and timepoint (series hPSC at 0h for both baselines); a gene missing from one merge is at 0 TPM there
    sample_tpm_dataframe <- expression_dataframe %>%
        inner_join(sample_dataframe %>% dplyr::select(sample, baseline, timepoint_h), by='sample') %>%
        complete(gene_id, nesting(sample, series, timepoint_h, baseline), fill=list(tpm=0)) %>%
        transmute(gene_id, sample, series, timepoint_h, baseline, tpm)
    tpm_dataframe <- sample_tpm_dataframe %>%
        mutate(series=ifelse(baseline, 'hPSC', series)) %>%
        group_by(gene_id, series, timepoint_h) %>%
        summarize(mean_tpm=mean(tpm), .groups='drop')

    # Get per-gene table: annotation, Xu 0h baseline TPM and ES expression flag, Polycomb target flag in hPSCs
    xu_baseline_samples <- sample_dataframe$sample[sample_dataframe$condition == 'Xu_0h']
    polycomb_ids <- union(fread(histone_file)[histone_mark %in% STAGE_POLYCOMB_MARKS]$gene_id, fread(factor_file)[tf_gene_name %in% STAGE_POLYCOMB_FACTORS]$gene_id)
    gene_dataframe <- expression_dataframe %>%
        distinct(gene_id, gene=gene_name, gene_biotype) %>%
        distinct(gene_id, .keep_all=TRUE) %>%
        left_join(sample_tpm_dataframe %>%
                      filter(sample %in% xu_baseline_samples) %>%
                      group_by(gene_id) %>%
                      summarize(baseline_tpm=mean(tpm), es_ok=sum(tpm >= STAGE_ES_MIN_TPM) >= STAGE_ES_MIN_N, .groups='drop'),
                  by='gene_id') %>%
        mutate(baseline_tpm=coalesce(baseline_tpm, 0), es_ok=coalesce(es_ok, FALSE), polycomb=gene_id %in% polycomb_ids)

    # Flag genes induced at any timepoint (12-72h) of our full DE timecourse in the v18 stage contrasts (padj < 0.05, LFC > 1), for de_exclude=on
    de_induced_ids <- fread(v18_file) %>% filter(comparison == 'de', padj < STAGE_PADJ_V4, lfc > 1) %>% pull(gene_id) %>% unique()
    gene_dataframe <- gene_dataframe %>% mutate(de_induced_any=gene_id %in% de_induced_ids)

    # Write
    fwrite(contrast_dataframe %>% relocate(comparison, timepoint_h, gene_id), outfile, sep='\t')
    fwrite(tpm_dataframe, gsub('contrasts.tsv.gz', 'timepoint_tpm.tsv.gz', outfile), sep='\t')
    fwrite(gene_dataframe, gsub('contrasts.tsv.gz', 'genes.tsv.gz', outfile), sep='\t')
    fwrite(sample_tpm_dataframe, gsub('contrasts.tsv.gz', 'sample_tpm.tsv.gz', outfile), sep='\t')

}

#############################################
########## 13. Stage gene sets, version 8
#############################################
# Version 7 with five sets and three changes. Our NE gives one Neuroectoderm set (version 7's Late_neuroectoderm rule: NE-specific, induced,
# at 72h at least retention x peak); NE-specific transient genes (version 7's Early_neuroectoderm rule) were epithelial rather than neural in
# every version, so they are only labelled NE_transient in the candidates. Pluripotency and Shared_exit, whose score is a single capped term,
# keep genes scoring >= min_score_single instead of the lineage sets' min_score. With rep_check=on, a lineage gene must also be induced in at
# least STAGE_V8_REP_MIN_N replicates at its own-series peak: (TPM + 1) / (baseline mean + 1) >= 2^min_lfc
STAGE_V8_SET_LEVELS <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Neuroectoderm', 'Shared_exit')
STAGE_V8_REP_MIN_N  <- 2

get_stage_genesets_v8 <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(msigdbr))

    # Read
    params <- parse_stage_params(additional_params)
    stage <- read_stage_contrasts(infiles)
    sample_tpm_dataframe <- fread(infiles[grepl('stage_contrasts-sample_tpm', infiles)])
    neural_genes <- msigdbr(species='Homo sapiens', collection='C5', subcollection='GO:BP') %>%
        filter(gs_name %in% STAGE_NEURAL_TERMS) %>%
        pull(gene_symbol) %>%
        unique()

    # Get own-series peak TPM
    peak_tpm_dataframe <- stage$tpm %>%
        filter(series != 'hPSC') %>%
        group_by(gene_id, series) %>%
        summarize(peak_tpm=max(mean_tpm), .groups='drop') %>%
        pivot_wider(id_cols=gene_id, names_from=series, values_from=peak_tpm, names_glue='{tolower(series)}_peak_tpm', values_fill=0)

    # Get statistics, then the number of replicates induced at each series' own peak timepoint
    statistics_dataframe <- get_stage_gene_statistics(stage$contrasts, params$min_lfc)
    replicate_dataframe <- statistics_dataframe %>%
        dplyr::select(gene_id, DE=de_peak_h, NE=ne_peak_h) %>%
        pivot_longer(-gene_id, names_to='series', values_to='timepoint_h') %>%
        inner_join(sample_tpm_dataframe %>% filter(!baseline), by=c('gene_id', 'series', 'timepoint_h')) %>%
        inner_join(stage$genes %>% dplyr::select(gene_id, baseline_tpm), by='gene_id') %>%
        group_by(gene_id, series) %>%
        summarize(nr_reps=sum((tpm + 1) / (baseline_tpm + 1) >= 2^params$min_lfc), .groups='drop') %>%
        pivot_wider(id_cols=gene_id, names_from=series, values_from=nr_reps, names_glue='{tolower(series)}_nr_reps', values_fill=0)

    # Apply the rules
    log2_retention <- log2(params$retention)
    cap <- function(x) pmin(x, params$cap)
    rep_ok <- function(nr_reps) params$rep_check == 'off' | coalesce(nr_reps >= STAGE_V8_REP_MIN_N, FALSE)
    candidate_dataframe <- statistics_dataframe %>%
        left_join(peak_tpm_dataframe, by='gene_id') %>%
        left_join(replicate_dataframe, by='gene_id') %>%
        left_join(stage$genes, by='gene_id') %>%
        mutate(
            neural    = gene %in% neural_genes,
            gene_ok   = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding' & (params$es_filter == 'off' | es_ok),
            de_ok     = de_induced & rep_ok(de_nr_reps) & coalesce(de_peak_tpm >= params$min_peak_tpm, FALSE) &
                        coalesce(de_spec >= params$min_spec & de_spec_padj < STAGE_PADJ_V4, FALSE),
            ne_ok     = ne_induced & rep_ok(ne_nr_reps) & coalesce(ne_peak_tpm >= params$min_peak_tpm, FALSE) &
                        coalesce(ne_spec >= params$min_spec & ne_spec_padj < STAGE_PADJ_V4, FALSE),
            de_kept   = de_end >= de_peak + log2_retention,
            ne_kept   = ne_end >= ne_peak + log2_retention,
            de_set    = case_when(
                de_ok & de_onset <= params$early_onset_h & de_peak_h <= params$early_peak_h & !de_kept ~ 'Mesendoderm',
                de_ok & de_onset <= params$late_onset_h & de_kept                                      ~ 'Definitive_endoderm'
            ),
            ne_set    = case_when(
                ne_ok & ne_onset <= params$early_onset_h & ne_peak_h <= params$early_peak_h & !ne_kept ~ 'NE_transient',
                ne_ok & ne_onset <= params$late_onset_h & ne_kept                                      ~ 'Neuroectoderm'
            ),
            shared_ok = de_induced & ne_induced & coalesce(de_peak_tpm >= params$min_peak_tpm & ne_peak_tpm >= params$min_peak_tpm, FALSE) &
                        abs(de_peak - ne_peak) < 1 & coalesce(abs(de_spec) < params$min_spec & abs(ne_spec) < params$min_spec, FALSE),
            pluri_ok  = !de_induced & !ne_induced & de_down_end & ne_down_end & baseline_tpm >= params$min_peak_tpm,
            set_name  = case_when(
                !gene_ok                                              ~ 'none',
                !is.na(de_set) & (is.na(ne_set) | de_spec >= ne_spec) ~ de_set,
                !is.na(ne_set)                                        ~ ne_set,
                shared_ok                                             ~ 'Shared_exit',
                pluri_ok                                              ~ 'Pluripotency',
                TRUE                                                  ~ 'none'
            ),
            score     = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')  ~ cap(de_peak) + cap(de_spec),
                set_name %in% c('Neuroectoderm', 'NE_transient')       ~ cap(ne_peak) + cap(ne_spec),
                set_name == 'Shared_exit'                              ~ cap(pmin(de_peak, ne_peak)),
                set_name == 'Pluripotency'                             ~ cap(-pmax(de_end, ne_end))
            )
        )

    # Write, with one threshold per set
    min_score <- setNames(ifelse(STAGE_V8_SET_LEVELS %in% c('Pluripotency', 'Shared_exit'), params$min_score_single, params$min_score), STAGE_V8_SET_LEVELS)
    write_stage_outputs(candidate_dataframe, params$max_size, outfile, min_score=min_score, min_size=params$min_size)

}

#############################################
########## 14. Stage gene sets, versions 9 and 10
#############################################
# Version 8 with two data-side fixes and an optional annotation filter. Pluripotency is scored by the mean of the DE and NE 72h losses (each
# capped) instead of the smaller one, so core factors lost strongly in DE and moderately in NE (POU5F1, ZFP42) are kept. Genes named like
# pseudogenes (see is_pseudogene_name, e.g. NANOGP8) are dropped, as they share reads with their parent gene. With exclusion=hallmark
# (version 10), genes in a few MSigDB Hallmark generic-response sets or metallothioneins are dropped too; with exclusion=none (version 9) they
# are only flagged in the candidates (hallmark column)
STAGE_V9_HALLMARK_SETS <- c('HALLMARK_UNFOLDED_PROTEIN_RESPONSE', 'HALLMARK_TNFA_SIGNALING_VIA_NFKB', 'HALLMARK_MTORC1_SIGNALING',
                            'HALLMARK_MYC_TARGETS_V1', 'HALLMARK_MYC_TARGETS_V2', 'HALLMARK_OXIDATIVE_PHOSPHORYLATION')

# Hallmark lists per exclusion setting: narrow = stress and immediate-early responses only; hallmark = the default list above; broad = the
# default list plus hypoxia, p53, apoptosis, proliferation and interferon responses. exclusion=none flags genes with the default list
STAGE_V9_EXCLUSIONS <- list(
    narrow   = c('HALLMARK_UNFOLDED_PROTEIN_RESPONSE', 'HALLMARK_TNFA_SIGNALING_VIA_NFKB'),
    hallmark = STAGE_V9_HALLMARK_SETS,
    broad    = c(STAGE_V9_HALLMARK_SETS, 'HALLMARK_HYPOXIA', 'HALLMARK_P53_PATHWAY', 'HALLMARK_APOPTOSIS', 'HALLMARK_E2F_TARGETS',
                 'HALLMARK_G2M_CHECKPOINT', 'HALLMARK_INTERFERON_ALPHA_RESPONSE', 'HALLMARK_INTERFERON_GAMMA_RESPONSE')
)
STAGE_V9_METALLOTHIONEIN_PATTERN <- '^MT1[A-Z]*$|^MT2A$'

# Optional Pluripotency-only settings (version 15; defaults reproduce versions 9-14): pluri_score mean (mean of the DE and NE 72h losses) or de
# (the DE loss, NE still significantly down >= 2^min_lfc-fold); pluri_exclusion prolif also drops proliferation genes (Hallmark E2F targets and
# G2M checkpoint), which fall on exit as cells divide more slowly; pluri_min_tpm the hESC baseline floor (default min_peak_tpm)
STAGE_V9_PROLIF_SETS <- c('HALLMARK_E2F_TARGETS', 'HALLMARK_G2M_CHECKPOINT')

# Pseudogene-named genes: <parent>P<digits> where the parent is another gene symbol that ends in a digit or has at least five characters
# (NANOGP8, HMGB1P1, AK4P3), which leaves real genes like LTBP1, SSBP1 or ZFP42 alone
is_pseudogene_name <- function(genes, all_genes) {
    parent <- sub('^(.+)P\\d+$', '\\1', genes)
    !is.na(genes) & grepl('^.+P\\d+$', genes) & parent %in% all_genes & (grepl('\\d$', parent) | nchar(parent) >= 5)
}

get_stage_genesets_v9 <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(msigdbr))

    # Read
    params <- parse_stage_params(additional_params)
    params <- modifyList(list(pluri_score='mean', pluri_exclusion='none', pluri_min_tpm=params$min_peak_tpm, tie_break='none', de_exclude='off'), params)
    stage <- read_stage_contrasts(infiles)
    # de_exclude=on (Xu run only): NE genes must not be induced at any timepoint of our full DE timecourse (de_induced_any, from get_stage_contrasts_xu)
    if (!'de_induced_any' %in% colnames(stage$genes)) stage$genes$de_induced_any <- NA
    sample_tpm_dataframe <- fread(infiles[grepl('stage_contrasts-sample_tpm', infiles)])
    neural_genes <- msigdbr(species='Homo sapiens', collection='C5', subcollection='GO:BP') %>%
        filter(gs_name %in% STAGE_NEURAL_TERMS) %>%
        pull(gene_symbol) %>%
        unique()
    hallmark_dataframe <- msigdbr(species='Homo sapiens', collection='H') %>%
        filter(gs_name %in% STAGE_V9_EXCLUSIONS[[ifelse(params$exclusion == 'none', 'hallmark', params$exclusion)]]) %>%
        group_by(gene=gene_symbol) %>%
        summarize(hallmark=paste(sort(unique(sub('HALLMARK_', '', gs_name))), collapse=','), .groups='drop')
    prolif_genes <- msigdbr(species='Homo sapiens', collection='H') %>%
        filter(gs_name %in% STAGE_V9_PROLIF_SETS) %>%
        pull(gene_symbol) %>%
        unique()

    # Get own-series peak TPM
    peak_tpm_dataframe <- stage$tpm %>%
        filter(series != 'hPSC') %>%
        group_by(gene_id, series) %>%
        summarize(peak_tpm=max(mean_tpm), .groups='drop') %>%
        pivot_wider(id_cols=gene_id, names_from=series, values_from=peak_tpm, names_glue='{tolower(series)}_peak_tpm', values_fill=0)

    # Get statistics, then the number of replicates induced at each series' own peak timepoint
    statistics_dataframe <- get_stage_gene_statistics(stage$contrasts, params$min_lfc)
    replicate_dataframe <- statistics_dataframe %>%
        dplyr::select(gene_id, DE=de_peak_h, NE=ne_peak_h) %>%
        pivot_longer(-gene_id, names_to='series', values_to='timepoint_h') %>%
        inner_join(sample_tpm_dataframe %>% filter(!baseline), by=c('gene_id', 'series', 'timepoint_h')) %>%
        inner_join(stage$genes %>% dplyr::select(gene_id, baseline_tpm), by='gene_id') %>%
        group_by(gene_id, series) %>%
        summarize(nr_reps=sum((tpm + 1) / (baseline_tpm + 1) >= 2^params$min_lfc), .groups='drop') %>%
        pivot_wider(id_cols=gene_id, names_from=series, values_from=nr_reps, names_glue='{tolower(series)}_nr_reps', values_fill=0)

    # Apply the rules
    log2_retention <- log2(params$retention)
    cap <- function(x) pmin(x, params$cap)
    rep_ok <- function(nr_reps) params$rep_check == 'off' | coalesce(nr_reps >= STAGE_V8_REP_MIN_N, FALSE)
    candidate_dataframe <- statistics_dataframe %>%
        left_join(peak_tpm_dataframe, by='gene_id') %>%
        left_join(replicate_dataframe, by='gene_id') %>%
        left_join(stage$genes, by='gene_id') %>%
        left_join(hallmark_dataframe, by='gene') %>%
        mutate(
            neural     = gene %in% neural_genes,
            hallmark   = ifelse(grepl(STAGE_V9_METALLOTHIONEIN_PATTERN, gene), 'METALLOTHIONEIN', hallmark),
            pseudogene = is_pseudogene_name(gene, stage$genes$gene),
            gene_ok    = !is.na(gene) & gene != '' & gene_biotype %in% 'protein_coding' & (params$es_filter == 'off' | es_ok) & !pseudogene &
                         (params$exclusion == 'none' | is.na(hallmark)),
            de_ok     = de_induced & rep_ok(de_nr_reps) & coalesce(de_peak_tpm >= params$min_peak_tpm, FALSE) &
                        coalesce(de_spec >= params$min_spec & de_spec_padj < STAGE_PADJ_V4, FALSE),
            ne_ok     = ne_induced & rep_ok(ne_nr_reps) & coalesce(ne_peak_tpm >= params$min_peak_tpm, FALSE) &
                        coalesce(ne_spec >= params$min_spec & ne_spec_padj < STAGE_PADJ_V4, FALSE) &
                        (params$de_exclude == 'off' | !coalesce(de_induced_any, FALSE)),
            de_kept   = de_end >= de_peak + log2_retention,
            ne_kept   = ne_end >= ne_peak + log2_retention,
            de_set    = case_when(
                de_ok & de_onset <= params$early_onset_h & de_peak_h <= params$early_peak_h & !de_kept ~ 'Mesendoderm',
                de_ok & de_onset <= params$late_onset_h & de_kept                                      ~ 'Definitive_endoderm'
            ),
            ne_set    = case_when(
                ne_ok & ne_onset <= params$early_onset_h & ne_peak_h <= params$early_peak_h & !ne_kept ~ 'NE_transient',
                ne_ok & ne_onset <= params$late_onset_h & ne_kept                                      ~ 'Neuroectoderm'
            ),
            shared_ok = de_induced & ne_induced & coalesce(de_peak_tpm >= params$min_peak_tpm & ne_peak_tpm >= params$min_peak_tpm, FALSE) &
                        abs(de_peak - ne_peak) < 1 & coalesce(abs(de_spec) < params$min_spec & abs(ne_spec) < params$min_spec, FALSE),
            prolif    = gene %in% prolif_genes,
            pluri_ok  = !de_induced & !ne_induced & de_down_end & ne_down_end & baseline_tpm >= params$pluri_min_tpm &
                        (params$pluri_exclusion == 'none' | !prolif),
            set_name  = case_when(
                !gene_ok                                              ~ 'none',
                !is.na(de_set) & (is.na(ne_set) | de_spec >= ne_spec) ~ de_set,
                !is.na(ne_set)                                        ~ ne_set,
                shared_ok                                             ~ 'Shared_exit',
                pluri_ok                                              ~ 'Pluripotency',
                TRUE                                                  ~ 'none'
            ),
            score     = case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')  ~ cap(de_peak) + cap(de_spec),
                set_name %in% c('Neuroectoderm', 'NE_transient')       ~ cap(ne_peak) + cap(ne_spec),
                set_name == 'Shared_exit'                              ~ cap(pmin(de_peak, ne_peak)),
                set_name == 'Pluripotency' & params$pluri_score == 'mean' ~ (cap(-de_end) + cap(-ne_end)) / 2,
                set_name == 'Pluripotency' & params$pluri_score == 'de'   ~ cap(-de_end)
            )
        )

    # With tie_break=uncapped (version 18), genes tied on the capped score are ranked by the same score without the cap
    if (params$tie_break == 'uncapped') {
        candidate_dataframe <- candidate_dataframe %>%
            mutate(tie_score=case_when(
                set_name %in% c('Mesendoderm', 'Definitive_endoderm')     ~ de_peak + de_spec,
                set_name %in% c('Neuroectoderm', 'NE_transient')          ~ ne_peak + ne_spec,
                set_name == 'Shared_exit'                                 ~ pmin(de_peak, ne_peak),
                set_name == 'Pluripotency' & params$pluri_score == 'mean' ~ (-de_end - ne_end) / 2,
                set_name == 'Pluripotency' & params$pluri_score == 'de'   ~ -de_end
            ))
    }

    # Write, with one threshold per set
    min_score <- setNames(ifelse(STAGE_V8_SET_LEVELS %in% c('Pluripotency', 'Shared_exit'), params$min_score_single, params$min_score), STAGE_V8_SET_LEVELS)
    write_stage_outputs(candidate_dataframe, params$max_size, outfile, min_score=min_score, min_size=params$min_size)

}

#############################################
########## 15. Consensus stage gene sets
#############################################
# Genes of the default run that are also selected in at least min_fraction of the voting parameter variants (the infiles other than the default
# run), per set, counting only the variants that change that set (a variant leaving a set identical carries no information about it; a set
# no variant changes is kept whole); ranked by the default score. Written with write_stage_outputs from the default candidates (genes outside the consensus
# relabelled none, no size cap), so the outputs and nulls match every other run

get_stage_consensus <- function(infiles, outfile, additional_params) {

    # Read
    params <- parse_stage_params(additional_params)
    default_genesets_file <- infiles[grepl('/default/.*-gene_sets.tsv$', infiles)]
    variant_files <- setdiff(infiles[grepl('-gene_sets.tsv$', infiles)], default_genesets_file)
    candidate_dataframe <- fread(gsub('gene_sets.tsv', 'candidates.tsv.gz', default_genesets_file))
    default_dataframe <- fread(default_genesets_file)

    # Get, per set, the variants that change it, and the fraction of those selecting each default gene
    variant_dataframe <- lapply(variant_files, function(infile) fread(infile) %>% dplyr::select(set_name, gene) %>% mutate(variant=infile)) %>% bind_rows()
    default_key <- default_dataframe %>% group_by(set_name) %>% summarize(key=paste(sort(gene), collapse=','), .groups='drop')
    informative_dataframe <- variant_dataframe %>%
        group_by(variant, set_name) %>%
        summarize(key=paste(sort(gene), collapse=','), .groups='drop') %>%
        left_join(default_key %>% dplyr::rename(default_key=key), by='set_name') %>%
        filter(key != coalesce(default_key, '')) %>%
        dplyr::select(variant, set_name)
    vote_dataframe <- informative_dataframe %>%
        left_join(variant_dataframe, by=c('variant', 'set_name')) %>%
        group_by(set_name) %>%
        mutate(nr_informative=n_distinct(variant)) %>%
        group_by(set_name, gene, nr_informative) %>%
        summarize(nr_variants=n_distinct(variant), .groups='drop') %>%
        mutate(fraction=nr_variants / nr_informative)
    consensus_dataframe <- default_dataframe %>%
        left_join(vote_dataframe %>% dplyr::select(set_name, gene, fraction), by=c('set_name', 'gene')) %>%
        mutate(fraction=ifelse(set_name %in% informative_dataframe$set_name, coalesce(fraction, 0), 1)) %>%
        filter(fraction >= params$min_fraction)
    message(glue('{nrow(consensus_dataframe)} of {nrow(default_dataframe)} default genes kept across {length(variant_files)} variants'))
    print(informative_dataframe %>% dplyr::count(set_name, name='nr_informative_variants'))

    # Relabel genes outside the consensus and write
    candidate_dataframe <- candidate_dataframe %>%
        mutate(set_name=ifelse(set_name %in% STAGE_SET_LEVELS & !paste(set_name, gene) %in% paste(consensus_dataframe$set_name, consensus_dataframe$gene), 'none', set_name))
    min_score <- setNames(rep(-1e9, length(STAGE_SET_LEVELS)), STAGE_SET_LEVELS)
    write_stage_outputs(candidate_dataframe, 1e6, outfile, min_score=min_score, min_size=0)

}

#############################################
########## 16. Stage gene set grid summaries
#############################################
# Per parameter combination and set: candidates, genes, score at the last rank, Jaccard with the version's default run, and the marker genes it
# contains. With additional_params 'cross_version', the infiles are each version's default gene sets and the Jaccard is between versions
STAGE_MARKERS <- list(
    Pluripotency        = c('POU5F1', 'NANOG', 'PRDM14', 'ZFP42', 'DPPA4', 'LIN28A', 'SOX2'),
    Mesendoderm         = c('TBXT', 'MIXL1', 'EOMES', 'MESP1', 'GSC', 'WNT3', 'NODAL', 'FGF8'),
    Definitive_endoderm = c('SOX17', 'FOXA2', 'CXCR4', 'GATA6', 'GATA4', 'CER1', 'HHEX', 'LEFTY1', 'PRDM1'),
    Early_neuroectoderm = c('NES', 'BMP4', 'FEZF1', 'SOX3', 'HES3', 'ZIC3', 'GBX2', 'TDGF1'),
    Late_neuroectoderm  = c('SOX1', 'OTX2', 'SIX3', 'LHX5', 'ZIC1', 'ZIC2', 'HESX1', 'PAX6', 'PAX3', 'POU3F1', 'GLI3'),
    Neuroectoderm       = c('SOX1', 'OTX2', 'SIX3', 'LHX5', 'ZIC1', 'ZIC2', 'HESX1', 'PAX6', 'PAX3', 'POU3F1', 'GLI3'),
    Shared_exit         = character(0)
)

summarize_stage_grid <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(purrr))

    # Read every run's gene sets and summary
    run_name <- function(infile) {
        if (additional_params[1] != 'cross_version') return(basename(dirname(infile)))
        paste0(sub('-gene_sets.tsv', '', basename(infile)), ifelse(basename(dirname(infile)) == 'default', '', paste0('_', basename(dirname(infile)))))
    }
    geneset_dataframe <- lapply(infiles, function(infile) fread(infile) %>% mutate(run=run_name(infile))) %>% bind_rows()
    summary_dataframe <- lapply(infiles, function(infile) fread(gsub('gene_sets.tsv', 'summary.txt', infile)) %>% mutate(run=run_name(infile))) %>% bind_rows()

    # Jaccard between each pair of runs (cross-version) or with the default run; across versions, version 8's Neuroectoderm is compared with
    # the Late_neuroectoderm of versions 4-7
    jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))
    set_key <- function(x) if (additional_params[1] == 'cross_version') sub('^Late_neuroectoderm$', 'Neuroectoderm', x) else x
    reference_runs <- if (additional_params[1] == 'cross_version') unique(geneset_dataframe$run) else 'default'
    jaccard_dataframe <- geneset_dataframe %>%
        group_by(run, set_name) %>%
        summarize(genes=list(gene), .groups='drop') %>%
        mutate(set_key=set_key(set_name)) %>%
        { inner_join(., filter(., run %in% reference_runs) %>% dplyr::select(reference=run, set_key, reference_genes=genes), by='set_key', relationship='many-to-many') } %>%
        filter(run != reference | additional_params[1] != 'cross_version') %>%
        mutate(jaccard=round(map2_dbl(genes, reference_genes, jaccard), 3),
               markers=map2_chr(genes, set_name, ~ paste(intersect(STAGE_MARKERS[[.y]], .x), collapse=',')),
               nr_markers=map2_int(genes, set_name, ~ length(intersect(STAGE_MARKERS[[.y]], .x)))) %>%
        dplyr::select(run, reference, set_name, set_key, jaccard, nr_markers, markers)

    # Jaccard of the full candidate pools, between the same pairs of runs
    pool_dataframe <- lapply(infiles, function(infile) {
        fread(gsub('gene_sets.tsv', 'candidates.tsv.gz', infile), select=c('gene', 'set_name')) %>%
            filter(set_name %in% STAGE_SET_LEVELS) %>%
            mutate(run=run_name(infile))
    }) %>%
        bind_rows() %>%
        group_by(run, set_name) %>%
        summarize(pool=list(unique(gene)), .groups='drop') %>%
        mutate(set_key=set_key(set_name))
    jaccard_dataframe <- jaccard_dataframe %>%
        left_join(pool_dataframe %>% dplyr::select(run, set_name, pool), by=c('run', 'set_name')) %>%
        left_join(pool_dataframe %>% dplyr::select(reference=run, set_key, reference_pool=pool), by=c('reference', 'set_key')) %>%
        mutate(candidate_jaccard=round(map2_dbl(pool, reference_pool, ~ if (is.null(.x) | is.null(.y)) NA_real_ else jaccard(.x, .y)), 3)) %>%
        dplyr::select(-pool, -reference_pool, -set_key) %>%
        relocate(candidate_jaccard, .after=jaccard)

    # Write
    result_dataframe <- summary_dataframe %>%
        left_join(jaccard_dataframe, by=c('run', 'set_name')) %>%
        relocate(run, set_name) %>%
        arrange(run, factor(set_name, levels=STAGE_SET_LEVELS))
    fwrite(result_dataframe, outfile, sep='\t')

}

#######################################################
#######################################################
########## S2. GSEA
#######################################################
#######################################################

#############################################
########## 1. Format gene sets
#############################################

format_genesets <- function(infile, outfile, additional_params=NULL) {

    # Read; an optional set_name pattern keeps only matching sets (the Xu v18-style run keeps only its Neuroectoderm set and nulls)
    geneset_dataframe <- fread(infile)
    if (length(additional_params) > 0) geneset_dataframe <- geneset_dataframe %>% filter(grepl(additional_params[1], set_name))

    # Format
    # mfuzz files are already in gene_name/gene_set format
    # Lineage files are long tables, where each size N of a set becomes its own set
    if ('gene_set' %in% colnames(geneset_dataframe)) {
        result_dataframe <- geneset_dataframe %>% select(gene_name, gene_set)
    } else {
        result_dataframe <- geneset_dataframe %>% transmute(gene_name=gene, gene_set=glue('{set_name}-N{N}'))
    }

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 2. Run GSEA
#############################################
# Copied from run_gsea in perturbseq-regression.R, with gene symbols upper-cased on both sides so ARCHS4's upper-cased symbols match
# Genes a signature did not test (NA, in ARCHS4) are dropped from its ranking by sort()

run_gsea <- function(infiles, outfile) {

    # Library
    require(fgsea)

    # Read coefficients
    coefficient_matrix <- qs::qread(infiles[1])
    rownames(coefficient_matrix) <- toupper(rownames(coefficient_matrix))

    # Read gene set
    geneset_dataframe <- fread(infiles[2])
    genesets <- split(toupper(geneset_dataframe$gene_name), geneset_dataframe$gene_set)

    # Run fgsea
    # Seeded per signature, so each signature's results are reproducible regardless of the matrix's column order
    gsea_results <- apply(coefficient_matrix, 2, function(x) {
        set.seed(SEED)
        fgsea(pathways = genesets, stats = sort(x, decreasing=FALSE), minSize  = 9, maxSize  = 5000, eps=0)#, nPermSimple = 100000)
    }, simplify=FALSE)

    # Get dataframe
    result_dataframe <- lapply(names(gsea_results), function(x) {
        gsea_results[[x]] %>% mutate(gRNA_id=x) %>% select(-leadingEdge)
    }) %>% bind_rows %>% arrange(pval)

    # Write
    fwrite(result_dataframe, file=outfile, sep='\t')

    # Print warnings
    warnings()

}

#######################################################
#######################################################
########## S3. Gene set scores
#######################################################
#######################################################

#############################################
########## 1. ARCHS4 signatures
#############################################

get_archs4_signatures <- function(infiles, outfile) {

    # Split infiles
    comparison_file <- infiles[grepl('primed_lof_comparisons', infiles)]
    deseq_files     <- infiles[grepl('-deseq2.tsv', infiles)]

    # Filter to the listed comparisons (archs4-census export: one row per comparison)
    comparison_ids <- fread(comparison_file, select='comparison_id')$comparison_id
    deseq_files    <- deseq_files[gsub('.*/archs4-(.*)-deseq2.tsv', '\\1', deseq_files) %in% comparison_ids]

    # Read shrunken log2 fold changes, keeping the most significant row of each symbol
    signature_dataframe <- lapply(deseq_files, function(x) {
        fread(x, select=c('gene_name', 'lfcShrunk', 'pvalue')) %>%
            filter(!is.na(gene_name) & gene_name != '' & !is.na(lfcShrunk)) %>%
            arrange(pvalue) %>%
            distinct(gene_name, .keep_all=TRUE) %>%
            transmute(gene_name, comparison_id=gsub('.*/archs4-(.*)-deseq2.tsv', '\\1', x), lfcShrunk)
    }) %>% bind_rows

    # Cast to a genes x comparisons matrix; genes a comparison did not test are NA
    signature_matrix <- signature_dataframe %>%
        pivot_wider(names_from=comparison_id, values_from=lfcShrunk) %>%
        column_to_rownames('gene_name') %>%
        as.matrix()

    # Write
    qs::qsave(signature_matrix, outfile)

}

#############################################
########## 2. SOX4/SOX11 knockout signatures
#############################################
# Same rules as get_archs4_signatures, on the bulk-rnaseq DESeq2 tables of one stage (log2FoldChange is ashr-shrunken there);
# columns are named after the knockout condition (Ctrl_ES-vs-SOX4_KO_ES.tsv -> SOX4_KO_ES)

get_sox_ko_signatures <- function(infiles, outfile) {

    # Read shrunken log2 fold changes, keeping the most significant row of each symbol
    signature_dataframe <- lapply(infiles, function(x) {
        fread(x, select=c('gene_name', 'log2FoldChange', 'pvalue')) %>%
            filter(!is.na(gene_name) & gene_name != '' & !is.na(log2FoldChange)) %>%
            arrange(pvalue) %>%
            distinct(gene_name, .keep_all=TRUE) %>%
            transmute(gene_name, comparison_id=gsub('.*-vs-(.*).tsv', '\\1', basename(x)), log2FoldChange)
    }) %>% bind_rows

    # Cast to a genes x contrasts matrix
    signature_matrix <- signature_dataframe %>%
        pivot_wider(names_from=comparison_id, values_from=log2FoldChange) %>%
        column_to_rownames('gene_name') %>%
        as.matrix()

    # Write
    qs::qsave(signature_matrix, outfile)

}

#############################################
########## 3. Rank-biserial correlation
#############################################
# Wilcoxon rank-sum of each set's scores against all other genes, per signature (positive = set genes have higher scores)
# U comes from rank sums over one ranking per signature, with the tie-corrected normal approximation and continuity correction of wilcox.test(exact=FALSE)
# Genes missing from a signature (NA, in ARCHS4) are left out of its ranking; set genes are matched case-insensitively, since ARCHS4 symbols are upper-cased
# Same size filter as run_gsea, applied per signature; padj is corrected across sets within each signature, as in fgsea

run_rank_biserial <- function(infiles, outfile) {

    # Read coefficients
    coefficient_matrix <- qs::qread(infiles[1])

    # Read gene set
    geneset_dataframe <- fread(infiles[2])
    genesets <- split(geneset_dataframe$gene_name, geneset_dataframe$gene_set)

    # Rank genes within each signature
    rank_matrix <- apply(coefficient_matrix, 2, rank, na.last='keep')
    nr_genes    <- colSums(!is.na(rank_matrix))

    # Tie correction of the rank-sum variance, per signature
    tie_term <- sapply(seq_len(ncol(rank_matrix)), function(i) {
        tie_sizes <- table(rank_matrix[, i])
        sum(tie_sizes^3 - tie_sizes) / (nr_genes[i] * (nr_genes[i] - 1))
    })

    # Match gene sets to genes in the coefficients
    genesets <- lapply(genesets, function(x) rownames(rank_matrix)[toupper(rownames(rank_matrix)) %in% toupper(x)])

    # Get scores
    result_dataframe <- lapply(names(genesets), function(x) {
        set_matrix <- rank_matrix[genesets[[x]], , drop=FALSE]
        set_size   <- colSums(!is.na(set_matrix))
        nr_others  <- nr_genes - set_size
        rank_sum   <- colSums(set_matrix, na.rm=TRUE)
        u          <- rank_sum - set_size * (set_size + 1) / 2
        z          <- u - set_size * nr_others / 2
        sigma      <- sqrt(set_size * nr_others / 12 * ((nr_genes + 1) - tie_term))
        data.table(
            pathway = x,
            size    = set_size,
            rb      = 2 * u / (set_size * nr_others) - 1,
            pval    = 2 * pnorm(-abs((z - sign(z) * 0.5) / sigma)),
            gRNA_id = colnames(rank_matrix)
        )
    }) %>% bind_rows %>% filter(size >= 9 & size <= 5000) %>% group_by(gRNA_id) %>% mutate(padj=p.adjust(pval, method='BH')) %>% ungroup %>% relocate(padj, .after=pval) %>% arrange(pval)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}


#######################################################
#######################################################
########## S4. Plots
#######################################################
#######################################################

#############################################
########## 1. Forest plots
#############################################
# Median rank-biserial across signatures with a bootstrap 95% CI (resampling signatures), and % of signatures with rank-biserial > 0 with a Wilson 95% CI
# Signatures are perturb-seq guides (active or all) or ARCHS4 comparisons; additional_params are the reference methods, shown first in every figure

plot_forest <- function(infiles, outfile, additional_params) {

    # Library
    library(ggplot2)
    library(patchwork)

    # Read
    rb_dataframe <- lapply(infiles, function(x) {
        fread(x) %>% mutate(method=basename(dirname(x)), geneset_file=gsub('.*/[^/]*-rank_biserial-(.*)-[^-]*.tsv', '\\1', x), guide_universe=gsub('.*-([^-]*).tsv', '\\1', x))
    }) %>% bind_rows

    # Collapse matched null sets into one row per stage set (Null_<set>_001), or one row overall (Null_001): the mean rank-biserial of the null sets per signature
    null_dataframe <- rb_dataframe %>%
        filter(grepl('^Null_', pathway)) %>%
        mutate(pathway=ifelse(grepl('^Null_[0-9]+', pathway), 'Matched null (mean over null sets)', paste(sub('^Null_(.*)_[0-9]+-N[0-9]+$', '\\1', pathway), 'matched null'))) %>%
        group_by(method, geneset_file, guide_universe, gRNA_id, pathway) %>%
        summarize(rb=mean(rb), .groups='drop')
    if (nrow(null_dataframe) > 0) {
        rb_dataframe <- rb_dataframe %>%
            filter(!grepl('^Null_', pathway)) %>%
            bind_rows(null_dataframe)
    }

    # Group
    # Reference sets are grouped together; lineage sets are grouped by set, with one row per size N; other sets are grouped by gene set file
    rb_dataframe <- rb_dataframe %>% mutate(group=case_when(method %in% additional_params ~ 'Reference', grepl('^Matched null', pathway) ~ 'Matched null', grepl(' matched null$', pathway) ~ sub(' matched null$', '', pathway), grepl('-N[0-9]+$', pathway) ~ gsub('-N[0-9]+$', '', pathway), TRUE ~ geneset_file))

    # Wilson score interval
    wilson_ci <- function(x, n, z=qnorm(0.975)) {
        p <- x / n
        center <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
        margin <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
        c(center - margin, center + margin)
    }

    # Summarize
    set.seed(SEED)
    summary_dataframe <- rb_dataframe %>%
        group_by(guide_universe, group, pathway) %>%
        summarize(nr_signatures=n(), median_rb=median(rb), boot_medians=list(replicate(5000, median(sample(rb, replace=TRUE)))), nr_up=sum(rb > 0), .groups='drop') %>%
        rowwise() %>%
        mutate(ci_lo=quantile(boot_medians, 0.025), ci_hi=quantile(boot_medians, 0.975),
               pct_up=100 * nr_up / nr_signatures, pct_lo=100 * wilson_ci(nr_up, nr_signatures)[1], pct_hi=100 * wilson_ci(nr_up, nr_signatures)[2]) %>%
        ungroup() %>%
        select(-boot_medians)

    # Order rows by group, with the reference group first, stage sets in developmental order and the matched null last, then by set size N
    stage_levels <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Early_neuroectoderm', 'Neural_progenitor', 'Shared')
    order_dataframe <- summary_dataframe %>%
        distinct(group, pathway) %>%
        mutate(nr_size=suppressWarnings(as.numeric(gsub('.*-N([0-9]+)$', '\\1', pathway)))) %>%
        arrange(group != 'Reference', group == 'Matched null', match(group, stage_levels), group, nr_size, pathway)
    pathway_levels <- order_dataframe$pathway
    group_levels   <- unique(order_dataframe$group)

    # Label signature sources with their number of signatures
    source_labels <- c(active_guides='Perturb-seq, active guides', all_guides='Perturb-seq, all guides', primed_lof='ARCHS4, primed loss-of-function')
    source_units  <- c(active_guides='gRNAs', all_guides='gRNAs', primed_lof='comparisons')
    universe_dataframe <- summary_dataframe %>%
        group_by(guide_universe) %>%
        summarize(universe_label=glue('{source_labels[guide_universe[1]]}\n(n={max(nr_signatures)} {source_units[guide_universe[1]]})'), .groups='drop') %>%
        arrange(match(guide_universe, names(source_labels)))
    summary_dataframe <- summary_dataframe %>%
        inner_join(universe_dataframe, by='guide_universe') %>%
        mutate(pathway=factor(pathway, levels=rev(pathway_levels)), group=factor(group, levels=group_levels), universe_label=factor(universe_label, levels=universe_dataframe$universe_label))

    # Plot one panel
    plot_panel <- function(x, lo, hi, xintercept, xlab) {
        ggplot(summary_dataframe, aes(x={{ x }}, y=pathway, color=group)) +
            geom_vline(xintercept=xintercept, color='#898781', linewidth=0.4, linetype='dashed') +
            geom_errorbar(aes(xmin={{ lo }}, xmax={{ hi }}), width=0.25, linewidth=0.8, orientation='y') +
            geom_point(size=2.5) +
            facet_grid(group ~ universe_label, scales='free', space='free_y') +
            labs(x=xlab, y=NULL) +
            theme_classic(base_size=12) +
            theme(legend.position='none', strip.background=element_blank(), strip.text.x=element_text(face='bold'), strip.text.y=element_text(angle=0, hjust=0, face='bold'))
    }

    # Combine
    method <- gsub('-forest_plot.pdf', '', basename(outfile))
    forest_plot <- (plot_panel(median_rb, ci_lo, ci_hi, 0, 'Median rank-biserial (bootstrap 95% CI)') + theme(strip.text.y=element_blank())) +
        (plot_panel(pct_up, pct_lo, pct_hi, 50, '% signatures with rank-biserial > 0 (Wilson 95% CI)') + theme(axis.text.y=element_blank(), axis.ticks.y=element_blank())) +
        plot_annotation(title=glue('{method} gene sets, ES perturb-seq regression coefficients and ARCHS4 signatures'), theme=theme(plot.title=element_text(face='bold', size=14)))

    # Write
    plot_height <- 1.5 + 0.28 * length(pathway_levels) + 0.3 * length(unique(summary_dataframe$group))
    ggsave(outfile, forest_plot, width=24, height=plot_height, limitsize=FALSE)

    # Export PNG
    ggsave(gsub('.pdf', '.png', outfile), forest_plot, width=24, height=plot_height, dpi=150, limitsize=FALSE)

}


#############################################
########## 2. GSEA signed padj plots
#############################################
# Per-signature GSEA signed -log10 padj (sign of NES), one point per perturb-seq guide, ARCHS4 comparison or SOX4/SOX11 knockout contrast; rows and groups as in plot_forest
# additional_params are the reference methods, shown first in every figure

plot_gsea_signed_padj <- function(infiles, outfile, additional_params) {

    # Library
    library(ggplot2)
    library(ggbeeswarm)
    library(ggrepel)

    # Read
    gsea_dataframe <- lapply(infiles, function(x) {
        fread(x, select=c('pathway', 'padj', 'NES', 'size', 'gRNA_id')) %>%
            mutate(method=basename(dirname(x)), geneset_file=gsub('.*/[^/]*-gsea-(.*)-[^-]*.tsv', '\\1', x), guide_universe=gsub('.*-([^-]*).tsv', '\\1', x))
    }) %>% bind_rows() %>%
        filter(!is.na(padj) & !is.na(NES))

    # Get signed -log10 padj
    gsea_dataframe <- gsea_dataframe %>%
        mutate(signed_padj=sign(NES) * -log10(padj),
               direction=case_when(padj < 0.05 & NES > 0 ~ 'Up (padj < 0.05)', padj < 0.05 & NES < 0 ~ 'Down (padj < 0.05)', TRUE ~ 'n.s.'))

    # Group
    # Reference sets are grouped together; lineage sets are grouped by set, with one row per size N; other sets are grouped by gene set file
    gsea_dataframe <- gsea_dataframe %>% mutate(group=case_when(method %in% additional_params ~ 'Reference', grepl('-N[0-9]+$', pathway) ~ gsub('-N[0-9]+$', '', pathway), TRUE ~ geneset_file))

    # Order rows by group, with the reference group first and stage sets in developmental order, then by set size N
    stage_levels <- c('Pluripotency', 'Mesendoderm', 'Definitive_endoderm', 'Early_neuroectoderm', 'Neural_progenitor', 'Shared')
    order_dataframe <- gsea_dataframe %>%
        distinct(group, pathway) %>%
        mutate(nr_size=suppressWarnings(as.numeric(gsub('.*-N([0-9]+)$', '\\1', pathway)))) %>%
        arrange(group != 'Reference', match(group, stage_levels), group, nr_size, pathway)

    # Label signature sources with their number of signatures
    source_labels <- c(active_guides='Perturb-seq, active guides', all_guides='Perturb-seq, all guides', primed_lof='ARCHS4, primed loss-of-function', ko_es='SOX4/SOX11 KO, ES', ko_de='SOX4/SOX11 KO, DE')
    source_units  <- c(active_guides='gRNAs', all_guides='gRNAs', primed_lof='comparisons', ko_es='contrasts', ko_de='contrasts')
    universe_dataframe <- gsea_dataframe %>%
        group_by(guide_universe) %>%
        summarize(universe_label=glue('{source_labels[guide_universe[1]]}\n(n={n_distinct(gRNA_id)} {source_units[guide_universe[1]]})'), .groups='drop') %>%
        arrange(match(guide_universe, names(source_labels)))
    gsea_dataframe <- gsea_dataframe %>%
        inner_join(universe_dataframe, by='guide_universe') %>%
        mutate(pathway=factor(pathway, levels=rev(order_dataframe$pathway)), group=factor(group, levels=unique(order_dataframe$group)),
               universe_label=factor(universe_label, levels=universe_dataframe$universe_label))

    # Label the three most significant guides of each set, per universe
    label_dataframe <- gsea_dataframe %>%
        filter(padj < 0.05) %>%
        group_by(universe_label, pathway) %>%
        slice_max(abs(signed_padj), n=3, with_ties=FALSE) %>%
        ungroup()

    # Count significant signatures per row, down and up, with their percentage of the signatures tested
    count_dataframe <- gsea_dataframe %>%
        group_by(universe_label, group, pathway) %>%
        summarize(nr_tested=n(), nr_down=sum(padj < 0.05 & NES < 0), nr_up=sum(padj < 0.05 & NES > 0), .groups='drop') %>%
        mutate(down_label=sprintf('%d (%.1f%%)', nr_down, 100 * nr_down / nr_tested), up_label=sprintf('%d (%.1f%%)', nr_up, 100 * nr_up / nr_tested))

    # Plot
    threshold <- -log10(0.05)
    gsea_plot <- ggplot(gsea_dataframe, aes(x=signed_padj, y=pathway, color=direction)) +
        geom_vline(xintercept=0, color='grey40', linewidth=0.3) +
        geom_vline(xintercept=c(-threshold, threshold), color='grey60', linewidth=0.3, linetype='dashed') +
        geom_quasirandom(orientation='y', size=0.6, alpha=0.6, width=0.35) +
        geom_text_repel(data=label_dataframe, aes(label=gRNA_id), size=2.3, color='black', min.segment.length=0, max.overlaps=Inf, seed=SEED) +
        geom_text(data=count_dataframe, aes(x=-Inf, y=pathway, label=down_label), inherit.aes=FALSE, hjust=-0.1, size=2.8, color='#2e6da4', fontface='bold') +
        geom_text(data=count_dataframe, aes(x=Inf, y=pathway, label=up_label), inherit.aes=FALSE, hjust=1.1, size=2.8, color='#c0392b', fontface='bold') +
        scale_x_continuous(expand=expansion(mult=0.22)) +
        scale_color_manual(values=c('Up (padj < 0.05)'='#c0392b', 'Down (padj < 0.05)'='#2e6da4', 'n.s.'='grey70'), name=NULL) +
        facet_grid(group ~ universe_label, scales='free', space='free_y') +
        labs(x='Signed -log10 GSEA padj (sign of NES)', y=NULL,
             title=glue('{gsub("-gsea_signed_padj.pdf", "", basename(outfile))} gene sets, GSEA on ES perturb-seq regression coefficients, ARCHS4 and SOX4/SOX11 knockout signatures'),
             subtitle='One point per guide, comparison or contrast; dashed lines at padj = 0.05; the three most significant of each set are labelled; numbers are signatures with padj < 0.05 down (left) and up (right), with their percentage of those tested') +
        theme_classic(base_size=11) +
        theme(legend.position='top', strip.background=element_blank(), strip.text.x=element_text(face='bold'), strip.text.y=element_text(angle=0, hjust=0, face='bold'),
              plot.title=element_text(face='bold'))

    # Write
    plot_height <- 2 + 0.45 * nrow(order_dataframe) + 0.3 * length(unique(order_dataframe$group))
    ggsave(outfile, gsea_plot, width=22, height=plot_height, limitsize=FALSE)

    # Export PNG
    ggsave(gsub('.pdf', '.png', outfile), gsea_plot, width=22, height=plot_height, dpi=150, limitsize=FALSE)

}

#######################################################
#######################################################
########## S6. Mesendoderm network
#######################################################
#######################################################

#############################################
########## 1. Network genes
#############################################
# Selects the genes whose loss upregulates mesendoderm/endoderm genes, from two sources, and writes one row per gene with its provenance.
#
# Infiles (network_gene_files in the pipeline), picked out by name:
#   - ES-gsea-<NETWORK_GENESETS>-all_guides.tsv     perturb-seq GSEA, every guide (one row per guide x set)
#   - ES-gsea-<NETWORK_GENESETS>-active_guides.tsv  perturb-seq GSEA, active guides only; used only for its guide IDs, to flag active guides
#   - ARCHS4-gsea-<NETWORK_GENESETS>-primed_lof.tsv ARCHS4 GSEA, one row per comparison x set
#   - DE_timecourse-merged_expression.tsv           bulk RNA-seq TPM of our DE timecourse; the ESC samples give the hESC expression
#   - archs4-primed_lof_comparisons.tsv             comparison -> target gene symbols, exported by archs4-census from its review JSON
#   - archs4-gene_annotations.tsv                   ARCHS4 gene biotypes
# additional_params: genes added by hand (network_manual_genes), with provenance 'manual'
#
# Rules, in order:
#   1. A hit is a guide or comparison whose GSEA on any of NETWORK_SETS (any size N) has padj < NETWORK_PADJ and NES > NETWORK_MIN_NES.
#      padj is fgsea's BH across the sets of the gene set file, within each guide or comparison.
#   2. Perturb-seq: guide IDs map to genes by dropping the guide suffix (_1, _P2_4, ...); a guide naming two genes (A_1|B_1) counts for both.
#      A gene is kept if it has an active hit guide, or at least NETWORK_MIN_GUIDES hit guides (active or not),
#      and it passes the ES expression filter: >= NETWORK_ES_MIN_TPM in at least NETWORK_ES_MIN_REPS of the ESC replicates.
#      Genes missing from the expression table fail the filter.
#   3. ARCHS4: hit comparisons map to genes through archs4-primed_lof_comparisons.tsv (a double knockout gives two genes).
#      Comparisons with no target gene and targets whose ARCHS4 biotype is not in NETWORK_ARCHS4_BIOTYPES are dropped,
#      and written to the -archs4_excluded.tsv file with the reason. No expression filter, since these knockouts are in other hPSC lines.
#      archs4_nr_series counts the distinct GEO series among a gene's hit comparisons (the comparison ID before '__', so linked
#      SuperSeries/SubSeries IDs such as GSE232076-GSE232078 count as one series as written); 0 for genes not from ARCHS4.
#   4. Manual genes are added as given.
# Provenance is the combination of sources a gene came from (perturbseq, archs4, manual, joined with '+').
NETWORK_GENESETS         <- 'lineage_stage_v18_default'                       # gene set version, as named in the infiles
NETWORK_SETS             <- c('Mesendoderm', 'Definitive_endoderm')           # sets a hit must upregulate (either one), without the -N<size> suffix
NETWORK_PADJ             <- 0.05                                              # GSEA padj threshold
NETWORK_MIN_NES          <- 0                                                 # NES threshold (direction: upregulated)
NETWORK_MIN_GUIDES       <- 2                                                 # perturb-seq: hit guides needed for a gene without an active hit guide
NETWORK_ES_MIN_TPM       <- 1                                                 # perturb-seq ES expression filter: TPM ...
NETWORK_ES_MIN_REPS      <- 2                                                 # ... in at least this many ESC replicates
NETWORK_ARCHS4_BIOTYPES  <- 'PROTEIN_CODING'                                  # ARCHS4 target biotypes kept

get_network_genes <- function(infiles, outfile, additional_params) {

    # Split infiles
    all_guides_file    <- infiles[grepl(glue('ES-gsea-{NETWORK_GENESETS}-gene_sets-all_guides'), infiles)]
    active_guides_file <- infiles[grepl(glue('ES-gsea-{NETWORK_GENESETS}-gene_sets-active_guides'), infiles)]
    archs4_gsea_file   <- infiles[grepl(glue('ARCHS4-gsea-{NETWORK_GENESETS}-gene_sets-primed_lof'), infiles)]
    expression_file    <- infiles[grepl('DE_timecourse-merged_expression', infiles)]
    targets_file       <- infiles[grepl('archs4-primed_lof_comparisons', infiles)]
    annotation_file    <- infiles[grepl('archs4-gene_annotations', infiles)]
    stopifnot(lengths(list(all_guides_file, active_guides_file, archs4_gsea_file, expression_file, targets_file, annotation_file)) == 1)

    # Get hits: guides or comparisons upregulating any of NETWORK_SETS (rule 1)
    get_hits <- function(gsea_file) {
        fread(gsea_file, select=c('pathway', 'NES', 'padj', 'gRNA_id')) %>%
            mutate(set=sub('-N[0-9]+$', '', pathway)) %>%
            filter(set %in% NETWORK_SETS, padj < NETWORK_PADJ, NES > NETWORK_MIN_NES)
    }

    # Get ESC expression, per gene symbol
    es_dataframe <- fread(expression_file, select=c('gene_name', 'sample', 'tpm')) %>%
        filter(grepl('^ESC_', sample)) %>%
        group_by(gene_name) %>%
        summarize(es_tpm_mean=mean(tpm), es_nr_reps_expressed=sum(tpm >= NETWORK_ES_MIN_TPM), .groups='drop')

    ### Perturb-seq (rule 2)
    # Map hit guides to genes, flagging active guides
    active_guides <- unique(fread(active_guides_file, select='gRNA_id')$gRNA_id)
    perturbseq_dataframe <- get_hits(all_guides_file) %>%
        mutate(active=gRNA_id %in% active_guides, guide=gRNA_id) %>%
        separate_rows(guide, sep='\\|') %>%
        mutate(gene=sub('_(P[0-9]+_)?[0-9]+$', '', guide))

    # Keep genes with an active hit guide or enough hit guides, then apply the ES expression filter
    perturbseq_genes <- perturbseq_dataframe %>%
        group_by(gene) %>%
        summarize(perturbseq_nr_guides=n_distinct(gRNA_id), perturbseq_active=any(active),
                  perturbseq_sets=paste(sort(unique(set)), collapse=';'),
                  perturbseq_guides=paste(sprintf('%s(%s%s)', gRNA_id, set, ifelse(active, ',active', '')), collapse=';'), .groups='drop') %>%
        filter(perturbseq_active | perturbseq_nr_guides >= NETWORK_MIN_GUIDES) %>%
        left_join(es_dataframe, by=c('gene'='gene_name')) %>%
        filter(coalesce(es_nr_reps_expressed >= NETWORK_ES_MIN_REPS, FALSE)) %>%
        dplyr::select(-es_tpm_mean, -es_nr_reps_expressed)

    ### ARCHS4 (rule 3)
    # Map hit comparisons to target genes
    targets_dataframe <- fread(targets_file, colClasses='character')
    biotype_dataframe <- fread(annotation_file, select=c('gene_name', 'gene_biotype')) %>% distinct(gene_name, .keep_all=TRUE)
    archs4_dataframe <- get_hits(archs4_gsea_file) %>%
        left_join(targets_dataframe, by=c('gRNA_id'='comparison_id')) %>%
        mutate(target_genes=coalesce(target_genes, '')) %>%
        separate_rows(target_genes, sep=';') %>%
        rename(gene=target_genes) %>%
        left_join(biotype_dataframe, by=c('gene'='gene_name')) %>%
        mutate(exclusion=case_when(gene == '' ~ glue('no gene target ({note})'),
                                   !gene_biotype %in% NETWORK_ARCHS4_BIOTYPES ~ glue('target biotype {gene_biotype}'),
                                   TRUE ~ NA_character_))

    # Export excluded comparisons, with the reason
    excluded_outfile <- gsub('-genes.tsv', '-archs4_excluded.tsv', outfile)
    fwrite(archs4_dataframe %>% filter(!is.na(exclusion)) %>% distinct(comparison_id=gRNA_id, gene, exclusion), excluded_outfile, sep='\t')

    # Summarize kept targets per gene
    archs4_genes <- archs4_dataframe %>%
        filter(is.na(exclusion)) %>%
        group_by(gene) %>%
        summarize(archs4_nr_comparisons=n_distinct(gRNA_id), archs4_nr_series=n_distinct(sub('__.*', '', gRNA_id)), archs4_sets=paste(sort(unique(set)), collapse=';'),
                  archs4_comparisons=paste(sprintf('%s(%s)', gRNA_id, set), collapse=';'), .groups='drop')

    ### Manual genes (rule 4), then merge
    manual_genes <- data.frame(gene=additional_params, manual=TRUE)
    result_dataframe <- perturbseq_genes %>%
        full_join(archs4_genes, by='gene') %>%
        full_join(manual_genes, by='gene') %>%
        mutate(provenance=paste0(ifelse(!is.na(perturbseq_nr_guides), 'perturbseq+', ''), ifelse(!is.na(archs4_nr_comparisons), 'archs4+', ''), ifelse(coalesce(manual, FALSE), 'manual+', '')),
               provenance=sub('\\+$', '', provenance)) %>%
        left_join(es_dataframe, by=c('gene'='gene_name')) %>%
        transmute(gene, provenance, perturbseq_sets, perturbseq_nr_guides, perturbseq_active, perturbseq_guides,
                  archs4_sets, archs4_nr_comparisons, archs4_nr_series=coalesce(archs4_nr_series, 0L), archs4_comparisons, es_tpm_mean=round(es_tpm_mean, 2), es_nr_reps_expressed) %>%
        arrange(provenance, gene)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}


#############################################
########## 2. Edge downloads
#############################################
# Done in the pipeline with wget (downloadEdgeFiles); no R function

#############################################
########## 3. Unified edges
#############################################
# Every source is written as one undirected edge table over the whole human proteome, with columns EDGE_COLUMNS:
#   gene_a, gene_b  current HGNC symbols, gene_a < gene_b alphabetically, no self-loops, one row per pair
#   score           0-1, higher = more confident; defined per source below
#   n_evidence      count of independent support; defined per source below
#   source          'string', 'string_expdb', 'bioplex' or 'biogrid'
#   evidence_type   'integrated', 'experimental+database', 'ap_ms' or 'curated_physical'
# No score threshold is applied here; later steps choose one.
# Gene identifiers are mapped to current HGNC symbols with map_to_hgnc_symbols; rows with an unmapped partner are dropped and counted
# in the <source>-edges_summary.txt file written next to each edge table.
EDGE_COLUMNS    <- c('gene_a', 'gene_b', 'score', 'n_evidence', 'source', 'evidence_type')
BIOGRID_PUB_CAP <- 5     # BioGRID score = min(publications, BIOGRID_PUB_CAP) / BIOGRID_PUB_CAP

# Map gene identifiers to current HGNC symbols, using approved HGNC entries only
# id_type 'entrez': by Entrez ID. id_type 'symbol': current symbol if it is one, else a previous symbol, else an alias,
# each only if it points to a single current symbol. Returns NA where nothing maps
map_to_hgnc_symbols <- function(ids, id_type, hgnc_dataframe) {
    if (id_type == 'entrez') {
        return(hgnc_dataframe$symbol[match(as.character(ids), as.character(hgnc_dataframe$entrez_id))])
    }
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

# Read the HGNC complete set, approved entries only
read_hgnc <- function(hgnc_file) {
    fread(hgnc_file, select=c('symbol', 'status', 'alias_symbol', 'prev_symbol', 'entrez_id')) %>%
        filter(status == 'Approved') %>%
        mutate(across(c(alias_symbol, prev_symbol), ~ gsub('"', '', .x)))
}

# Put each pair in gene_a < gene_b order and drop self-loops and pairs with an unmapped partner
orient_pairs <- function(edge_dataframe) {
    edge_dataframe %>%
        filter(!is.na(gene_a) & !is.na(gene_b) & gene_a != gene_b) %>%
        mutate(first=pmin(gene_a, gene_b), second=pmax(gene_a, gene_b), gene_a=first, gene_b=second) %>%
        dplyr::select(-first, -second)
}

# Write the edge table and its summary (one statistic per row)
write_edges <- function(edge_dataframe, summary_list, outfile) {
    edge_dataframe <- edge_dataframe %>% dplyr::select(all_of(EDGE_COLUMNS)) %>% arrange(desc(score), gene_a, gene_b)
    stopifnot(!anyDuplicated(edge_dataframe[, c('gene_a', 'gene_b')]), all(edge_dataframe$gene_a < edge_dataframe$gene_b), all(edge_dataframe$score >= 0 & edge_dataframe$score <= 1))
    summary_list <- c(summary_list, list(edges=nrow(edge_dataframe), genes=length(union(edge_dataframe$gene_a, edge_dataframe$gene_b))))
    fwrite(data.table(statistic=names(summary_list), value=unlist(summary_list)), gsub('-edges.tsv.gz', '-edges_summary.txt', outfile), sep='\t')
    fwrite(edge_dataframe, outfile, sep='\t')
}

##### 3.1 STRING
# Infiles: 9606.protein.physical.links.detailed.v12.0.txt.gz (protein1, protein2, experimental, database, textmining, combined_score),
#          9606.protein.info.v12.0.txt.gz (ENSP -> preferred_name), hgnc_complete_set.txt
# additional_params: variant name (written to the source column), then the evidence channels to use
# The physical subnetwork only (pairs with evidence of being in the same complex). ENSP IDs map to genes through STRING's preferred
# name, then to current HGNC symbols. The file lists each pair in both directions, and a gene can have several ENSPs; each gene pair
# keeps its highest-scoring protein pair.
#   score      = with all three channels, STRING's own combined_score / 1000. With a subset (e.g. experimental + database), the
#                channels are recombined with STRING's scheme: each channel has the prior STRING_PRIOR removed, s' = (s - p) / (1 - p)
#                (floored at 0), the channels are combined as 1 - prod(1 - s'), and the prior is added back, S = S' + p * (1 - S').
#                Pairs with no evidence in any of the chosen channels are dropped
#   n_evidence = number of the chosen channels above 0
STRING_CHANNELS <- c('experimental', 'database', 'textmining')
STRING_PRIOR    <- 0.041     # STRING's prior probability of two proteins being linked, removed and re-added when recombining channels

format_string_edges <- function(infiles, outfile, additional_params) {

    # Parameters
    variant  <- additional_params[1]
    channels <- additional_params[-1]
    stopifnot(length(channels) > 0, all(channels %in% STRING_CHANNELS))

    # Read
    links_file <- infiles[grepl('protein.physical.links', infiles)]
    info_file  <- infiles[grepl('protein.info', infiles)]
    hgnc_dataframe <- read_hgnc(infiles[grepl('hgnc_complete_set', infiles)])
    links_dataframe <- fread(links_file)
    info_dataframe  <- fread(info_file, select=1:2, col.names=c('protein', 'preferred_name'))

    # Map ENSP -> preferred name -> HGNC symbol
    info_dataframe <- info_dataframe %>% mutate(gene=map_to_hgnc_symbols(preferred_name, 'symbol', hgnc_dataframe))
    edge_dataframe <- links_dataframe %>%
        mutate(gene_a=info_dataframe$gene[match(protein1, info_dataframe$protein)], gene_b=info_dataframe$gene[match(protein2, info_dataframe$protein)])

    # Score from the chosen channels
    channel_matrix <- as.matrix(edge_dataframe[, ..channels]) / 1000
    if (setequal(channels, STRING_CHANNELS)) {
        edge_dataframe$score <- edge_dataframe$combined_score / 1000
    } else {
        noprior_matrix <- pmax((channel_matrix - STRING_PRIOR) / (1 - STRING_PRIOR), 0)
        combined_noprior <- 1 - apply(1 - noprior_matrix, 1, prod)
        edge_dataframe$score <- combined_noprior + STRING_PRIOR * (1 - combined_noprior)
    }
    edge_dataframe$n_evidence <- rowSums(channel_matrix > 0)
    edge_dataframe <- edge_dataframe %>% filter(n_evidence > 0)
    summary_list <- list(channels=paste(channels, collapse=';'), rows_read=nrow(links_dataframe), rows_with_channel_evidence=nrow(edge_dataframe),
                         proteins=nrow(info_dataframe), proteins_unmapped=sum(is.na(info_dataframe$gene)),
                         rows_unmapped=sum(is.na(edge_dataframe$gene_a) | is.na(edge_dataframe$gene_b)))

    # Orient and keep the best protein pair per gene pair
    edge_dataframe <- edge_dataframe %>%
        orient_pairs() %>%
        group_by(gene_a, gene_b) %>%
        slice_max(score, n=1, with_ties=FALSE) %>%
        ungroup() %>%
        mutate(source=variant, evidence_type=ifelse(setequal(channels, STRING_CHANNELS), 'integrated', paste(channels, collapse='+')))

    # Write
    write_edges(edge_dataframe, summary_list, outfile)

}

##### 3.2 BioPlex
# Infiles: BioPlex_293T_Network_10K_Dec_2019.tsv, BioPlex_HCT116_Network_5.5K_Dec_2019.tsv (GeneA, GeneB = Entrez IDs, pInt), hgnc_complete_set.txt
# BioPlex 3.0 AP-MS interactions, already filtered by BioPlex to high-confidence pairs. Entrez IDs map to current HGNC symbols.
#   score      = highest pInt (probability of a true interaction) across the two cell lines
#   n_evidence = number of cell lines in which the pair was found (1-2)
format_bioplex_edges <- function(infiles, outfile) {

    # Read
    hgnc_dataframe <- read_hgnc(infiles[grepl('hgnc_complete_set', infiles)])
    bioplex_files  <- infiles[grepl('BioPlex_', infiles)]
    bioplex_dataframe <- lapply(bioplex_files, function(x) {
        fread(x, select=c('GeneA', 'GeneB', 'pInt')) %>% mutate(cell_line=sub('BioPlex_([^_]+)_.*', '\\1', basename(x)))
    }) %>% bind_rows()

    # Map Entrez -> HGNC symbol
    edge_dataframe <- bioplex_dataframe %>%
        mutate(gene_a=map_to_hgnc_symbols(GeneA, 'entrez', hgnc_dataframe), gene_b=map_to_hgnc_symbols(GeneB, 'entrez', hgnc_dataframe))
    summary_list <- list(rows_read=nrow(bioplex_dataframe), rows_unmapped=sum(is.na(edge_dataframe$gene_a) | is.na(edge_dataframe$gene_b)))

    # Orient and collapse the two cell lines
    edge_dataframe <- edge_dataframe %>%
        orient_pairs() %>%
        group_by(gene_a, gene_b) %>%
        summarize(score=max(pInt), n_evidence=n_distinct(cell_line), .groups='drop') %>%
        mutate(source='bioplex', evidence_type='ap_ms')

    # Write
    write_edges(edge_dataframe, summary_list, outfile)

}

##### 3.3 BioGRID
# Infiles: BIOGRID-ORGANISM-LATEST.tab3.zip (the Homo_sapiens tab3 file is read from inside the zip), hgnc_complete_set.txt
# Curated interactions with Experimental System Type 'physical' and both partners human (organism 9606). Entrez IDs map to current
# HGNC symbols. The BioGRID release in the zip is recorded in the summary.
#   score      = min(publications, BIOGRID_PUB_CAP) / BIOGRID_PUB_CAP
#   n_evidence = number of distinct publications reporting the pair
format_biogrid_edges <- function(infiles, outfile) {

    # Read the human file from the zip
    zip_file <- infiles[grepl('BIOGRID-ORGANISM', infiles)]
    hgnc_dataframe <- read_hgnc(infiles[grepl('hgnc_complete_set', infiles)])
    human_file <- grep('Homo_sapiens', unzip(zip_file, list=TRUE)$Name, value=TRUE)
    stopifnot(length(human_file) == 1)
    biogrid_dataframe <- fread(cmd=glue("unzip -p {zip_file} '{human_file}'"), quote='',
                               select=c('Entrez Gene Interactor A', 'Entrez Gene Interactor B', 'Experimental System Type', 'Publication Source', 'Organism ID Interactor A', 'Organism ID Interactor B'))
    setnames(biogrid_dataframe, c('entrez_a', 'entrez_b', 'system_type', 'publication', 'organism_a', 'organism_b'))

    # Filter to human physical interactions, and map Entrez -> HGNC symbol
    physical_dataframe <- biogrid_dataframe %>% filter(system_type == 'physical', organism_a == 9606, organism_b == 9606)
    edge_dataframe <- physical_dataframe %>%
        mutate(gene_a=map_to_hgnc_symbols(entrez_a, 'entrez', hgnc_dataframe), gene_b=map_to_hgnc_symbols(entrez_b, 'entrez', hgnc_dataframe))
    summary_list <- list(release=sub('.*-([0-9.]+)\\.tab3\\.txt$', '\\1', human_file), rows_read=nrow(biogrid_dataframe), rows_physical_human=nrow(physical_dataframe),
                         rows_unmapped=sum(is.na(edge_dataframe$gene_a) | is.na(edge_dataframe$gene_b)))

    # Orient and count publications per pair
    edge_dataframe <- edge_dataframe %>%
        orient_pairs() %>%
        group_by(gene_a, gene_b) %>%
        summarize(n_evidence=n_distinct(publication), .groups='drop') %>%
        mutate(score=pmin(n_evidence, BIOGRID_PUB_CAP) / BIOGRID_PUB_CAP, source='biogrid', evidence_type='curated_physical')

    # Write
    write_edges(edge_dataframe, summary_list, outfile)

}

#############################################
########## 4. Network plots
#############################################
# Infiles: mesendoderm_network-genes.tsv (nodes), <source>-edges.tsv.gz (unified edges)
# additional_params: score threshold (edges kept if score >= threshold), sna layout name ('fruchtermanreingold', 'kamadakawai', 'circle')
# Every network gene is drawn. The layout is computed on the genes with at least one edge; genes with none are placed in rows below it,
# so they do not distort the layout. Nodes are coloured by provenance; edge width follows score.
# Besides the PDF and PNG, writes the same network as Cytoscape XGMML (<outfile basename>.xgmml) with write_network_xgmml
NETWORK_ISOLATE_ROW <- 12     # unconnected genes per row below the network
XGMML_SIZE_PX       <- 1000   # width of the layout in Cytoscape, in pixels
XGMML_NODE_PX       <- 40     # node diameter in Cytoscape, in pixels
XGMML_EDGE_PX       <- c(1, 6)  # edge width range in Cytoscape, in pixels, mapped from score threshold..1

# Write a network as Cytoscape XGMML, keeping the layout and colours (read by Cytoscape as node/edge graphics, so no style is needed)
#   gene_dataframe: one row per node, with a gene column plus any attributes to carry over (all other columns become node attributes)
#   edge_dataframe: gene_a, gene_b plus attributes (score, n_evidence, source, ...), all carried over as edge attributes
#   coordinate_dataframe: gene, x, y (any scale; rescaled to XGMML_SIZE_PX with y flipped, since Cytoscape's y axis points down)
#   fill_colors: node fill colour per gene; edge widths scale score from threshold..1 to XGMML_EDGE_PX
#   node_shapes (optional): per-gene list(type, w, h) overriding the default ELLIPSE of XGMML_NODE_PX, e.g. for hub or category nodes
write_network_xgmml <- function(gene_dataframe, edge_dataframe, coordinate_dataframe, fill_colors, threshold, title, outfile, node_shapes=list()) {

    # Library
    suppressPackageStartupMessages(require(xml2))

    # Attribute types, as XGMML names them
    att_type <- function(x) if (is.logical(x)) 'boolean' else if (is.integer(x)) 'integer' else if (is.numeric(x)) 'real' else 'string'
    add_atts <- function(element, row) {
        for (column in names(row)) {
            value <- row[[column]]
            if (is.na(value)) next
            xml_add_child(element, 'att', name=column, type=att_type(value), value=ifelse(is.logical(value), tolower(as.character(value)), as.character(value)))
        }
    }

    # Pixel coordinates
    span <- max(diff(range(coordinate_dataframe$x)), diff(range(coordinate_dataframe$y)), 1e-9)
    coordinate_dataframe <- coordinate_dataframe %>%
        mutate(x_px=round((x - min(x)) / span * XGMML_SIZE_PX, 1), y_px=round((max(y) - y) / span * XGMML_SIZE_PX, 1))

    # Graph
    document <- xml_new_root('graph', label=title, directed='0', xmlns='http://www.cs.rpi.edu/XGMML', 'xmlns:cy'='http://www.cytoscape.org')
    node_ids <- setNames(seq_len(nrow(gene_dataframe)), gene_dataframe$gene)

    # Nodes
    for (i in seq_len(nrow(gene_dataframe))) {
        gene <- gene_dataframe$gene[i]
        node <- xml_add_child(document, 'node', id=node_ids[[gene]], label=gene)
        xml_add_child(node, 'att', name='name', type='string', value=gene)
        add_atts(node, as.list(gene_dataframe[i, ]) %>% .[names(.) != 'gene'])
        position <- coordinate_dataframe[coordinate_dataframe$gene == gene, ]
        shape <- if (!is.null(node_shapes[[gene]])) node_shapes[[gene]] else list(type='ELLIPSE', w=XGMML_NODE_PX, h=XGMML_NODE_PX)
        xml_add_child(node, 'graphics', type=shape$type, x=position$x_px, y=position$y_px, w=shape$w, h=shape$h,
                      fill=fill_colors[[gene]], outline='#404040', width='1')
    }

    # Edges
    for (i in seq_len(nrow(edge_dataframe))) {
        gene_a <- edge_dataframe$gene_a[i]
        gene_b <- edge_dataframe$gene_b[i]
        # Interaction type: 'pp' unless the edge table has an interaction column (e.g. 'represses' for the hub edges of the figure)
        interaction <- if ('interaction' %in% names(edge_dataframe)) edge_dataframe$interaction[i] else 'pp'
        edge <- xml_add_child(document, 'edge', id=paste0('e', i), label=glue('{gene_a} ({interaction}) {gene_b}'), source=node_ids[[gene_a]], target=node_ids[[gene_b]])
        xml_add_child(edge, 'att', name='name', type='string', value=glue('{gene_a} ({interaction}) {gene_b}'))
        xml_add_child(edge, 'att', name='interaction', type='string', value=interaction)
        add_atts(edge, as.list(edge_dataframe[i, ]) %>% .[!names(.) %in% c('gene_a', 'gene_b', 'interaction')])
        # Width from score; edges without a score get the minimum width
        width_px <- XGMML_EDGE_PX[1] + coalesce((edge_dataframe$score[i] - threshold) / max(1 - threshold, 1e-9), 0) * diff(XGMML_EDGE_PX)
        edge_color <- if (interaction == 'represses') '#4a6fb5' else '#999999'
        xml_add_child(edge, 'graphics', width=round(width_px, 2), fill=edge_color)
    }

    # Write
    write_xml(document, outfile)

}

plot_network <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(ggplot2))
    suppressPackageStartupMessages(require(network))
    suppressPackageStartupMessages(require(sna))
    suppressPackageStartupMessages(require(ggnetwork))

    # Parameters
    threshold <- as.numeric(additional_params[1])
    layout    <- additional_params[2]
    source    <- sub('-edges.tsv.gz', '', basename(infiles[grepl('-edges.tsv.gz', infiles)]))

    # Read nodes and the edges among them above the threshold
    node_dataframe <- fread(infiles[grepl('mesendoderm_network-genes', infiles)], select=c('gene', 'provenance'))
    edge_dataframe <- fread(infiles[grepl('-edges.tsv.gz', infiles)]) %>%
        filter(gene_a %in% node_dataframe$gene, gene_b %in% node_dataframe$gene, score >= threshold)
    connected_genes <- sort(union(edge_dataframe$gene_a, edge_dataframe$gene_b))
    isolated_genes  <- sort(setdiff(node_dataframe$gene, connected_genes))

    # Build the network, connected genes first
    node_dataframe <- node_dataframe %>% arrange(factor(gene, levels=c(connected_genes, isolated_genes)))
    network_object <- network(edge_dataframe %>% dplyr::select(gene_a, gene_b, score), vertices=node_dataframe, directed=FALSE, matrix.type='edgelist')

    # Lay out the connected genes with sna, then place unconnected genes in rows below
    set.seed(SEED)
    nr_connected <- length(connected_genes)
    coordinate_matrix <- matrix(0, nrow=nrow(node_dataframe), ncol=2)
    if (nr_connected > 1) {
        adjacency_matrix <- as.matrix(network_object, matrix.type='adjacency')[seq_len(nr_connected), seq_len(nr_connected)]
        connected_matrix <- get(paste0('gplot.layout.', layout))(adjacency_matrix, NULL)
        connected_matrix <- apply(connected_matrix, 2, function(x) (x - min(x)) / max(diff(range(x)), 1e-9))
        coordinate_matrix[seq_len(nr_connected), ] <- connected_matrix
    }
    if (length(isolated_genes) > 0) {
        index <- seq_along(isolated_genes) - 1
        coordinate_matrix[nr_connected + seq_along(isolated_genes), ] <- cbind((index %% NETWORK_ISOLATE_ROW) / (NETWORK_ISOLATE_ROW - 1), -0.15 - 0.08 * (index %/% NETWORK_ISOLATE_ROW))
    }

    # Get plot data
    plot_dataframe <- ggnetwork(network_object, layout=coordinate_matrix, scale=FALSE)

    # Plot
    provenance_colors <- c('perturbseq'='#2f9e6e', 'archs4'='#2e6da4', 'perturbseq+archs4'='#d9752b', 'manual'='#a13a8f')
    network_plot <- ggplot(plot_dataframe, aes(x=x, y=y, xend=xend, yend=yend)) +
        geom_edges(aes(linewidth=score), color='grey60', alpha=0.6) +
        geom_nodes(aes(fill=provenance), shape=21, size=6, color='grey25') +
        geom_nodetext_repel(aes(label=vertex.names), size=2.8, fontface='bold', box.padding=0.25, max.overlaps=Inf, seed=SEED) +
        scale_fill_manual(values=provenance_colors, name='Provenance') +
        scale_linewidth(range=c(0.2, 1.5), limits=c(threshold, 1), name='Edge score') +
        labs(title=glue('{source}, score >= {threshold}, {layout} layout'),
             subtitle=glue('{nrow(edge_dataframe)} edges among {nr_connected} connected genes; {length(isolated_genes)} unconnected genes below')) +
        theme_blank() +
        theme(plot.title=element_text(face='bold'), legend.position='right')

    # Write
    ggsave(outfile, network_plot, width=11, height=9)

    # Export PNG
    ggsave(gsub('.pdf', '.png', outfile), network_plot, width=11, height=9, dpi=120)

    # Export Cytoscape XGMML, with every gene table column as a node attribute
    gene_dataframe <- fread(infiles[grepl('mesendoderm_network-genes', infiles)]) %>% arrange(factor(gene, levels=node_dataframe$gene))
    coordinate_dataframe <- data.frame(gene=node_dataframe$gene, x=coordinate_matrix[, 1], y=coordinate_matrix[, 2])
    fill_colors <- setNames(as.list(provenance_colors[node_dataframe$provenance]), node_dataframe$gene)
    write_network_xgmml(gene_dataframe, edge_dataframe, coordinate_dataframe, fill_colors, threshold, glue('{source}, score >= {threshold}, {layout}'), gsub('.pdf', '.xgmml', outfile))

}

#############################################
########## 5. Mesendoderm network figure
#############################################
# Infiles: mesendoderm_network-genes.tsv (nodes, provenance), <source>-edges.tsv.gz (interaction edges), mesendoderm_network-gene_categories.tsv
# additional_params: score threshold for the interaction edges, then the repression edge mode: 'gene' (one edge per gene) or 'category'
# (one edge per category box, from the side of the box facing the centre)
# Layout: one rounded box per category, FIGURE_CATEGORY_ORDER[1:3] in a row above a central 'Mesendoderm genes' node and [4:6] below it.
# Inside a box, genes with an interaction edge to another gene of the same category are laid out with Fruchterman-Reingold
# (so complexes sit together), and the other genes fill rows underneath. Thin repression edges (flat end) run to the centre from every
# gene or every box, meaning loss of the gene(s) upregulates mesendoderm/endoderm genes; interaction edges are drawn between genes within and across boxes.
# Node outline colour is provenance. Also writes the figure as Cytoscape XGMML, with the hub node, repression edges and category attribute.
FIGURE_CATEGORY_ORDER <- c('Polycomb', 'DNA methylation', 'Chromatin regulation', 'Transcription factors', 'RNA processing', 'Signalling, stress and metabolism')
FIGURE_HUB_LABEL      <- 'Mesendoderm genes'
FIGURE_HUB_SIZE       <- c(7, 1.6)   # width, height of the central box, in layout units (1 unit ~ one gene spacing)
FIGURE_HUB_GAP        <- 4           # vertical gap between the central box and each row of category boxes
FIGURE_BOX_GAP        <- 1.5         # horizontal gap between category boxes
FIGURE_BOX_PADDING    <- 0.8         # padding between the genes and the edge of their box

plot_mesendoderm_network <- function(infiles, outfile, additional_params) {

    # Library
    suppressPackageStartupMessages(require(ggplot2))
    suppressPackageStartupMessages(require(ggforce))
    suppressPackageStartupMessages(require(sna))

    # Read
    threshold <- as.numeric(additional_params[1])
    repression_mode <- additional_params[2]
    stopifnot(repression_mode %in% c('gene', 'category'))
    category_dataframe <- fread(infiles[grepl('gene_categories', infiles)])
    gene_dataframe <- fread(infiles[grepl('mesendoderm_network-genes', infiles)]) %>%
        left_join(category_dataframe %>% dplyr::select(gene, category), by='gene')
    stopifnot(!anyNA(gene_dataframe$category), all(gene_dataframe$category %in% FIGURE_CATEGORY_ORDER))
    edge_dataframe <- fread(infiles[grepl('-edges.tsv.gz', infiles)]) %>%
        filter(gene_a %in% gene_dataframe$gene, gene_b %in% gene_dataframe$gene, score >= threshold)
    source <- sub('-edges.tsv.gz', '', basename(infiles[grepl('-edges.tsv.gz', infiles)]))

    # Lay out one category in local coordinates (origin bottom-left): connected genes with Fruchterman-Reingold on top, others in rows below
    layout_category <- function(genes) {
        nr_columns <- max(2, ceiling(sqrt(length(genes) * 1.5)))
        within_dataframe <- edge_dataframe %>% filter(gene_a %in% genes, gene_b %in% genes)
        connected <- sort(union(within_dataframe$gene_a, within_dataframe$gene_b))
        isolated  <- sort(setdiff(genes, connected))
        nr_isolated_rows <- ceiling(length(isolated) / nr_columns)
        index <- seq_along(isolated) - 1
        local_dataframe <- data.frame(gene=isolated, x=index %% nr_columns, y=nr_isolated_rows - 1 - index %/% nr_columns)
        if (length(connected) > 0) {
            adjacency_matrix <- matrix(0, length(connected), length(connected), dimnames=list(connected, connected))
            adjacency_matrix[cbind(within_dataframe$gene_a, within_dataframe$gene_b)] <- 1
            adjacency_matrix <- adjacency_matrix + t(adjacency_matrix)
            set.seed(SEED)
            fr_matrix <- gplot.layout.fruchtermanreingold(adjacency_matrix, NULL)
            rescale <- function(x, to) to[1] + (x - min(x)) / max(diff(range(x)), 1e-9) * diff(to)
            nr_connected_rows <- max(1, ceiling(length(connected) / nr_columns))
            y_bottom <- nr_isolated_rows + ifelse(nr_isolated_rows > 0, 0.3, 0)
            local_dataframe <- bind_rows(local_dataframe, data.frame(gene=connected, x=rescale(fr_matrix[, 1], c(0, nr_columns - 1)), y=rescale(fr_matrix[, 2], c(y_bottom, y_bottom + nr_connected_rows))))
        }
        local_dataframe
    }

    # Place the category boxes around the hub
    box_list <- list(); node_list <- list()
    for (row in c('top', 'bottom')) {
        categories <- if (row == 'top') FIGURE_CATEGORY_ORDER[1:3] else FIGURE_CATEGORY_ORDER[4:6]
        local_list <- lapply(categories, function(x) layout_category(gene_dataframe$gene[gene_dataframe$category == x]))
        box_widths  <- sapply(local_list, function(x) max(x$x) + 2 * FIGURE_BOX_PADDING)
        box_heights <- sapply(local_list, function(x) max(x$y) + 2 * FIGURE_BOX_PADDING)
        x_left <- -(sum(box_widths) + FIGURE_BOX_GAP * (length(categories) - 1)) / 2 + c(0, cumsum(box_widths + FIGURE_BOX_GAP))[seq_along(categories)]
        y_bottom <- if (row == 'top') rep(FIGURE_HUB_SIZE[2] / 2 + FIGURE_HUB_GAP, length(categories)) else -(FIGURE_HUB_SIZE[2] / 2 + FIGURE_HUB_GAP) - box_heights
        for (i in seq_along(categories)) {
            box_list[[length(box_list) + 1]] <- data.frame(category=categories[i], x0=x_left[i], x1=x_left[i] + box_widths[i], y0=y_bottom[i], y1=y_bottom[i] + box_heights[i])
            node_list[[length(node_list) + 1]] <- local_list[[i]] %>% mutate(x=x + x_left[i] + FIGURE_BOX_PADDING, y=y + y_bottom[i] + FIGURE_BOX_PADDING)
        }
    }
    box_dataframe  <- bind_rows(box_list)
    node_dataframe <- bind_rows(node_list) %>% left_join(gene_dataframe %>% dplyr::select(gene, provenance), by='gene')

    # Repression edges to the facing side of the hub, fanned across its width: from each gene, or from the facing side of each box
    x_span <- max(abs(c(box_dataframe$x0, box_dataframe$x1)))
    if (repression_mode == 'gene') {
        repression_dataframe <- node_dataframe %>% dplyr::select(x, y)
    } else {
        repression_dataframe <- box_dataframe %>% transmute(x=(x0 + x1) / 2, y=ifelse(y0 > 0, y0, y1))
    }
    repression_dataframe <- repression_dataframe %>%
        mutate(xend=x / x_span * FIGURE_HUB_SIZE[1] * 0.42, yend=sign(y) * (FIGURE_HUB_SIZE[2] / 2 + 0.08))
    repression_linewidth <- ifelse(repression_mode == 'gene', 0.3, 0.6)

    # Interaction edge coordinates
    segment_dataframe <- edge_dataframe %>%
        left_join(node_dataframe %>% dplyr::select(gene_a=gene, x, y), by='gene_a') %>%
        left_join(node_dataframe %>% dplyr::select(gene_b=gene, xend=x, yend=y), by='gene_b')

    # Box and hub outlines, as polygons for rounded corners
    rectangle <- function(x0, x1, y0, y1, id) data.frame(x=c(x0, x1, x1, x0), y=c(y0, y0, y1, y1), id=id)
    box_polygons <- bind_rows(lapply(seq_len(nrow(box_dataframe)), function(i) with(box_dataframe[i, ], rectangle(x0, x1, y0, y1, category))))
    hub_polygon  <- rectangle(-FIGURE_HUB_SIZE[1] / 2, FIGURE_HUB_SIZE[1] / 2, -FIGURE_HUB_SIZE[2] / 2, FIGURE_HUB_SIZE[2] / 2, 'hub')

    # Plot
    provenance_colors <- c('perturbseq'='#2f9e6e', 'archs4'='#2e6da4', 'perturbseq+archs4'='#d9752b', 'manual'='#a13a8f')
    network_plot <- ggplot() +
        geom_shape(data=box_polygons, aes(x=x, y=y, group=id), fill='#f2f2f2', color='#aaaaaa', linewidth=1, radius=unit(4, 'mm')) +
        geom_text(data=box_dataframe, aes(x=(x0 + x1) / 2, y=y1 + 0.45, label=category), size=4.2, fontface='bold', color='#6e6e6e') +
        geom_segment(data=repression_dataframe, aes(x=x, y=y, xend=xend, yend=yend), color='#4a6fb5', linewidth=repression_linewidth, alpha=0.8,
                     arrow=arrow(angle=90, length=unit(ifelse(repression_mode == 'gene', 0.06, 0.12), 'inches'))) +
        geom_segment(data=segment_dataframe, aes(x=x, y=y, xend=xend, yend=yend), color='#b03a2e', linewidth=0.6, alpha=0.8) +
        geom_shape(data=hub_polygon, aes(x=x, y=y), fill='#faf3e3', color='#8a5a2b', linewidth=1, radius=unit(3, 'mm')) +
        annotate('text', x=0, y=0, label=FIGURE_HUB_LABEL, size=5, fontface='bold') +
        geom_point(data=node_dataframe, aes(x=x, y=y, color=provenance), shape=21, fill='#e3e3e3', size=7, stroke=1.2) +
        geom_text(data=node_dataframe, aes(x=x, y=y, label=gene), size=1.9, fontface='bold') +
        scale_color_manual(values=provenance_colors, name='Provenance') +
        coord_equal(clip='off') +
        labs(title=glue('Mesendoderm repressor network: {source} interactions, score >= {threshold}'),
             subtitle='Blue: loss of the gene upregulates mesendoderm/endoderm genes. Red: physical interaction. Boxes: curated categories') +
        theme_void() +
        theme(plot.title=element_text(face='bold'), legend.position='bottom', plot.margin=margin(10, 10, 10, 10), plot.background=element_rect(fill='white', color=NA))

    # Write
    x_range <- diff(range(c(box_dataframe$x0, box_dataframe$x1)))
    y_range <- diff(range(c(box_dataframe$y0, box_dataframe$y1))) + 1
    plot_width <- 15
    plot_height <- plot_width * y_range / x_range + 1.5
    ggsave(outfile, network_plot, width=plot_width, height=plot_height)

    # Export PNG
    ggsave(gsub('.pdf', '.png', outfile), network_plot, width=plot_width, height=plot_height, dpi=120)

    # Export Cytoscape XGMML, in both repression modes (whatever repression_mode the plot used), as -repression_gene.xgmml and -repression_category.xgmml
    # Both have the genes, the hub and the interaction edges. 'gene': one repression edge per gene. 'category': one node per category box
    # (a rectangle on the side of the box facing the hub, carrying the category name), with one repression edge each; Cytoscape has no boxes
    hub_dataframe <- data.frame(gene=FIGURE_HUB_LABEL, provenance='hub', category='hub')
    gene_coordinates <- node_dataframe %>% dplyr::select(gene, x, y)
    gene_colors <- setNames(as.list(provenance_colors[gene_dataframe$provenance]), gene_dataframe$gene)
    hub_shape <- setNames(list(list(type='ROUNDRECT', w=300, h=70)), FIGURE_HUB_LABEL)
    category_nodes <- box_dataframe %>% transmute(gene=category, provenance='category', category, x=(x0 + x1) / 2, y=ifelse(y0 > 0, y0, y1))
    for (mode in c('gene', 'category')) {
        if (mode == 'gene') {
            xgmml_genes <- bind_rows(gene_dataframe, hub_dataframe)
            xgmml_coordinates <- bind_rows(gene_coordinates, data.frame(gene=FIGURE_HUB_LABEL, x=0, y=0))
            xgmml_colors <- c(gene_colors, setNames(list('#faf3e3'), FIGURE_HUB_LABEL))
            xgmml_shapes <- hub_shape
            repression_edges <- data.frame(gene_a=gene_dataframe$gene, gene_b=FIGURE_HUB_LABEL, interaction='represses')
        } else {
            xgmml_genes <- bind_rows(gene_dataframe, hub_dataframe, category_nodes %>% dplyr::select(gene, provenance, category))
            xgmml_coordinates <- bind_rows(gene_coordinates, data.frame(gene=FIGURE_HUB_LABEL, x=0, y=0), category_nodes %>% dplyr::select(gene, x, y))
            xgmml_colors <- c(gene_colors, setNames(list('#faf3e3'), FIGURE_HUB_LABEL), setNames(as.list(rep('#d9d9d9', nrow(category_nodes))), category_nodes$gene))
            xgmml_shapes <- c(hub_shape, setNames(lapply(category_nodes$gene, function(x) list(type='ROUNDRECT', w=nchar(x) * 9 + 30, h=36)), category_nodes$gene))
            repression_edges <- data.frame(gene_a=category_nodes$gene, gene_b=FIGURE_HUB_LABEL, interaction='represses')
        }
        xgmml_edges <- bind_rows(edge_dataframe %>% mutate(interaction='pp'), repression_edges)
        write_network_xgmml(xgmml_genes, xgmml_edges, xgmml_coordinates, xgmml_colors, threshold, glue('Mesendoderm repressor network, {source} >= {threshold}, repression per {mode}'),
                            gsub('.pdf', glue('-repression_{mode}.xgmml'), outfile), node_shapes=xgmml_shapes)
    }

}

#######################################################
#######################################################
########## S7. Null-normalized gene scores
#######################################################
#######################################################

#############################################
########## 1. Gene sets with matched nulls
#############################################
# Real set plus STAGE_NULL_N same-size null sets, drawn from the other genes in the coefficients and matched on mean hESC TPM (STAGE_NULL_BINS
# quantile bins of the set's own genes)

get_hotspot_null_genesets <- function(infiles, outfile, additional_params) {

    # Read gene set
    set <- additional_params[1]
    set_genes <- fread(infiles[1])[gene_set == set]$gene_name

    # Read genes in the coefficients
    coefficient_genes <- rownames(qs::qread(infiles[2]))

    # Read hESC TPM, mean of the ESC samples, highest gene_id per symbol
    tpm_dataframe <- fread(infiles[3]) %>%
        filter(sample %in% c('ESC_1', 'ESC_2'), gene_name %in% coefficient_genes) %>%
        group_by(gene_id, gene_name) %>%
        summarize(tpm=mean(tpm), .groups='drop') %>%
        group_by(gene_name) %>%
        summarize(tpm=max(tpm), .groups='drop')

    # Split set and pool
    set_dataframe <- tpm_dataframe %>% filter(gene_name %in% set_genes)
    pool_dataframe <- tpm_dataframe %>% filter(!gene_name %in% set_genes)

    # Sample nulls
    breaks <- unique(quantile(log10(set_dataframe$tpm + 0.01), probs=seq(0, 1, length.out=STAGE_NULL_BINS + 1)))
    stratum_of <- function(dataframe) findInterval(log10(dataframe$tpm + 0.01), breaks[-c(1, length(breaks))])
    target_vec <- table(stratum_of(set_dataframe))
    strata <- split(pool_dataframe, stratum_of(pool_dataframe))
    set.seed(SEED)
    null_dataframe <- lapply(seq_len(STAGE_NULL_N), function(i) {
        lapply(names(target_vec), function(k) {
            stratum_dataframe <- strata[[k]]
            stratum_dataframe[sample(nrow(stratum_dataframe), min(target_vec[[k]], nrow(stratum_dataframe))), ]
        }) %>%
            bind_rows() %>%
            transmute(gene_name, gene_set=sprintf('Null_%s_%03d', set, i))
    }) %>%
        bind_rows()

    # Combine
    result_dataframe <- bind_rows(set_dataframe %>% transmute(gene_name, gene_set=set), null_dataframe)

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

# Real set plus its lineage_stage null sets (e.g. Mesendoderm-N85 and Null_Mesendoderm_001-N85, ...)

get_stage_null_genesets <- function(infiles, outfile, additional_params) {

    # Get set and null pattern
    set <- additional_params[1]
    null_pattern <- glue('^Null_{sub("-N[0-9]+$", "", set)}_[0-9]+-{sub(".*-", "", set)}$')

    # Read
    geneset_dataframe <- fread(infiles[1]) %>% filter(gene_set == set)
    null_dataframe <- fread(infiles[2]) %>% filter(grepl(null_pattern, gene_set))

    # Write
    fwrite(bind_rows(geneset_dataframe, null_dataframe), outfile, sep='\t')

}

#############################################
########## 2. Per-guide enrichment scores
#############################################
# Raw GSEA enrichment score (fgsea::calcGseaStat, no permutations) of every set, per guide, with the guide's own target gene left out of the
# ranking; guides are split into additional_params[2] chunks and this job scores chunk additional_params[1]

run_guide_es <- function(infiles, outfile, additional_params) {

    # Library
    require(fgsea)

    # Read coefficients, keeping guides (gene_number names)
    coefficient_matrix <- qs::qread(infiles[1])
    guides <- grep('_', colnames(coefficient_matrix), value=TRUE)

    # Get chunk
    chunk <- as.integer(additional_params[1])
    nr_chunks <- as.integer(additional_params[2])
    guides <- guides[ceiling(seq_along(guides) * nr_chunks / length(guides)) == chunk]

    # Read gene sets
    geneset_dataframe <- fread(infiles[2])
    genesets <- split(geneset_dataframe$gene_name, geneset_dataframe$gene_set)

    # Get scores
    result_dataframe <- lapply(guides, function(gRNA_id) {
        x <- coefficient_matrix[, gRNA_id]
        x <- x[!is.na(x) & names(x) != gsub('(.*?)_.*', '\\1', gRNA_id)]
        stats <- sort(x, decreasing=TRUE)
        lapply(names(genesets), function(gene_set) {
            positions <- sort(na.omit(match(genesets[[gene_set]], names(stats))))
            data.table(gRNA_id=gRNA_id, gene_set=gene_set, size=length(positions), ES=calcGseaStat(stats, positions, gseaParam=1))
        }) %>% bind_rows()
    }) %>% bind_rows()

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 3. Guide scores
#############################################
# Per guide: real-set ES, mean and SD of the null-set ES, z, and the fraction of null sets scoring at least as high

get_guide_scores <- function(infiles, outfile) {

    # Read
    es_dataframe <- lapply(infiles, fread) %>% bind_rows() %>% mutate(is_null=grepl('^Null_', gene_set))

    # Get scores
    result_dataframe <- es_dataframe %>%
        filter(!is_null) %>%
        select(gRNA_id, gene_set, size, ES) %>%
        left_join(es_dataframe %>%
                      filter(is_null) %>%
                      group_by(gRNA_id) %>%
                      summarize(nr_null=n(), null_mean=mean(ES), null_sd=sd(ES), null_es=list(ES), .groups='drop'),
                  by='gRNA_id') %>%
        mutate(z=(ES - null_mean) / null_sd,
               null_fraction_above=mapply(function(es, null_es) mean(null_es >= es), ES, null_es),
               gene_name=gsub('(.*?)_.*', '\\1', gRNA_id)) %>%
        select(gRNA_id, gene_name, gene_set, size, ES, nr_null, null_mean, null_sd, z, null_fraction_above) %>%
        arrange(desc(z))

    # Write
    fwrite(result_dataframe, outfile, sep='\t')

}

#############################################
########## 4. Gene scores
#############################################
# Second-best guide z per target gene (genes with >= 2 guides, target >= additional_params[1] TPM in both ESC samples). Null: guide z values
# shuffled across guides additional_params[2] times, keeping each gene's number of guides; empirical p against the null second-best z of genes
# with the same number of guides, BH across genes. Null quantiles per number of guides are written alongside

get_gene_scores <- function(infiles, outfile, additional_params) {

    # Parameters
    min_tpm <- as.numeric(additional_params[1])
    nr_permutations <- as.integer(additional_params[2])

    # Read expressed genes: any gene_id of the symbol at >= min_tpm in both ESC samples
    expressed_genes <- fread(infiles[2]) %>%
        filter(sample %in% c('ESC_1', 'ESC_2')) %>%
        group_by(gene_id, gene_name) %>%
        summarize(min_tpm=min(tpm), .groups='drop') %>%
        filter(min_tpm >= !!min_tpm) %>%
        pull(gene_name) %>%
        unique()

    # Read guide scores
    guide_dataframe <- fread(infiles[1]) %>%
        filter(gene_name %in% expressed_genes, !is.na(z)) %>%
        group_by(gene_name) %>%
        filter(n() >= 2) %>%
        ungroup() %>%
        arrange(gene_name)

    # Second-best z per gene, from z ordered within genes
    second_best <- function(gene_index, z) {
        o <- order(gene_index, -z)
        starts <- match(unique(gene_index[o]), gene_index[o])
        z[o][starts + 1]
    }
    gene_index <- as.integer(factor(guide_dataframe$gene_name))
    nr_guides_vec <- as.vector(table(gene_index))

    # Get gene scores
    gene_dataframe <- guide_dataframe %>%
        group_by(gene_name) %>%
        arrange(desc(z), .by_group=TRUE) %>%
        summarize(nr_guides=n(), second_best_z=z[2], best_z=z[1], median_z=median(z), nr_guides_z2=sum(z >= 2),
                  guides=paste(glue('{gRNA_id}:{round(z, 2)}'), collapse=', '), .groups='drop')

    # Permute
    set.seed(SEED)
    null_dataframe <- lapply(seq_len(nr_permutations), function(i) {
        data.table(nr_guides=nr_guides_vec, second_best_z=second_best(gene_index, sample(guide_dataframe$z)))
    }) %>% bind_rows()

    # Get empirical p per number of guides
    null_list <- split(null_dataframe$second_best_z, null_dataframe$nr_guides)
    gene_dataframe <- gene_dataframe %>%
        mutate(pval=mapply(function(z, k) (1 + sum(null_list[[as.character(k)]] >= z)) / (1 + length(null_list[[as.character(k)]])), second_best_z, nr_guides),
               padj=p.adjust(pval, method='BH')) %>%
        arrange(pval, desc(second_best_z))

    # Get null quantiles
    quantile_dataframe <- null_dataframe %>%
        group_by(nr_guides) %>%
        summarize(nr_genes=n() / nr_permutations, q50=quantile(second_best_z, 0.5), q95=quantile(second_best_z, 0.95),
                  q99=quantile(second_best_z, 0.99), q999=quantile(second_best_z, 0.999), .groups='drop')

    # Write
    fwrite(gene_dataframe, outfile, sep='\t')
    fwrite(quantile_dataframe, gsub('gene_scores.tsv', 'null_quantiles.tsv', outfile), sep='\t')

}

#######################################################
#######################################################
########## S.
#######################################################
#######################################################

#############################################
########## . 
#############################################