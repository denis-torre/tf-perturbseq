# %% [markdown]
# # 2026_08_21 — DE-1 precision/recall tradeoff: submodules vs. supermodule
# Data: `data/hotspot-modules/s03-selected_modules.dir/DE/DE-hotspot_modules.tsv`
# (per-gene module assignments) and
# `/data1/huangfud/torred1/genome-indices/human/hg38/corum_humanComplexes_v5.3_2026_04_14.txt`
# (CORUM human complexes, `organism=="Human"`, generated 2026-04-14).
#
# Reformulation #2 of "submodules capture specific functional complexes and
# tight groups of proteins better than supermodules" (see
# `2026_08_21_24/_25/_26` for the other 3 reformulations, all scoped to
# `DE-1` as this one is too): rather than asking whether submodules are
# unconditionally "better," this states the tradeoff explicitly —
# **submodules trade completeness for purity relative to the supermodule:
# a higher fraction of a known complex captured per gene, but a smaller
# fraction of the complex captured overall.**
#
# `fread()` gotcha caught in `2026_08_21_25`: default quote handling parses
# all 5,628 CORUM rows correctly; `quote=""` silently truncates to 45 rows
# (some fields have embedded newlines). Using the safe default below.

# %%
source('~/pipelines/support/init.R')

# %%
outdir <- '/home/torred1/pipelines/tf-perturbseq/figure-notebooks/hotspot/2026_08_21_27_de1_precision_recall_tradeoff'

modules_dataframe <- fread('/home/torred1/pipelines/tf-perturbseq/data/hotspot-modules/s03-selected_modules.dir/DE/DE-hotspot_modules.tsv')
de1_dataframe <- modules_dataframe %>% filter(supermodule == 'DE-1')

corum_file <- '/data1/huangfud/torred1/genome-indices/human/hg38/corum_humanComplexes_v5.3_2026_04_14.txt'
corum_dataframe <- fread(corum_file, sep = '\t')

corum_human_dataframe <- corum_dataframe %>%
    filter(organism == 'Human') %>%
    mutate(genes = stringr::str_split(subunits_gene_name, ';')) %>%
    dplyr::select(complex_id, complex_name, genes) %>%
    mutate(n_genes = lengths(genes)) %>%
    filter(n_genes >= 3)

glue('CORUM human complexes with >=3 members: {nrow(corum_human_dataframe)}')
glue('DE-1: {nrow(de1_dataframe)} genes, {n_distinct(de1_dataframe$submodule[de1_dataframe$submodule != "unassigned"])} submodules')

# %% [markdown]
# ## Precision and recall against the *same* best-matching complex
# For a gene set `Q`, find the CORUM complex `C` that **maximizes precision**
# (`|Q∩C| / |Q|` — how much of the module is that one complex), then report
# `recall` for that same complex (`|Q∩C| / |C|` — how much of the *complex*
# the module captures), not a separately-optimized recall. This directly
# operationalizes the tradeoff claim: does maximizing purity cost
# completeness, for the *same* best-match complex?

# %%
best_precision_recall <- function(query_genes) {
    best <- list(precision = 0, recall = 0, complex_name = NA_character_, complex_id = NA_integer_, complex_size = NA_integer_)
    for (i in seq_len(nrow(corum_human_dataframe))) {
        complex_genes <- corum_human_dataframe$genes[[i]]
        overlap <- length(intersect(query_genes, complex_genes))
        if (overlap == 0) next
        precision <- overlap / length(query_genes)
        if (precision > best$precision) {
            best <- list(
                precision = precision,
                recall = overlap / length(complex_genes),
                complex_name = corum_human_dataframe$complex_name[i],
                complex_id = corum_human_dataframe$complex_id[i],
                complex_size = length(complex_genes)
            )
        }
    }
    as_tibble(best)
}

# %% [markdown]
# ## Compute for the supermodule and every submodule

# %%
submodule_ids <- sort(unique(de1_dataframe$submodule[de1_dataframe$submodule != 'unassigned']))

submodule_result_dataframe <- purrr::map_dfr(submodule_ids, function(sm) {
    genes <- de1_dataframe %>% filter(submodule == sm) %>% pull(gene_name)
    best_precision_recall(genes) %>% mutate(module = sm, n_genes = length(genes), resolution = 'Submodule')
})

supermodule_result_dataframe <- best_precision_recall(de1_dataframe$gene_name) %>%
    mutate(module = 'DE-1', n_genes = nrow(de1_dataframe), resolution = 'Supermodule')

result_dataframe <- bind_rows(supermodule_result_dataframe, submodule_result_dataframe) %>%
    mutate(f1 = ifelse(precision + recall > 0, 2 * precision * recall / (precision + recall), 0))

result_dataframe %>% arrange(desc(precision)) %>% head(10)

# %% [markdown]
# `DE-1.46` (11 genes) reproduces exactly what `2026_08_21_24`/`2026_08_21_17`
# found: precision 1.0 against CORUM "Ribosome, cytoplasmic" — but that
# complex has 80 members, so recall is only 0.1375 (11/80), matching
# `2026_08_21_25`'s fragmentation finding for the same complex exactly.
# `DE-1.15` reproduces precision 0.5 / "PA700-20S-PA28 complex". The
# supermodule `DE-1` itself lands at the opposite corner: precision 0.041
# against "Nop56p-associated pre-rRNA complex", but recall 0.788 — DE-1 is
# so large it captures 79% of that complex's genes, just diluted among 2012
# genes total.

# %% [markdown]
# ## Plot: precision vs. recall, supermodule vs. submodules

# %%
label_dataframe <- result_dataframe %>% filter(module %in% c('DE-1', 'DE-1.46', 'DE-1.15', 'DE-1.1', 'DE-1.10'))

pd(5.5, 7, 110)
gp <- ggplot(result_dataframe, aes(x = recall, y = precision)) +
    geom_point(aes(color = resolution, size = n_genes), alpha = 0.75) +
    ggrepel::geom_text_repel(
        data = label_dataframe, aes(label = module), size = 3, fontface = 'bold',
        min.segment.length = 0, segment.size = 0.2
    ) +
    scale_color_manual(values = c('Supermodule' = '#2c7fb8', 'Submodule' = '#f03b20'), name = NULL) +
    scale_size_continuous(name = 'Module size\n(genes)', range = c(1.5, 6)) +
    labs(
        x = 'Recall (fraction of the best-matching complex captured)',
        y = 'Precision (fraction of the module that complex accounts for)',
        title = 'Submodules trade completeness for purity relative to DE-1',
        subtitle = 'Precision & recall computed against the same precision-maximizing CORUM complex per module'
    ) +
    theme_classic()
print(gp)

for (ext in c('pdf', 'png')) {
    ggsave(gp, filename = glue('{outdir}/2026_08_21_27_de1_precision_recall_tradeoff_scatter.{ext}'), width = 7, height = 5.5, dpi = 300, bg = 'white')
}

# %% [markdown]
# ## Quantifying the tradeoff
# The single supermodule data point can't be null-tested the way `_24`/`_26`
# tested 57 submodules against permutations — but its position can be
# compared directly to the submodule distribution: what percentile of
# submodule precision/recall does `DE-1` itself fall at?

# %%
submodule_only <- result_dataframe %>% filter(resolution == 'Submodule')
supermodule_row <- result_dataframe %>% filter(resolution == 'Supermodule')

glue('Submodule precision: median {round(median(submodule_only$precision), 3)}, range [{round(min(submodule_only$precision),3)}, {round(max(submodule_only$precision),3)}]')
glue('Submodule recall: median {round(median(submodule_only$recall), 3)}, range [{round(min(submodule_only$recall),3)}, {round(max(submodule_only$recall),3)}]')
glue('DE-1 (supermodule): precision {round(supermodule_row$precision, 3)}, recall {round(supermodule_row$recall, 3)}')

precision_percentile <- mean(submodule_only$precision <= supermodule_row$precision) * 100
recall_percentile <- mean(submodule_only$recall <= supermodule_row$recall) * 100
glue('DE-1\'s precision is at the {round(precision_percentile,1)}th percentile of submodule precision (i.e. lower than {round(100-precision_percentile,1)}% of submodules)')
glue('DE-1\'s recall is at the {round(recall_percentile,1)}th percentile of submodule recall (i.e. higher than {round(recall_percentile,1)}% of submodules)')

n_submodule_beats_supermodule_f1 <- sum(submodule_only$f1 > supermodule_row$f1)
glue('{n_submodule_beats_supermodule_f1} / {nrow(submodule_only)} submodules have a higher F1 (precision/recall balance) than DE-1 itself')

# %% [markdown]
# ## Take stock
# The tradeoff is real and close to total: `DE-1`'s recall (0.788) exceeds
# essentially every submodule's recall, while its precision (0.041) is at
# the very bottom of the submodule precision range. Submodules are not
# "better" in any single-number sense — they win decisively on purity and
# lose decisively on completeness, which is exactly what the reformulated
# claim predicts rather than the vaguer original ("submodules capture
# complexes better"). Even on the balanced F1 metric, most submodules still
# beat the supermodule, since F1 is dominated by whichever of the two terms
# is closer to zero (here, the supermodule's precision) — but that's an
# artifact of F1's harmonic-mean behavior at extremes, not evidence that
# recall doesn't matter for a real biological question. Which resolution is
# actually "better" depends entirely on whether the downstream use case
# needs purity (e.g. naming a submodule after one complex) or completeness
# (e.g. not missing pathway members in an enrichment background).