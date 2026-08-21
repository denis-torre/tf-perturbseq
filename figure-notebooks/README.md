# Figure Notebooks

One notebook per figure. Rendered PDFs live alongside each notebook on disk
but are not tracked here — pull them from `figure-notebooks/<topic>/...`
directly, or see the notebook's own output cell.

Notebooks are created via the `figure-notebook` Claude Code skill
(`~/.claude/skills/figure-notebook/SKILL.md`), which also keeps this index
up to date.

## regression

| Date | Notebook | Description |
|---|---|---|
| 2026-08-20_01 | [2026_08_20_01_perturbed_tf_tpm_distribution](regression/2026_08_20_01_perturbed_tf_tpm_distribution/2026_08_20_01_perturbed_tf_tpm_distribution.ipynb) | Distribution of average TPM (across replicates) for all TF genes targeted by the perturb-seq gRNA panel, across each ESC→DE timecourse timepoint |
| 2026-08-20_02 | [2026_08_20_02_perturbed_tf_tpm_ecdf_es0h_de72h](regression/2026_08_20_02_perturbed_tf_tpm_ecdf_es0h_de72h/2026_08_20_02_perturbed_tf_tpm_ecdf_es0h_de72h.ipynb) | ECDF of average TPM for perturbed TF genes, ES_0h vs DE_72h, with % below 1 and 10 TPM marked |
| 2026-08-20_03 | [2026_08_20_03_on_target_rank_distribution](regression/2026_08_20_03_on_target_rank_distribution/2026_08_20_03_on_target_rank_distribution.ipynb) | On-target knockdown rank distribution — for each gRNA, percentile rank of its own target gene among all genes by regression coefficient |
| 2026-08-20_04 | [2026_08_20_04_active_vs_inactive_guide_tpm](regression/2026_08_20_04_active_vs_inactive_guide_tpm/2026_08_20_04_active_vs_inactive_guide_tpm.ipynb) | TPM of genes with active vs inactive guides, matched per cell type (ES vs ES, DE vs DE), with Wilcoxon test |

## active_guides

| Date | Notebook | Description |
|---|---|---|
| 2026-08-20_01 | [2026_08_20_01_active_grna_gene_overlap_venn](active_guides/2026_08_20_01_active_grna_gene_overlap_venn/2026_08_20_01_active_grna_gene_overlap_venn.ipynb) | Euler diagrams of active-guide overlap between ES and DE, at gRNA level and at gene level (threshold=1.5) |

## guide_depletion

| Date | Notebook | Description |
|---|---|---|
| 2026-08-20_01 | [2026_08_20_01_es_de_depletion_overview](guide_depletion/2026_08_20_01_es_de_depletion_overview/2026_08_20_01_es_de_depletion_overview.ipynb) | Extended Data Fig. 2a — volcano, top-20 waterfall, and ES-vs-DE consistency scatter of MAGeCK-RRA negative-selection (guide depletion) results per stage; olfactory receptor genes excluded (separate infection batch, not comparable to control library) |
| 2026-08-20_02 | [2026_08_20_02_depleted_gene_overlap](guide_depletion/2026_08_20_02_depleted_gene_overlap/2026_08_20_02_depleted_gene_overlap.ipynb) | Extended Data Fig. 2b — Euler diagram, exact-count bar chart, and hypergeometric enrichment test for significantly depleted (MAGeCK neg\|fdr < 0.05) gene overlap between ES and DE; olfactory receptor genes excluded (separate infection batch, not comparable to control library) |
| 2026-08-20_03 | [2026_08_20_03_depleted_gene_enrichment](guide_depletion/2026_08_20_03_depleted_gene_enrichment/2026_08_20_03_depleted_gene_enrichment.ipynb) | Extended Data Fig. 2c — gprofiler2::gost() GO:BP/KEGG/REAC enrichment (custom_annotated background = screened universe, padj=0.05 threshold marked on all plots), a source-split bar chart (GO:BP-only / REAC-only, top 15 each), and a hypothesis-driven Fisher's exact test for depleted-gene cell-cycle (GO:0007049) enrichment; olfactory receptor genes excluded via a 1-or-2-letter-subfamily-code regex (99 genes; separate infection batch, not comparable to control library); writes both the 52-gene depleted-gene list and the full 119-row enrichment results table to TSVs alongside the notebook |
| 2026-08-20_04 | [2026_08_20_04_depleted_gene_essentiality](guide_depletion/2026_08_20_04_depleted_gene_essentiality/2026_08_20_04_depleted_gene_essentiality.ipynb) | Extended Data Fig. 2d — DepMap Chronos essentiality of significantly depleted (MAGeCK neg\|fdr < 0.05 in ES or DE) vs. non-depleted genes: violin+boxplot, ECDF (Wilcoxon + KS), and quasirandom strip plots; olfactory receptor genes excluded (separate infection batch, not comparable to control library) |

## esc_de_differentiation

All notebooks in this topic use the `top300` mfuzz gene-set parameterization
(`ESC_DE-gene_clustering_data_var0.3_k7_top300_{ES,DE}`) for the M2-M7
developmental modules — verified to reproduce the manuscript's stated
GSEA directions (e.g. SOX17 vs. M7) more faithfully than the initially-used
`top500` parameterization.

| Date | Notebook | Description |
|---|---|---|
| 2026-08-21_01 | [2026_08_21_01_module_gene_detection](esc_de_differentiation/2026_08_21_01_module_gene_detection/2026_08_21_01_module_gene_detection.ipynb) | Extended Data Fig. 3a — % and raw counts of each developmental module's (M2-M7, mfuzz k=7 clustering) genes detected in the Perturb-seq regression, plus bulk TPM ECDF for detected vs. not-detected module genes |
| 2026-08-21_02 | [2026_08_21_02_m7_perturbation_ranking](esc_de_differentiation/2026_08_21_02_m7_perturbation_ranking/2026_08_21_02_m7_perturbation_ranking.ipynb) | Extended Data Fig. 3b-c — full-screen extension of Fig. 2c's top-10 M7 up/down perturbations across all 257 active DE gRNAs: volcano (NES vs -log10 padj), gene-level top-15/15 waterfall, and per-gRNA boxplots for the named Fig. 2c genes |
| 2026-08-21_03 | [2026_08_21_03_m7_upregulators_detail](esc_de_differentiation/2026_08_21_03_m7_upregulators_detail/2026_08_21_03_m7_upregulators_detail.ipynb) | Extended Data Fig. 3d — detail view of the four M7-upregulating perturbations (SMAD5, SOX11, DR1, SOX4): per-gene M7 NES boxplot, six-module (M2-M7) NES profile per gene (all four show a dip-then-rise pattern: up at M2, down at M3-M4, up again at M6-M7), and their M7 NES in context of the full active-gRNA screen distribution |
| 2026-08-21_04 | [2026_08_21_04_six_module_profile_heatmap](esc_de_differentiation/2026_08_21_04_six_module_profile_heatmap/2026_08_21_04_six_module_profile_heatmap.ipynb) | Extended Data Fig. 3e — six-module (M2-M7) NES profile of the top 30 M7-downregulating perturbations (clustered heatmap, category-colored trajectory plot, and small-multiples bar chart for the Fig. 2d named genes); all three manuscript-described response groups (A: ARID1A/SMARCC1/SMAD3/4/FOXH1/MIXL1, B: SETDB1/GRHL2/KLF10, C: SOX17) now hold cleanly |
| 2026-08-21_05 | [2026_08_21_05_grna_consistency](esc_de_differentiation/2026_08_21_05_grna_consistency/2026_08_21_05_grna_consistency.ipynb) | Extended Data Fig. 3f — within-gene cross-gRNA consistency of 6-module (M2-M7) NES profiles across all 94 genes with 2+ active DE gRNAs: pairwise scatter (SMAD3/SMAD4 + 6 least/most consistent genes), ranked consistency bar chart, and gRNA x module heatmap; SMAD4 shows genuinely low consistency as the manuscript states, SMAD3 does not |
| 2026-08-21_06 | [2026_08_21_06_pca_module_profiles](esc_de_differentiation/2026_08_21_06_pca_module_profiles/2026_08_21_06_pca_module_profiles.ipynb) | Extended Data Fig. 3g-i — PCA of per-TF 6-module (M2-M7) GSEA-NES profiles for significant M7-downregulator perturbations: scree plot (PC1=55.6% variance), PC1-PC2 embedding (SOX17 now the single most extreme positive-PC1 gene; ARID1A/SMARCC1 anchor the negative extreme; GRHL2 no longer clears the significance filter under top300), and PC1 loadings by module |
