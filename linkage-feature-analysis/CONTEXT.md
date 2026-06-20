# Linkage Feature Analysis — Context Summary

## The Core Problem

We are trying to understand what makes a TF's ChIP-seq binding sites predictive of
which genes will be differentially expressed (DE) when that TF is perturbed in
perturbseq. The TF has ChIP peaks; those peaks overlap ATAC peaks; those ATAC peaks
are linked to genes via multiome or distance; we want to know which of those links
are "essential" (actually mediating regulation) vs. noise.

The current pipeline tests Fisher enrichment: do genes near TF binding sites show up
more often than expected in the perturbseq DE gene sets? But most features tested so
far give OR < 1 or uninformative results, suggesting the link sets are too broad and
mostly noise.

---

## Pipeline Structure

**Repo:** `tf-perturbseq`, subpipeline `linkage-feature-analysis`

**Inputs (from tf-database pipeline):**
- `tf-perturbseq.db` — SQLite DB with all data
- `TF_binding-merged-dataset_table.tsv` — one row per ChIP dataset
- `DE-grna_table.tsv` — one row per gRNA (active/inactive flag)
- `DE-de_results.tsv.gz` — full perturbseq DE results

**Key DB tables:**
- `tf_peaks` — ChIP-seq peaks per dataset
- `gene_tss_table` — TSS positions
- `atac_tf_overlaps` — which ATAC peaks overlap each TF peak
- `multiome_atac_overlaps` — ATAC peak → gene links with `distance_to_tss`
- `peak_gene_correlation` — ATAC peak → gene Pearson correlation
- `ptm_dataset_table` — PTM ChIP datasets (`dataset`, `ptm_name`, `source`)
- `ptm_atac_links` — which ATAC peaks overlap each PTM dataset

**Pipeline steps (Ruffus, LSF):**

```
S1  getPerturbseqGenesets       → s01-perturbseq_genesets.dir/{tf}-perturbseq_genesets.tsv.gz
                                  top 500 up/down/abs DE genes per gRNA per TF

S2a getBindingGenesetsCategorical → s02-binding_genesets.dir/01-categorical/
                                    binary gene sets: multiome (yes/no) + one set per PTM dataset
                                    gene assignment via multiome links; PTM = filter on ATAC peaks

S2b getBindingGenesetsContinuous  → s02-binding_genesets.dir/02-continuous/
                                    threshold-swept: distance_0/1000/5000/10000 (GRanges)
                                                     correlation_0.3→0.9 (peak_gene_correlation)

S2c getBindingGenesetsCombined    → s02-binding_genesets.dir/03-combined/
                                    all pairwise intersections of categorical × continuous
                                    (e.g. multiome+correlation_0.3, h3k27ac+distance_1000)

S3  computeEnrichment           → s03-enrichment.dir/01-split/{dataset_id}-{tf}-enrichment.tsv.gz
                                  Fisher test: perturbseq gene sets vs. all binding strategies
                                  n_background = total unique genes in binding universe

S4  mergeEnrichment             → s03-enrichment.dir/02-merged/ESC_DE-enrichment.tsv.gz
```

**R script:** `pipeline/scripts/linkage-feature-analysis.R`
**Python pipeline:** `pipeline/pipeline-linkage-feature-analysis.py`

---

## Key Design Decisions and Bugs Fixed

**Categorical gene sets use multiome for gene assignment throughout.** For PTM
strategies (h3k27ac, etc.), the gene set = genes with multiome links to ATAC peaks
that overlap TF peaks AND are PTM-positive. This makes all categorical strategies
comparable. PTM strategies are labeled by the `dataset` column (not `ptm_name`) so
all PTM datasets are covered, not just H3K27ac/H3K4me3.

**OR=0 bug:** `n_background` was computed from the pre-filtered top-500 perturbseq
genes (~1500 unique genes max), while chip sets can have 5000–15000 genes. This made
`d = n_background - n_grna_set - n_chip_set + a` go negative, clamped to 0, giving
OR = a×0 / (b×c_) = 0. Fixed by using `length(tss_present_genes)` (all unique genes
in the binding universe) as the background.

**Current results are not great.** Categorical strategies (multiome, h3k27ac) show
OR < 1 because the gene sets are too large (12k+ genes / 16k background — most
perturbseq genes are already in the target set by chance). Correlation strategies at
high thresholds (0.8–0.9) show OR ~1.1–1.4 with marginal significance.

---

## Conceptual Pivot: The Real Problem

Fisher enrichment on binary gene sets is the wrong tool for this question. The
fundamental issue is:

> Most peak-gene links are noise. A few are essential. What features discriminate
> essential links from non-essential ones?

The enrichment framework conflates two things: (1) whether a peak is regulatory, and
(2) whether the link from that peak to a specific gene is functional. Both matter and
may have different feature profiles.

Mental model to keep:
- **Peak-level features:** Does this ATAC peak have the right chromatin context to
  be regulatory at all? (PTMs, signal strength, motif score, peak width)
- **Link-level features:** Given a regulatory peak, does it actually drive this gene?
  (distance, correlation, multiome specificity)
- **TF specificity:** Different TFs may rely on different features — pioneer factors
  may not care about H3K27ac; others may require it.

---

## Proposed Strategies (Brainstorm, Session 1)

### Already proposed and dismissed
- **#2 (regularized regression on gene sets):** tried, not good — the gene-set framing
  loses too much resolution.

### Promising approaches

**Link-level discriminant model** *(modeling-based, high priority)*
Build a row per (TF ChIP peak, ATAC peak, gene) triplet. Label = 1 if gene is DE upon
TF perturbation. Feature columns: distance to TSS, peak-gene correlation, H3K27ac
overlap, H3K4me3 overlap, multiome present, ATAC signal, number of TF peaks on this
ATAC peak, number of genes linked to this ATAC peak ("promiscuity"). Fit elastic net
logistic regression. Coefficients = feature importances.

**Promiscuity as a noise filter** *(fast, diagnostic)*
Noisy links likely involve high-degree nodes in the peak-gene graph (one ATAC peak
linked to 50 genes, or one gene linked to 200 peaks). Link specificity =
`1 / sqrt(peak_degree × gene_degree)`. Test whether specificity alone explains the
OR < 1 pattern in categorical strategies.

**Peak-centric activity profiling** *(separates peak quality from link quality)*
Label each ATAC peak as "active" if any linked gene is DE for the TF. Then model
peak-level features (PTMs, signal, width, motif) to predict peak activity. This
answers "what makes a peak regulatory?" independently of which gene it drives.

**TF regulatory archetype discovery** *(preserves TF specificity)*
Fit a separate link-level model per TF, compare coefficient vectors. TFs cluster into
archetypes (pioneer vs. non-pioneer, H3K27ac-dependent vs. not). Also run in reverse:
for each feature, rank TFs by how much that feature improves their model — maps which
marks matter for which TFs.

**Data-driven chromatin context clustering** *(unsupervised peak side, supervised TF side)*
Cluster ATAC peaks by their full PTM profile across all datasets (no assumptions about
which marks matter). For each TF, test which chromatin state clusters are enriched for
active peaks. Result: TF × chromatin-state enrichment matrix. Reveals TF-specific
preferred chromatin contexts and may surface marks not explicitly tested.

**Cross-TF feature consistency** *(validates universality)*
For each feature, compute discriminant power (AUROC) per TF separately. Features with
high mean and low variance across TFs are universal essential-link markers. High mean
but high variance = TF-specific biology worth investigating separately.

---

## Next Steps (not yet implemented)

- Implement the link-level discriminant model (build the feature table from DB)
- Run promiscuity analysis on existing data (fast sanity check)
- Decide on peak-centric vs. link-centric as the primary framing going forward
