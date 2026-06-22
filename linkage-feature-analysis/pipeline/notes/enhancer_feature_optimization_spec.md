# Spec: Optimizing enhancer-metadata weights for TF regulatory-target prediction

## Goal
Learn a weighting of enhancer/link metadata features that defines TF→gene links such that
each TF's predicted target genes are **maximally differentially enriched** in that TF's
knockdown DEGs (vs non-differential genes from that same TF - to start - maybe do top/bottom 500 versus the 30-70th percentile middle).

No true labels. Weak/distant supervision from KD DEGs (known to be contaminated with
secondary effects — real targets are assumed enriched among DEGs but not equal to them).

## Approach (chosen)
Derivative-free optimization (CMA-ES) over a linear feature-weight vector θ, with **soft**
enhancer selection (sigmoid) so the objective is continuous, scored against a **differential**
(TF-specific contrastive) enrichment metric.

Decided against: deep MIL, EM, hard thresholds (piecewise-constant objective — kills the
optimizer). Start simple; escalate only if held-out signal justifies it.

## Model
```
x                = [1, feat_1, ..., feat_k]        # per-candidate feature vec, z-scored, leading bias term
enhancer_weight  = sigmoid(θ · x)                  # soft inclusion, 0..1
target_strength(TF, g) = Σ_j sigmoid(θ · x_j)      # sum over TF's bound enhancers j linking to gene g
                         # (alt: logsumexp_j if "one dominant enhancer" fits biology better)
```
- θ_0 (bias) controls overall permissiveness (how many enhancers count) separately from which
  features matter — keep it.
- θ magnitude controls sigmoid hardness (small ≈ graded, large ≈ near-binary). Let CMA-ES find it.

## Objective
```
per TF: rank genes by target_strength(TF, ·)
        positives = DEGs_TF
        negatives = genes that are DEG for OTHER TFs but NOT this one   # specificity contrast
        J_TF = AUPRC(ranking, positives vs negatives)                   # or soft log-odds-ratio
J(θ) = mean_TF J_TF
```
- AUPRC: positives sparse, top of ranking is what matters, not recall.
- The differential/contrastive negatives are the single most important design choice — without
  them θ learns "generically DE-prone gene" (expression level, gene length) instead of regulation.

## CMA-ES loop
```python
import cma, numpy as np
def J(theta):
    s = 1/(1+np.exp(-(X @ theta)))      # per-candidate weight
    # segment-sum s by (tf_id, gene_id) -> target_strength
    # per TF: rank genes, AUPRC vs other-TF-DEG negatives
    return mean_over_TFs
es = cma.CMAEvolutionStrategy(theta0, sigma0)   # pip install cma
es.optimize(lambda t: -J(t))                    # pycma minimizes -> negate
theta_star = es.result.xbest
```
~10–50 dims, few hundred iterations. Each eval recomputes scores over all candidates, so
precompute ALL indexing before the loop — inside the loop: `X @ theta` -> segment-logsumexp/sum
-> AUPRC. No joins, no pandas in the loop.

## Data formats to prepare
1. **Candidates** — one row per (TF, gene, link), pre-composed from ChIP × links:
   - 2D float array `X` (n_candidates × k+1), features z-scored, leading bias column of 1s
   - parallel arrays `tf_id`, `gene_id` (same length as X rows)
   - store parquet/npy, not live pandas
2. **DEG labels** — long format `tf_id | gene_id`, loaded as `dict[tf_id -> set(gene_id)]`
3. **TF split** — `tf_id | split(train/test)`; hold out WHOLE TFs, not genes
4. **Precomputed indices** (not files):
   - `tf -> row indices in X`
   - per TF: `gene -> its candidate rows` (for the pool)
   - per TF: positives / negatives sets

## Prep gotchas
- **Gene universe per TF** = genes reachable via that TF's ChIP+links. Genes with no candidate
  link can't be scored — exclude from both positives and negatives (don't punish θ for the
  unreachable).
- **One gene namespace everywhere** (Ensembl IDs, not mixed symbols).
- Match cell type / assay between ChIP and KD where possible.

## Validation
- Report J on held-out TFs vs a θ=uniform baseline. If it doesn't beat baseline, signal isn't
  there — model complexity won't fix it.
- Inspect θ* sign/magnitude per feature = the deliverable "valuation of metadata."
- Orthogonal check: CRISPRi enhancer screens, eQTL, curated TF–target DBs (training signal is
  somewhat circular).
- Contamination is expected: direct targets are the binding-explained subset of DEGs. Don't
  penalize unexplained DEGs hard.

## First code tasks
1. Build candidate table (compose ChIP × links), z-score, add bias column -> X + id arrays.
2. Build DEG dict + TF split + per-TF positive/negative sets over the reachable gene universe.
3. Precompute segment indices for fast per-(TF,gene) pooling.
4. Implement J(θ): segment-sum/logsumexp + per-TF AUPRC, vectorized.
5. Wire pycma, optimize, dump θ*, plot held-out J vs uniform baseline.
