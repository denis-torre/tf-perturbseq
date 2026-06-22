#################################################################
#################################################################
############### linkage-feature-analysis - Python Support ############
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

#############################################
########## 1. Load libraries
#############################################
##### 1. Python modules #####
import pandas as pd
import numpy as np

##### 2. Custom modules #####
# Pipeline running

#############################################
########## 2. General Setup
#############################################
##### 1. Variables #####

#######################################################
#######################################################
########## S4. CMA-ES Feature Optimization
#######################################################
#######################################################

#############################################
########## 1. Build candidate table
#############################################

def build_candidate_table(infiles, outfile):

    import sqlite3
    import pickle
    import os

    db_file            = infiles[0]
    grna_table_file    = infiles[1]
    de_results_file    = infiles[2]
    dataset_table_file = infiles[3]

    outdir      = os.path.dirname(outfile)
    labels_file = os.path.join(outdir, 'labels.pkl')

    # Load metadata
    grna_table    = pd.read_csv(grna_table_file, sep='\t')
    dataset_table = pd.read_csv(dataset_table_file, sep='\t')

    active_tfs      = set(grna_table.loc[grna_table['active'] == 1, 'gene_name'].str.upper())
    active_tf_names = {r['gene_name'].upper(): r['gene_name']
                       for _, r in grna_table[grna_table['active'] == 1].iterrows()}
    all_tf_table    = dataset_table[dataset_table['tf_gene_name'].str.upper().isin(active_tfs)].copy()
    active_dataset_ids = sorted(all_tf_table['dataset_id'].astype(int).unique().tolist())

    ds_to_tf = {int(row['dataset_id']): active_tf_names[row['tf_gene_name'].upper()]
                for _, row in all_tf_table.iterrows()
                if row['tf_gene_name'].upper() in active_tf_names}

    # Load multiome and peak-gene correlation tables into memory (both small enough)
    con = sqlite3.connect(db_file)
    print('Loading multiome_atac_overlaps...', flush=True)
    multiome_df = pd.read_sql_query(
        'SELECT atac_peak_id, gene_id, z, padj, boot_basic_padj, '
        '       distance_to_tss, link_type, cell_type '
        'FROM multiome_atac_overlaps', con
    )
    print(f'  {len(multiome_df):,} rows', flush=True)

    print('Loading peak_gene_correlation...', flush=True)
    pgc_df = pd.read_sql_query(
        'SELECT atac_peak_id, gene_id, correlation FROM peak_gene_correlation', con
    )
    print(f'  {len(pgc_df):,} rows', flush=True)

    print('Loading PTM-ATAC links...', flush=True)
    ptm_df = pd.read_sql_query(
        'SELECT DISTINCT pal.atac_peak_id, p.ptm_name '
        'FROM ptm_atac_links pal '
        'JOIN ptm_dataset_table p ON pal.ptm_dataset_id = p.ptm_dataset_id', con
    )
    ptm_pivot = (ptm_df.assign(val=1)
                 .pivot_table(index='atac_peak_id', columns='ptm_name', values='val',
                              aggfunc='max', fill_value=0)
                 .rename(columns=lambda c: f'has_{c}')
                 .reset_index())
    ptm_cols = [c for c in ptm_pivot.columns if c != 'atac_peak_id']
    print(f'  PTM features: {ptm_cols}', flush=True)

    # Build candidate table: one row per (dataset_id, gene_id, atac_peak_id, cell_type)
    all_candidates = []
    print(f'Building candidates for {len(active_dataset_ids)} datasets...', flush=True)
    for dataset_id in active_dataset_ids:
        # ATAC peaks overlapping this TF's ChIP peaks — keep max overlap_bp per ATAC peak
        atac_peaks = pd.read_sql_query(f"""
            SELECT ato.atac_peak_id, MAX(ato.overlap_bp) AS overlap_bp
            FROM tf_peaks tp
            JOIN atac_tf_overlaps ato ON tp.peak_id = ato.peak_id
            WHERE tp.dataset_id = {dataset_id}
            GROUP BY ato.atac_peak_id
        """, con)
        if len(atac_peaks) == 0:
            continue

        cands = multiome_df[multiome_df['atac_peak_id'].isin(atac_peaks['atac_peak_id'])].copy()
        if len(cands) == 0:
            continue

        cands = cands.merge(atac_peaks[['atac_peak_id', 'overlap_bp']], on='atac_peak_id', how='left')
        cands = cands.merge(pgc_df, on=['atac_peak_id', 'gene_id'], how='left')
        cands['dataset_id'] = dataset_id
        all_candidates.append(cands)

    con.close()

    candidates_df = pd.concat(all_candidates, ignore_index=True)
    print(f'Total candidate rows before dedup: {len(candidates_df):,}', flush=True)

    # Drop duplicate (dataset_id, gene_id, atac_peak_id, cell_type) — keep row with max |z|
    candidates_df['abs_z'] = candidates_df['z'].abs()
    candidates_df = (candidates_df
                     .sort_values('abs_z', ascending=False)
                     .drop_duplicates(subset=['dataset_id', 'gene_id', 'atac_peak_id', 'cell_type'])
                     .drop(columns='abs_z')
                     .reset_index(drop=True))
    print(f'Total candidate rows after dedup: {len(candidates_df):,}', flush=True)

    # Feature engineering
    candidates_df['neg_log10_padj']      = -np.log10(candidates_df['padj']            + 1e-300)
    candidates_df['neg_log10_boot_padj'] = -np.log10(candidates_df['boot_basic_padj'] + 1e-300)
    candidates_df['log1p_distance']      = np.log1p(candidates_df['distance_to_tss'])
    candidates_df['is_HiCAR']            = candidates_df['link_type'].str.contains('HiCAR').astype(float)
    candidates_df['is_TSS']              = candidates_df['link_type'].str.contains('TSS').astype(float)
    candidates_df['correlation']         = candidates_df['correlation'].fillna(0.0)

    # PTM overlap features (binary per PTM type, collapsed across datasets)
    candidates_df = candidates_df.merge(ptm_pivot, on='atac_peak_id', how='left')
    for col in ptm_cols:
        candidates_df[col] = candidates_df[col].fillna(0).astype(float)

    feature_cols = ['z', 'neg_log10_padj', 'log1p_distance', 'neg_log10_boot_padj',
                    'is_HiCAR', 'is_TSS', 'correlation'] + ptm_cols

    keep_cols = ['dataset_id', 'gene_id', 'atac_peak_id', 'cell_type'] + feature_cols
    candidates_df[keep_cols].to_parquet(outfile, index=False)
    print(f'Written candidates to {outfile}', flush=True)

    # Build DEG labels: top 500 upregulated and top 500 downregulated per gRNA,
    # union across gRNAs per TF, stored separately for two independent models
    de_results   = pd.read_csv(de_results_file, sep='\t', usecols=['grna_id', 'gene_id', 'coef'])
    active_grnas = grna_table[grna_table['active'] == 1].copy()

    deg_dict_up = {}
    deg_dict_dn = {}
    mid_dict    = {}
    for tf_upper, tf_name in active_tf_names.items():
        tf_grna_ids = active_grnas.loc[
            active_grnas['gene_name'].str.upper() == tf_upper, 'grna_id'
        ].tolist()
        tf_de = de_results[de_results['grna_id'].isin(tf_grna_ids)]
        if len(tf_de) == 0:
            continue
        up_genes  = set()
        dn_genes  = set()
        mid_genes = set()
        for _, grp in tf_de.groupby('grna_id'):
            up_genes.update(grp.nlargest(500,  'coef')['gene_id'].tolist())
            dn_genes.update(grp.nsmallest(500, 'coef')['gene_id'].tolist())
            sorted_grp = grp.sort_values('coef')
            lo = int(len(sorted_grp) * 0.30)
            hi = int(len(sorted_grp) * 0.70)
            mid_genes.update(sorted_grp.iloc[lo:hi]['gene_id'].tolist())
        deg_dict_up[tf_name] = up_genes
        deg_dict_dn[tf_name] = dn_genes
        mid_dict[tf_name]    = mid_genes

    # Per-TF reachable gene universe and dataset mapping
    reachable_genes = {}
    tf_to_datasets  = {}
    for tf_upper, tf_name in active_tf_names.items():
        ds_ids = set(
            all_tf_table[all_tf_table['tf_gene_name'].str.upper() == tf_upper]['dataset_id'].astype(int)
        )
        genes  = set(candidates_df[candidates_df['dataset_id'].isin(ds_ids)]['gene_id'].unique())
        reachable_genes[tf_name] = genes
        tf_to_datasets[tf_name]  = ds_ids

    def build_pos_neg(deg_dict):
        pos_sets = {}
        neg_sets = {}
        for tf_name, pos_genes in deg_dict.items():
            universe = reachable_genes.get(tf_name, set())
            pos_sets[tf_name] = pos_genes & universe
            # Negatives: same-TF middle-percentile genes (30–70th pct of coef),
            # excluding any that also appear in this direction's positive set
            neg_sets[tf_name] = (mid_dict.get(tf_name, set()) - pos_genes) & universe
        return pos_sets, neg_sets

    pos_sets_up, neg_sets_up = build_pos_neg(deg_dict_up)
    pos_sets_dn, neg_sets_dn = build_pos_neg(deg_dict_dn)

    # TF train/test split — shared across both models, hold out whole TFs
    # Eligible = has both pos and neg in at least one direction
    eligible_tfs = [
        tf for tf in (deg_dict_up.keys() & deg_dict_dn.keys())
        if (len(pos_sets_up.get(tf, set())) > 0 and len(neg_sets_up.get(tf, set())) > 0)
        or (len(pos_sets_dn.get(tf, set())) > 0 and len(neg_sets_dn.get(tf, set())) > 0)
    ]
    np.random.seed(42)
    n_test    = max(1, len(eligible_tfs) // 5)
    test_tfs  = set(np.random.choice(eligible_tfs, size=n_test, replace=False).tolist())
    train_tfs = set(eligible_tfs) - test_tfs

    print(f'Train TFs ({len(train_tfs)}): {sorted(train_tfs)}', flush=True)
    print(f'Test TFs  ({len(test_tfs)}): {sorted(test_tfs)}', flush=True)
    for tf in sorted(eligible_tfs):
        split = 'test' if tf in test_tfs else 'train'
        print(f'  [{split}] {tf}: up={len(pos_sets_up.get(tf,set()))} pos | '
              f'dn={len(pos_sets_dn.get(tf,set()))} pos | '
              f'{len(reachable_genes[tf])} reachable', flush=True)

    labels = {
        'deg_dict_up':     deg_dict_up,
        'deg_dict_dn':     deg_dict_dn,
        'mid_dict':        mid_dict,
        'pos_sets_up':     pos_sets_up,
        'neg_sets_up':     neg_sets_up,
        'pos_sets_dn':     pos_sets_dn,
        'neg_sets_dn':     neg_sets_dn,
        'reachable_genes': reachable_genes,
        'tf_to_datasets':  tf_to_datasets,
        'train_tfs':       train_tfs,
        'test_tfs':        test_tfs,
        'feature_cols':    feature_cols,
        'ds_to_tf':        ds_to_tf,
    }
    with open(labels_file, 'wb') as f:
        pickle.dump(labels, f)
    print(f'Written labels to {labels_file}', flush=True)


#############################################
########## 2. Run CMA-ES optimization
#############################################

def run_cma_es(infiles, outfile):

    import pickle
    import os
    import cma
    from sklearn.metrics import average_precision_score

    candidates_file = infiles[0]
    labels_file     = infiles[1]
    outdir          = os.path.dirname(outfile)

    # Infer cell_type and direction from outfile path (e.g. .../ES_up/optimization_report.tsv)
    cell_type, direction = os.path.basename(outdir).split('_')
    print(f'=== Cell type: {cell_type} | Direction: {direction} ===', flush=True)

    candidates_df = pd.read_parquet(candidates_file)
    with open(labels_file, 'rb') as f:
        labels = pickle.load(f)

    feature_cols   = labels['feature_cols']
    pos_sets       = labels[f'pos_sets_{direction}']
    neg_sets       = labels[f'neg_sets_{direction}']
    tf_to_datasets = labels['tf_to_datasets']
    train_tfs      = labels['train_tfs']
    test_tfs       = labels['test_tfs']

    cands = candidates_df[candidates_df['cell_type'] == cell_type].copy().reset_index(drop=True)
    if len(cands) == 0:
        raise ValueError(f'No candidates found for cell_type={cell_type}')
    print(f'{len(cands):,} candidate rows', flush=True)

    # Feature matrix: z-score, prepend bias
    X = cands[feature_cols].values.astype(np.float64)
    feat_means = X.mean(axis=0)
    feat_stds  = X.std(axis=0)
    feat_stds[feat_stds == 0] = 1.0
    X = (X - feat_means) / feat_stds
    X = np.hstack([np.ones((len(X), 1)), X])

    # Segment structure for reduceat
    ds_arr   = cands['dataset_id'].values.astype(np.int64)
    gene_arr = cands['gene_id'].values.astype(np.int64)
    pair_arr = np.column_stack([ds_arr, gene_arr])

    group_ids, inverse_indices = np.unique(pair_arr, axis=0, return_inverse=True)
    sort_order     = np.argsort(inverse_indices, kind='stable')
    sorted_inverse = inverse_indices[sort_order]
    X_sorted       = X[sort_order]
    segment_starts = np.searchsorted(sorted_inverse, np.arange(len(group_ids))).astype(np.int64)

    # Per-TF index into group_ids
    tf_group_idx = {}
    for tf_name in (train_tfs | test_tfs):
        ds_ids = tf_to_datasets.get(tf_name, set())
        mask   = np.isin(group_ids[:, 0], list(ds_ids))
        tf_group_idx[tf_name] = np.where(mask)[0]

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    def auprc_for_tf(strength, tf_name):
        idx = tf_group_idx.get(tf_name)
        if idx is None or len(idx) == 0:
            return None
        tf_gene_ids   = group_ids[idx, 1]
        tf_strength   = strength[idx]
        unique_genes, gene_inv = np.unique(tf_gene_ids, return_inverse=True)
        gene_strength = np.zeros(len(unique_genes))
        np.add.at(gene_strength, gene_inv, tf_strength)
        pos      = pos_sets.get(tf_name, set())
        neg      = neg_sets.get(tf_name, set())
        eval_set = pos | neg
        mask     = np.array([g in eval_set for g in unique_genes])
        if not mask.any() or np.array([g in pos for g in unique_genes[mask]]).sum() == 0:
            return None
        y_true  = np.array([1 if g in pos else 0 for g in unique_genes[mask]])
        y_score = gene_strength[mask]
        return average_precision_score(y_true, y_score)

    def J(theta, tfs):
        s_sorted = sigmoid(X_sorted @ theta)
        strength = np.add.reduceat(s_sorted, segment_starts)
        scores   = [auprc_for_tf(strength, tf) for tf in tfs]
        scores   = [s for s in scores if s is not None]
        return np.mean(scores) if scores else 0.0

    theta0         = np.zeros(X.shape[1])
    baseline_train = J(theta0, train_tfs)
    baseline_test  = J(theta0, test_tfs)
    print(f'Baseline AUPRC — train: {baseline_train:.4f} | test: {baseline_test:.4f}', flush=True)

    es = cma.CMAEvolutionStrategy(theta0, 0.5, {
        'maxiter':   500,
        'tolx':      1e-6,
        'verbose':   1,
        'verb_disp': 50,
    })
    es.optimize(lambda t: -J(np.asarray(t), train_tfs))
    theta_star = np.asarray(es.result.xbest)

    train_auprc = J(theta_star, train_tfs)
    test_auprc  = J(theta_star, test_tfs)
    print(f'Optimized AUPRC — train: {train_auprc:.4f} | test: {test_auprc:.4f}', flush=True)

    np.save(os.path.join(outdir, 'theta_star.npy'), theta_star)

    feature_names = ['bias'] + feature_cols
    report_df = pd.DataFrame([{
        'cell_type':      cell_type,
        'direction':      direction,
        'feature':        fname,
        'weight':         round(w, 6),
        'train_auprc':    round(train_auprc, 4),
        'test_auprc':     round(test_auprc, 4),
        'baseline_train': round(baseline_train, 4),
        'baseline_test':  round(baseline_test, 4),
    } for fname, w in zip(feature_names, theta_star)])
    report_df.to_csv(outfile, sep='\t', index=False)
    print(f'Written report to {outfile}', flush=True)
