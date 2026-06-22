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

    # Infer tf_name, cell_type, direction from outfile path:
    # .../02-optimization/{cell_type}_{direction}/{tf_name}/optimization_report.tsv
    tf_name             = os.path.basename(outdir)
    cell_type, direction = os.path.basename(os.path.dirname(outdir)).split('_')
    print(f'=== TF: {tf_name} | Cell type: {cell_type} | Direction: {direction} ===', flush=True)

    candidates_df = pd.read_parquet(candidates_file)
    with open(labels_file, 'rb') as f:
        labels = pickle.load(f)

    feature_cols   = labels['feature_cols']
    pos_genes      = labels[f'pos_sets_{direction}'].get(tf_name, set())
    neg_genes      = labels[f'neg_sets_{direction}'].get(tf_name, set())
    tf_ds_ids      = labels['tf_to_datasets'].get(tf_name, set())

    if not pos_genes or not neg_genes or not tf_ds_ids:
        print(f'Skipping {tf_name}: pos={len(pos_genes)} neg={len(neg_genes)} datasets={len(tf_ds_ids)}', flush=True)
        pd.DataFrame().to_csv(outfile, sep='\t', index=False)
        return

    # Filter candidates to this TF's datasets and cell type
    cands = candidates_df[
        candidates_df['cell_type'].eq(cell_type) &
        candidates_df['dataset_id'].isin(tf_ds_ids)
    ].copy().reset_index(drop=True)
    if len(cands) == 0:
        print(f'No candidates for {tf_name} / {cell_type} — writing empty output', flush=True)
        pd.DataFrame().to_csv(outfile, sep='\t', index=False)
        return
    print(f'{len(cands):,} candidate rows | {len(pos_genes)} pos | {len(neg_genes)} neg', flush=True)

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

    # Index into group_ids for this TF's datasets (already filtered above, so all rows count)
    tf_gene_ids_arr = group_ids[:, 1]

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    def J(theta):
        s_sorted     = sigmoid(X_sorted @ theta)
        strength     = np.add.reduceat(s_sorted, segment_starts)
        unique_genes, gene_inv = np.unique(tf_gene_ids_arr, return_inverse=True)
        gene_strength = np.zeros(len(unique_genes))
        np.add.at(gene_strength, gene_inv, strength)
        eval_set = pos_genes | neg_genes
        mask     = np.array([g in eval_set for g in unique_genes])
        if not mask.any() or np.array([g in pos_genes for g in unique_genes[mask]]).sum() == 0:
            return 0.0
        y_true  = np.array([1 if g in pos_genes else 0 for g in unique_genes[mask]])
        y_score = gene_strength[mask]
        return average_precision_score(y_true, y_score)

    theta0   = np.zeros(X.shape[1])
    baseline = J(theta0)
    print(f'Baseline AUPRC: {baseline:.4f}', flush=True)

    es = cma.CMAEvolutionStrategy(theta0, 0.5, {
        'maxiter':   500,
        'tolx':      1e-6,
        'verbose':   1,
        'verb_disp': 50,
    })
    es.optimize(lambda t: -J(np.asarray(t)))
    theta_star   = np.asarray(es.result.xbest)
    final_auprc  = J(theta_star)
    print(f'Optimized AUPRC: {final_auprc:.4f}', flush=True)

    np.save(os.path.join(outdir, 'theta_star.npy'), theta_star)

    feature_names = ['bias'] + feature_cols
    report_df = pd.DataFrame([{
        'tf_name':        tf_name,
        'cell_type':      cell_type,
        'direction':      direction,
        'feature':        fname,
        'weight':         round(w, 6),
        'auprc':          round(final_auprc, 4),
        'baseline_auprc': round(baseline, 4),
    } for fname, w in zip(feature_names, theta_star)])
    report_df.to_csv(outfile, sep='\t', index=False)
    print(f'Written report to {outfile}', flush=True)


#############################################
########## 3. Build per-gRNA labels
#############################################

def build_grna_labels(infiles, outfile):

    import pickle
    import os

    de_results_file = infiles[0]
    grna_table_file = infiles[1]
    labels_file     = infiles[2]

    grna_table  = pd.read_csv(grna_table_file, sep='\t')
    de_results  = pd.read_csv(de_results_file, sep='\t', usecols=['grna_id', 'gene_id', 'coef'])

    with open(labels_file, 'rb') as f:
        labels = pickle.load(f)

    reachable_genes = labels['reachable_genes']
    tf_to_datasets  = labels['tf_to_datasets']

    active_grnas = grna_table[grna_table['active'] == 1].copy()
    active_tf_names = {r['gene_name'].upper(): r['gene_name']
                       for _, r in active_grnas.iterrows()}

    grna_pos_up = {}
    grna_pos_dn = {}
    grna_neg_up = {}
    grna_neg_dn = {}
    grna_to_tf  = {}
    grna_info   = {}

    for _, row in active_grnas.iterrows():
        grna_id   = int(row['grna_id'])
        grna_name = row['grna_name']
        tf_name   = row['gene_name']
        tf_upper  = tf_name.upper()

        if tf_upper not in active_tf_names:
            continue

        universe = reachable_genes.get(tf_name, set())
        grp      = de_results[de_results['grna_id'] == grna_id]
        if len(grp) == 0:
            continue

        up_genes  = set(grp.nlargest(500,  'coef')['gene_id'].tolist())
        dn_genes  = set(grp.nsmallest(500, 'coef')['gene_id'].tolist())
        bot_genes = set(grp.reindex(grp['coef'].abs().nsmallest(500).index)['gene_id'].tolist())

        grna_pos_up[grna_id] = up_genes  & universe
        grna_pos_dn[grna_id] = dn_genes  & universe
        grna_neg_up[grna_id] = (bot_genes - up_genes)  & universe
        grna_neg_dn[grna_id] = (bot_genes - dn_genes)  & universe
        grna_to_tf[grna_id]  = tf_name
        grna_info[grna_id]   = {'grna_id': grna_id, 'grna_name': grna_name, 'tf_name': tf_name}

        print(f'  {grna_name} ({tf_name}): up={len(grna_pos_up[grna_id])} pos | '
              f'dn={len(grna_pos_dn[grna_id])} pos | neg={len(grna_neg_up[grna_id])} | universe={len(universe)}', flush=True)

    grna_labels = {
        'grna_pos_up': grna_pos_up,
        'grna_pos_dn': grna_pos_dn,
        'grna_neg_up': grna_neg_up,
        'grna_neg_dn': grna_neg_dn,
        'grna_to_tf':  grna_to_tf,
        'grna_info':   grna_info,
        'tf_to_datasets': tf_to_datasets,
        'feature_cols':   labels['feature_cols'],
    }
    with open(outfile, 'wb') as f:
        pickle.dump(grna_labels, f)
    print(f'Written grna_labels to {outfile}', flush=True)


#############################################
########## 4. Run CMA-ES per gRNA
#############################################

def run_cma_es_grna(infiles, outfile):

    import pickle
    import os
    import cma
    from sklearn.metrics import average_precision_score

    candidates_file  = infiles[0]
    grna_labels_file = infiles[1]
    outdir           = os.path.dirname(outfile)

    # Path: .../04-grna/{cell_type}_{direction}/{grna_id}/optimization_report.tsv
    grna_id   = int(os.path.basename(outdir))
    cell_type, direction = os.path.basename(os.path.dirname(outdir)).split('_')

    with open(grna_labels_file, 'rb') as f:
        grna_labels = pickle.load(f)

    info      = grna_labels['grna_info'].get(grna_id)
    pos_genes = grna_labels[f'grna_pos_{direction}'].get(grna_id, set())
    neg_genes = grna_labels[f'grna_neg_{direction}'].get(grna_id, set())
    tf_ds_ids = grna_labels['tf_to_datasets'].get(info['tf_name'] if info else '', set())
    feature_cols = grna_labels['feature_cols']

    grna_name = info['grna_name'] if info else str(grna_id)
    tf_name   = info['tf_name']   if info else 'unknown'
    print(f'=== gRNA: {grna_name} | TF: {tf_name} | Cell type: {cell_type} | Direction: {direction} ===', flush=True)

    if not pos_genes or not neg_genes or not tf_ds_ids:
        print(f'Skipping: pos={len(pos_genes)} neg={len(neg_genes)} datasets={len(tf_ds_ids)}', flush=True)
        pd.DataFrame().to_csv(outfile, sep='\t', index=False)
        return

    candidates_df = pd.read_parquet(candidates_file)
    cands = candidates_df[
        candidates_df['cell_type'].eq(cell_type) &
        candidates_df['dataset_id'].isin(tf_ds_ids)
    ].copy().reset_index(drop=True)

    if len(cands) == 0:
        print('No candidates — writing empty output', flush=True)
        pd.DataFrame().to_csv(outfile, sep='\t', index=False)
        return

    print(f'{len(cands):,} candidate rows | {len(pos_genes)} pos | {len(neg_genes)} neg', flush=True)

    X = cands[feature_cols].values.astype(np.float64)
    feat_means = X.mean(axis=0)
    feat_stds  = X.std(axis=0)
    feat_stds[feat_stds == 0] = 1.0
    X = (X - feat_means) / feat_stds
    X = np.hstack([np.ones((len(X), 1)), X])

    ds_arr   = cands['dataset_id'].values.astype(np.int64)
    gene_arr = cands['gene_id'].values.astype(np.int64)
    pair_arr = np.column_stack([ds_arr, gene_arr])

    group_ids, inverse_indices = np.unique(pair_arr, axis=0, return_inverse=True)
    sort_order     = np.argsort(inverse_indices, kind='stable')
    sorted_inverse = inverse_indices[sort_order]
    X_sorted       = X[sort_order]
    segment_starts = np.searchsorted(sorted_inverse, np.arange(len(group_ids))).astype(np.int64)
    tf_gene_ids    = group_ids[:, 1]

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    def J(theta):
        s_sorted     = sigmoid(X_sorted @ theta)
        strength     = np.add.reduceat(s_sorted, segment_starts)
        unique_genes, gene_inv = np.unique(tf_gene_ids, return_inverse=True)
        gene_strength = np.zeros(len(unique_genes))
        np.add.at(gene_strength, gene_inv, strength)
        eval_set = pos_genes | neg_genes
        mask     = np.array([g in eval_set for g in unique_genes])
        if not mask.any() or np.array([g in pos_genes for g in unique_genes[mask]]).sum() == 0:
            return 0.0
        y_true  = np.array([1 if g in pos_genes else 0 for g in unique_genes[mask]])
        y_score = gene_strength[mask]
        return average_precision_score(y_true, y_score)

    theta0   = np.zeros(X.shape[1])
    baseline = J(theta0)
    print(f'Baseline AUPRC: {baseline:.4f}', flush=True)

    es = cma.CMAEvolutionStrategy(theta0, 0.5, {
        'maxiter':   500,
        'tolx':      1e-6,
        'verbose':   1,
        'verb_disp': 50,
    })
    es.optimize(lambda t: -J(np.asarray(t)))
    theta_star  = np.asarray(es.result.xbest)
    final_auprc = J(theta_star)
    print(f'Optimized AUPRC: {final_auprc:.4f}', flush=True)

    np.save(os.path.join(outdir, 'theta_star.npy'), theta_star)

    feature_names = ['bias'] + feature_cols
    report_df = pd.DataFrame([{
        'grna_id':        grna_id,
        'grna_name':      grna_name,
        'tf_name':        tf_name,
        'cell_type':      cell_type,
        'direction':      direction,
        'feature':        fname,
        'weight':         round(w, 6),
        'auprc':          round(final_auprc, 4),
        'baseline_auprc': round(baseline, 4),
    } for fname, w in zip(feature_names, theta_star)])
    report_df.to_csv(outfile, sep='\t', index=False)
    print(f'Written report to {outfile}', flush=True)


#############################################
########## 5. Run CMA-ES combined optimization (single model across all TFs)
#############################################

def run_cma_es_combined(infiles, outfile):
    """
    Single CMA-ES model with one shared theta, optimizing mean AUPRC across
    all training TFs. Test-TF AUPRC is reported but not used in the objective.
    """
    import pickle
    import os
    import cma
    from sklearn.metrics import average_precision_score

    candidates_file = infiles[0]
    labels_file     = infiles[1]
    outdir          = os.path.dirname(outfile)

    # Infer cell_type, direction from path: .../03-combined/{cell_type}_{direction}/...
    cell_type, direction = os.path.basename(outdir).split('_')
    print(f'=== Combined model | Cell type: {cell_type} | Direction: {direction} ===', flush=True)

    candidates_df = pd.read_parquet(candidates_file)
    with open(labels_file, 'rb') as f:
        labels = pickle.load(f)

    feature_cols   = labels['feature_cols']
    pos_sets       = labels[f'pos_sets_{direction}']
    neg_sets       = labels[f'neg_sets_{direction}']
    tf_to_datasets = labels['tf_to_datasets']
    train_tfs      = labels['train_tfs']
    test_tfs       = labels['test_tfs']

    # Filter to this cell type; include all TF datasets
    cands = candidates_df[candidates_df['cell_type'].eq(cell_type)].copy().reset_index(drop=True)
    print(f'{len(cands):,} total candidate rows across all TFs', flush=True)

    # Global z-score normalization, then prepend bias
    X = cands[feature_cols].values.astype(np.float64)
    feat_means = X.mean(axis=0)
    feat_stds  = X.std(axis=0)
    feat_stds[feat_stds == 0] = 1.0
    X = (X - feat_means) / feat_stds
    X = np.hstack([np.ones((len(X), 1)), X])

    ds_arr   = cands['dataset_id'].values.astype(np.int64)
    gene_arr = cands['gene_id'].values.astype(np.int64)

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    # Pre-build per-TF sorted index structures (done once, reused every J call)
    all_tfs_with_data = sorted((train_tfs | test_tfs) & set(pos_sets) & set(neg_sets) & set(tf_to_datasets))
    tf_structures = {}
    for tf_name in all_tfs_with_data:
        pos_genes = pos_sets.get(tf_name, set())
        neg_genes = neg_sets.get(tf_name, set())
        tf_ds_ids = tf_to_datasets.get(tf_name, set())
        if not pos_genes or not neg_genes or not tf_ds_ids:
            continue
        row_mask    = np.isin(ds_arr, list(tf_ds_ids))
        X_tf        = X[row_mask]
        ds_tf       = ds_arr[row_mask]
        gene_tf     = gene_arr[row_mask]
        pair_arr_tf = np.column_stack([ds_tf, gene_tf])
        group_ids, inverse_indices = np.unique(pair_arr_tf, axis=0, return_inverse=True)
        sort_order     = np.argsort(inverse_indices, kind='stable')
        sorted_inverse = inverse_indices[sort_order]
        segment_starts = np.searchsorted(sorted_inverse, np.arange(len(group_ids))).astype(np.int64)
        tf_structures[tf_name] = {
            'X_sorted':       X_tf[sort_order],
            'segment_starts': segment_starts,
            'tf_gene_ids':    group_ids[:, 1],
            'pos_genes':      pos_genes,
            'neg_genes':      neg_genes,
        }
        split = 'test' if tf_name in test_tfs else 'train'
        print(f'  [{split}] {tf_name}: {row_mask.sum():,} rows | {len(pos_genes)} pos | {len(neg_genes)} neg', flush=True)

    def J_tf(theta, td):
        s_sorted     = sigmoid(td['X_sorted'] @ theta)
        strength     = np.add.reduceat(s_sorted, td['segment_starts'])
        unique_genes, gene_inv = np.unique(td['tf_gene_ids'], return_inverse=True)
        gene_strength = np.zeros(len(unique_genes))
        np.add.at(gene_strength, gene_inv, strength)
        eval_set = td['pos_genes'] | td['neg_genes']
        mask     = np.array([g in eval_set for g in unique_genes])
        if not mask.any() or np.array([g in td['pos_genes'] for g in unique_genes[mask]]).sum() == 0:
            return 0.0
        y_true  = np.array([1 if g in td['pos_genes'] else 0 for g in unique_genes[mask]])
        y_score = gene_strength[mask]
        return average_precision_score(y_true, y_score)

    train_tf_list = [tf for tf in sorted(train_tfs) if tf in tf_structures]
    test_tf_list  = [tf for tf in sorted(test_tfs)  if tf in tf_structures]

    def J(theta):
        theta = np.asarray(theta)
        scores = [J_tf(theta, tf_structures[tf]) for tf in train_tf_list]
        return np.mean(scores) if scores else 0.0

    theta0   = np.zeros(X.shape[1])
    baseline = J(theta0)
    print(f'Baseline mean AUPRC (train, {len(train_tf_list)} TFs): {baseline:.4f}', flush=True)

    es = cma.CMAEvolutionStrategy(theta0, 0.5, {
        'maxiter':   500,
        'tolx':      1e-6,
        'verbose':   1,
        'verb_disp': 50,
    })
    es.optimize(lambda t: -J(np.asarray(t)))
    theta_star  = np.asarray(es.result.xbest)
    train_auprc = J(theta_star)
    print(f'Optimized mean AUPRC (train): {train_auprc:.4f}', flush=True)

    # Evaluate on held-out test TFs (not used in objective)
    test_scores = {tf: J_tf(theta_star, tf_structures[tf]) for tf in test_tf_list}
    test_auprc  = np.mean(list(test_scores.values())) if test_scores else float('nan')
    print(f'Mean AUPRC (test, {len(test_tf_list)} TFs): {test_auprc:.4f}', flush=True)
    for tf, s in sorted(test_scores.items()):
        print(f'  {tf}: {s:.4f}', flush=True)

    np.save(os.path.join(outdir, 'theta_star.npy'), theta_star)

    # Report: one row per (tf_name, feature) with per-TF AUPRC
    feature_names = ['bias'] + feature_cols
    rows = []
    for tf_name in sorted(tf_structures):
        split      = 'test' if tf_name in test_tfs else 'train'
        tf_auprc   = J_tf(theta_star, tf_structures[tf_name])
        tf_baseline = J_tf(theta0,    tf_structures[tf_name])
        for fname, w in zip(feature_names, theta_star):
            rows.append({
                'cell_type':      cell_type,
                'direction':      direction,
                'tf_name':        tf_name,
                'split':          split,
                'feature':        fname,
                'weight':         round(w, 6),
                'tf_auprc':       round(tf_auprc, 4),
                'tf_baseline':    round(tf_baseline, 4),
                'train_mean_auprc': round(train_auprc, 4),
                'test_mean_auprc':  round(test_auprc, 4) if not np.isnan(test_auprc) else float('nan'),
            })
    pd.DataFrame(rows).to_csv(outfile, sep='\t', index=False)
    print(f'Written report to {outfile}', flush=True)
