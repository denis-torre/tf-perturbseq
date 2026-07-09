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

def buildCandidateTable(infiles, outfile):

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

    active_tfs      = set(grna_table.loc[grna_table['active_in'].isin(['DE', 'ES_DE']), 'gene_name'].str.upper())
    active_tf_names = {r['gene_name'].upper(): r['gene_name']
                       for _, r in grna_table[grna_table['active_in'].isin(['DE', 'ES_DE'])].iterrows()}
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
    candidates_df['multiome_z']                        = candidates_df['z']
    candidates_df['multiome_neg_log10_padj']           = -np.log10(candidates_df['padj'] + 1e-300)
    candidates_df['log1p_distance']                    = np.log1p(candidates_df['distance_to_tss'])
    candidates_df['is_HiCAR']                          = candidates_df['link_type'].str.contains('HiCAR').astype(float)
    candidates_df['is_TSS']                            = candidates_df['link_type'].str.contains('TSS').astype(float)
    candidates_df['timecourse_peak_gene_correlation']  = candidates_df['correlation'].fillna(0.0)

    # PTM overlap features (binary per PTM type, collapsed across datasets)
    candidates_df = candidates_df.merge(ptm_pivot, on='atac_peak_id', how='left')
    for col in ptm_cols:
        candidates_df[col] = candidates_df[col].fillna(0).astype(float)

    feature_cols = ['multiome_z', 'multiome_neg_log10_padj', 'log1p_distance',
                    'is_HiCAR', 'is_TSS', 'timecourse_peak_gene_correlation'] + ptm_cols

    keep_cols = ['dataset_id', 'gene_id', 'atac_peak_id', 'cell_type'] + feature_cols
    candidates_df[keep_cols].to_parquet(outfile, index=False)
    print(f'Written candidates to {outfile}', flush=True)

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
        print(f'  {tf_name}: {len(ds_ids)} datasets | {len(genes)} reachable genes', flush=True)

    labels = {
        'reachable_genes': reachable_genes,
        'tf_to_datasets':  tf_to_datasets,
        'feature_cols':    feature_cols,
    }
    with open(labels_file, 'wb') as f:
        pickle.dump(labels, f)
    print(f'Written labels to {labels_file}', flush=True)


#############################################
########## 2. Build per-gRNA labels
#############################################

def buildGrnaLabels(infiles, outfile):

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

    active_grnas    = grna_table[grna_table['active_in'].isin(['DE', 'ES_DE'])].copy()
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

        # Filter to universe before sampling — ensures labels reflect reachable genes only
        grp_u = grp[grp['gene_id'].isin(universe)]
        if len(grp_u) == 0:
            continue

        up_genes  = set(grp_u.nlargest(500, 'coef')['gene_id'].tolist())
        dn_genes  = set(grp_u.nsmallest(500, 'coef')['gene_id'].tolist())
        bot_genes = set(grp_u.loc[grp_u['coef'].abs().nsmallest(500).index, 'gene_id'].tolist())

        grna_pos_up[grna_id] = up_genes
        grna_pos_dn[grna_id] = dn_genes
        grna_neg_up[grna_id] = bot_genes - up_genes
        grna_neg_dn[grna_id] = bot_genes - dn_genes
        grna_to_tf[grna_id]  = tf_name
        grna_info[grna_id]   = {'grna_id': grna_id, 'grna_name': grna_name, 'tf_name': tf_name}

        print(f'  {grna_name} ({tf_name}): up={len(grna_pos_up[grna_id])} pos | '
              f'dn={len(grna_pos_dn[grna_id])} pos | neg={len(grna_neg_up[grna_id])} | universe={len(universe)}', flush=True)

    grna_labels = {
        'grna_pos_up':    grna_pos_up,
        'grna_pos_dn':    grna_pos_dn,
        'grna_neg_up':    grna_neg_up,
        'grna_neg_dn':    grna_neg_dn,
        'grna_to_tf':     grna_to_tf,
        'grna_info':      grna_info,
        'tf_to_datasets': tf_to_datasets,
        'feature_cols':   labels['feature_cols'],
    }
    with open(outfile, 'wb') as f:
        pickle.dump(grna_labels, f)
    print(f'Written grna_labels to {outfile}', flush=True)


#############################################
########## 3. Run CMA-ES per gRNA
#############################################

def runCmaEsGrna(infiles, outfile):

    import pickle
    import os
    import cma
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from sklearn.metrics import average_precision_score, precision_recall_curve

    candidates_file  = infiles[0]
    grna_labels_file = infiles[1]
    outdir   = os.path.dirname(outfile)
    basename = os.path.basename(outfile)
    # Path: .../02-grna/{grna_name}-{cell_type}-{direction}-optimization_report.tsv
    stem = basename.replace('-optimization_report.tsv', '')
    grna_name_from_path, cell_type, direction = stem.rsplit('-', 2)

    with open(grna_labels_file, 'rb') as f:
        grna_labels = pickle.load(f)

    grna_id = next((gid for gid, inf in grna_labels['grna_info'].items() if inf.get('grna_name') == grna_name_from_path), None)
    info         = grna_labels['grna_info'].get(grna_id)
    pos_genes    = grna_labels[f'grna_pos_{direction}'].get(grna_id, set())
    neg_genes    = grna_labels[f'grna_neg_{direction}'].get(grna_id, set())
    tf_ds_ids    = grna_labels['tf_to_datasets'].get(info['tf_name'] if info else '', set())
    feature_cols = grna_labels['feature_cols']

    grna_name = info['grna_name'] if info else grna_name_from_path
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

    # Count supporting datasets per (atac_peak_id, gene_id), then deduplicate to one
    # row per peak×gene — each regulatory element counts once regardless of how many
    # ChIP datasets it was found in; n_datasets captures that multiplicity as a feature
    n_ds = (cands.groupby(['atac_peak_id', 'gene_id'])['dataset_id']
            .nunique()
            .rename('n_datasets')
            .reset_index())
    cands['abs_z'] = cands['multiome_z'].abs()
    cands = (cands.sort_values('abs_z', ascending=False)
             .drop_duplicates(subset=['atac_peak_id', 'gene_id'])
             .drop(columns='abs_z')
             .reset_index(drop=True))
    cands = cands.merge(n_ds, on=['atac_peak_id', 'gene_id'], how='left')
    feature_cols = feature_cols + ['n_datasets']

    print(f'{len(cands):,} unique peak×gene candidates | {len(pos_genes)} pos | {len(neg_genes)} neg', flush=True)

    X = cands[feature_cols].values.astype(np.float64)
    feat_means = X.mean(axis=0)
    feat_stds  = X.std(axis=0)
    feat_stds[feat_stds == 0] = 1.0
    X = (X - feat_means) / feat_stds
    X = np.hstack([np.ones((len(X), 1)), X])

    gene_arr = cands['gene_id'].values.astype(np.int64)
    unique_genes, gene_inv = np.unique(gene_arr, return_inverse=True)
    sort_order      = np.argsort(gene_inv, kind='stable')
    sorted_gene_inv = gene_inv[sort_order]
    X_sorted        = X[sort_order]
    segment_starts  = np.searchsorted(sorted_gene_inv, np.arange(len(unique_genes))).astype(np.int64)

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    def J(theta):
        s_sorted      = sigmoid(X_sorted @ theta)
        gene_strength = np.add.reduceat(s_sorted, segment_starts)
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

    np.save(os.path.join(outdir, basename.replace('-optimization_report.tsv', '-theta_star.npy')), theta_star)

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

    # Compute gene-level scores at theta_star and baseline for plotting
    def gene_scores(theta):
        s  = sigmoid(X_sorted @ theta)
        gs = np.add.reduceat(s, segment_starts)
        return unique_genes, gs

    u_genes, gs_opt  = gene_scores(theta_star)
    _,       gs_base = gene_scores(theta0)
    eval_mask = np.array([g in pos_genes | neg_genes for g in u_genes])
    y_true    = np.array([1 if g in pos_genes else 0 for g in u_genes[eval_mask]])
    y_opt     = gs_opt[eval_mask]
    y_base    = gs_base[eval_mask]

    pdf_path = os.path.join(outdir, basename.replace('-optimization_report.tsv', '-report.pdf'))
    with PdfPages(pdf_path) as pdf:

        title_prefix = f'{grna_name}  |  {cell_type}  |  {direction}'

        # Page 1: feature weights (top 30 by |weight|, bias excluded)
        w_feat = theta_star[1:]
        n_feat = feature_names[1:]
        order  = np.argsort(np.abs(w_feat))[::-1][:30]
        w_plot = w_feat[order][::-1]
        n_plot = [n_feat[i] for i in order][::-1]
        colors = ['steelblue' if w >= 0 else 'tomato' for w in w_plot]
        fig, ax = plt.subplots(figsize=(8, max(4, len(n_plot) * 0.32)))
        ax.barh(range(len(n_plot)), w_plot, color=colors)
        ax.set_yticks(range(len(n_plot)))
        ax.set_yticklabels(n_plot, fontsize=8)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Weight')
        ax.set_title(f'{title_prefix}\nFeature weights (top 30 by |weight|)')
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # Page 2: precision-recall curve — optimized vs baseline
        prec,  rec,  _ = precision_recall_curve(y_true, y_opt)
        prec0, rec0, _ = precision_recall_curve(y_true, y_base)
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.plot(rec,  prec,  color='steelblue', label=f'Optimized (AUPRC={final_auprc:.3f})')
        ax.plot(rec0, prec0, color='gray', linestyle='--', label=f'Baseline (AUPRC={baseline:.3f})')
        ax.set_xlabel('Recall')
        ax.set_ylabel('Precision')
        ax.set_title(f'{title_prefix}\nPrecision-Recall curve')
        ax.legend()
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # Page 3: gene score distribution — pos vs neg at theta_star
        pos_scores = y_opt[y_true == 1]
        neg_scores = y_opt[y_true == 0]
        fig, ax = plt.subplots(figsize=(5, 5))
        ax.boxplot([neg_scores, pos_scores], tick_labels=['neg', 'pos'], patch_artist=True,
                   boxprops=dict(facecolor='lightgray'), medianprops=dict(color='black'))
        ax.set_ylabel('Gene strength score')
        ax.set_title(f'{title_prefix}\nGene score distribution (optimized)')
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

    print(f'Written report PDF to {pdf_path}', flush=True)


#############################################
########## 4. Run CMA-ES per gRNA (warm start)
#############################################

def runCmaEsGrnaWarm(infiles, outfile):

    import pickle
    import os
    import cma
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from sklearn.metrics import average_precision_score, precision_recall_curve

    candidates_file   = infiles[0]
    grna_labels_file  = infiles[1]
    global_theta_file = infiles[2]
    global_means_file = infiles[3]
    global_stds_file  = infiles[4]
    outdir   = os.path.dirname(outfile)
    basename = os.path.basename(outfile)
    stem = basename.replace('-optimization_report.tsv', '')
    grna_name_from_path, cell_type, direction = stem.rsplit('-', 2)

    with open(grna_labels_file, 'rb') as f:
        grna_labels = pickle.load(f)

    grna_id = next((gid for gid, inf in grna_labels['grna_info'].items() if inf.get('grna_name') == grna_name_from_path), None)
    info         = grna_labels['grna_info'].get(grna_id)
    pos_genes    = grna_labels[f'grna_pos_{direction}'].get(grna_id, set())
    neg_genes    = grna_labels[f'grna_neg_{direction}'].get(grna_id, set())
    tf_ds_ids    = grna_labels['tf_to_datasets'].get(info['tf_name'] if info else '', set())
    feature_cols = grna_labels['feature_cols']

    grna_name = info['grna_name'] if info else grna_name_from_path
    tf_name   = info['tf_name']   if info else 'unknown'
    print(f'=== gRNA (warm): {grna_name} | TF: {tf_name} | Cell type: {cell_type} | Direction: {direction} ===', flush=True)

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

    n_ds = (cands.groupby(['atac_peak_id', 'gene_id'])['dataset_id']
            .nunique()
            .rename('n_datasets')
            .reset_index())
    cands['abs_z'] = cands['multiome_z'].abs()
    cands = (cands.sort_values('abs_z', ascending=False)
             .drop_duplicates(subset=['atac_peak_id', 'gene_id'])
             .drop(columns='abs_z')
             .reset_index(drop=True))
    cands = cands.merge(n_ds, on=['atac_peak_id', 'gene_id'], how='left')
    feature_cols = feature_cols + ['n_datasets']

    print(f'{len(cands):,} unique peak×gene candidates | {len(pos_genes)} pos | {len(neg_genes)} neg', flush=True)

    X = cands[feature_cols].values.astype(np.float64)
    feat_means = np.load(global_means_file)
    feat_stds  = np.load(global_stds_file)
    X = (X - feat_means) / feat_stds
    X = np.hstack([np.ones((len(X), 1)), X])

    gene_arr = cands['gene_id'].values.astype(np.int64)
    unique_genes, gene_inv = np.unique(gene_arr, return_inverse=True)
    sort_order      = np.argsort(gene_inv, kind='stable')
    sorted_gene_inv = gene_inv[sort_order]
    X_sorted        = X[sort_order]
    segment_starts  = np.searchsorted(sorted_gene_inv, np.arange(len(unique_genes))).astype(np.int64)

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    def J(theta):
        s_sorted      = sigmoid(X_sorted @ theta)
        gene_strength = np.add.reduceat(s_sorted, segment_starts)
        eval_set = pos_genes | neg_genes
        mask     = np.array([g in eval_set for g in unique_genes])
        if not mask.any() or np.array([g in pos_genes for g in unique_genes[mask]]).sum() == 0:
            return 0.0
        y_true  = np.array([1 if g in pos_genes else 0 for g in unique_genes[mask]])
        y_score = gene_strength[mask]
        return average_precision_score(y_true, y_score)

    # Initialize from global theta_star (in the same global-normalization coordinate system)
    global_theta = np.load(global_theta_file)
    theta0_zero  = np.zeros(X.shape[1])
    baseline     = J(theta0_zero)
    init_auprc   = J(global_theta)
    print(f'Baseline AUPRC (zeros):  {baseline:.4f}', flush=True)
    print(f'Init AUPRC (global theta): {init_auprc:.4f}', flush=True)

    es = cma.CMAEvolutionStrategy(global_theta, 0.5, {
        'maxiter':   500,
        'tolx':      1e-6,
        'verbose':   1,
        'verb_disp': 50,
    })
    es.optimize(lambda t: -J(np.asarray(t)))
    theta_star  = np.asarray(es.result.xbest)
    final_auprc = J(theta_star)
    print(f'Optimized AUPRC: {final_auprc:.4f}', flush=True)

    np.save(os.path.join(outdir, basename.replace('-optimization_report.tsv', '-theta_star.npy')), theta_star)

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
        'init_auprc':     round(init_auprc, 4),
    } for fname, w in zip(feature_names, theta_star)])
    report_df.to_csv(outfile, sep='\t', index=False)
    print(f'Written report to {outfile}', flush=True)

    def gene_scores(theta):
        s  = sigmoid(X_sorted @ theta)
        gs = np.add.reduceat(s, segment_starts)
        return unique_genes, gs

    u_genes, gs_opt  = gene_scores(theta_star)
    _,       gs_base = gene_scores(theta0_zero)
    eval_mask = np.array([g in pos_genes | neg_genes for g in u_genes])
    y_true    = np.array([1 if g in pos_genes else 0 for g in u_genes[eval_mask]])
    y_opt     = gs_opt[eval_mask]
    y_base    = gs_base[eval_mask]

    pdf_path = os.path.join(outdir, basename.replace('-optimization_report.tsv', '-report.pdf'))
    with PdfPages(pdf_path) as pdf:

        title_prefix = f'{grna_name}  |  {cell_type}  |  {direction}  |  warm start'

        w_feat = theta_star[1:]
        n_feat = feature_names[1:]
        order  = np.argsort(np.abs(w_feat))[::-1][:30]
        w_plot = w_feat[order][::-1]
        n_plot = [n_feat[i] for i in order][::-1]
        colors = ['steelblue' if w >= 0 else 'tomato' for w in w_plot]
        fig, ax = plt.subplots(figsize=(8, max(4, len(n_plot) * 0.32)))
        ax.barh(range(len(n_plot)), w_plot, color=colors)
        ax.set_yticks(range(len(n_plot)))
        ax.set_yticklabels(n_plot, fontsize=8)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Weight')
        ax.set_title(f'{title_prefix}\nFeature weights (top 30 by |weight|)')
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        prec,  rec,  _ = precision_recall_curve(y_true, y_opt)
        prec0, rec0, _ = precision_recall_curve(y_true, y_base)
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.plot(rec,  prec,  color='steelblue', label=f'Optimized (AUPRC={final_auprc:.3f})')
        ax.plot(rec0, prec0, color='gray', linestyle='--', label=f'Baseline (AUPRC={baseline:.3f})')
        ax.set_xlabel('Recall')
        ax.set_ylabel('Precision')
        ax.set_title(f'{title_prefix}\nPrecision-Recall curve')
        ax.legend()
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        pos_scores = y_opt[y_true == 1]
        neg_scores = y_opt[y_true == 0]
        fig, ax = plt.subplots(figsize=(5, 5))
        ax.boxplot([neg_scores, pos_scores], tick_labels=['neg', 'pos'], patch_artist=True,
                   boxprops=dict(facecolor='lightgray'), medianprops=dict(color='black'))
        ax.set_ylabel('Gene strength score')
        ax.set_title(f'{title_prefix}\nGene score distribution (optimized)')
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

    print(f'Written report PDF to {pdf_path}', flush=True)


#############################################
########## 5. Summarize per-gRNA results
#############################################

def summarizeCmaEsGrna(infiles, outfile):

    import glob
    import os
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    outdir   = os.path.dirname(outfile)
    basename = os.path.basename(outfile)
    stem     = basename.replace('-report.pdf', '')
    cell_type, direction = stem.split('-')
    grna_dir = os.path.join(os.path.dirname(outdir), '02-grna')

    print(f'=== Summary | Cell type: {cell_type} | Direction: {direction} ===', flush=True)

    # Load optimization reports for this cell_type x direction
    pattern = os.path.join(grna_dir, f'*-{cell_type}-{direction}-optimization_report.tsv')
    report_files = sorted(glob.glob(pattern))
    dfs = []
    for f in report_files:
        try:
            df = pd.read_csv(f, sep='\t')
            if df.empty or 'feature' not in df.columns:
                continue
            dfs.append(df)
        except Exception:
            continue
    long_df = pd.concat(dfs, ignore_index=True)
    print(f'Loaded {len(dfs)} reports, {long_df["grna_name"].nunique()} unique gRNAs', flush=True)

    # Wide format: one row per gRNA, one column per feature weight
    wide = (long_df.pivot_table(
                index=['grna_id','grna_name','tf_name','auprc','baseline_auprc'],
                columns='feature', values='weight')
            .reset_index())
    wide.columns.name = None
    wide['delta_auprc'] = wide['auprc'] - wide['baseline_auprc']

    feat_cols = [c for c in long_df['feature'].unique() if c != 'bias']
    feat_cols_sorted = wide[feat_cols].abs().mean().sort_values(ascending=False).index.tolist()

    # ── Tables ───────────────────────────────────────────────────────────────

    run_cols = ['grna_id','grna_name','tf_name','auprc','baseline_auprc','delta_auprc','bias'] + feat_cols_sorted
    wide[[c for c in run_cols if c in wide.columns]].to_csv(
        os.path.join(outdir, f'{stem}-per_run_summary.tsv'), sep='\t', index=False)

    tf_summary = (wide.groupby('tf_name')
                  .agg(n_grnas=('grna_name','nunique'),
                       mean_auprc=('auprc','mean'),
                       mean_baseline_auprc=('baseline_auprc','mean'),
                       mean_delta_auprc=('delta_auprc','mean'),
                       **{f'mean_{c}': (c,'mean') for c in feat_cols_sorted})
                  .reset_index()
                  .sort_values('mean_delta_auprc', ascending=False))
    tf_summary.to_csv(os.path.join(outdir, f'{stem}-per_tf_summary.tsv'), sep='\t', index=False)

    feat_rows = []
    for feat in feat_cols_sorted:
        vals = wide[feat].dropna()
        feat_rows.append({
            'feature':         feat,
            'mean_weight':     round(vals.mean(), 4),
            'std_weight':      round(vals.std(), 4),
            'median_weight':   round(vals.median(), 4),
            'mean_abs_weight': round(vals.abs().mean(), 4),
            'pct_positive':    round((vals > 0).mean() * 100, 1),
        })
    feat_summary = pd.DataFrame(feat_rows).sort_values('mean_abs_weight', ascending=False)
    feat_summary.to_csv(os.path.join(outdir, f'{stem}-feature_summary.tsv'), sep='\t', index=False)
    print('Written tables', flush=True)

    # ── Plots ─────────────────────────────────────────────────────────────────

    title_prefix = f'{cell_type}  |  {direction}'

    with PdfPages(outfile) as pdf:

        # Page 1: AUPRC improvement histogram
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.hist(wide['delta_auprc'], bins=30, color='steelblue', edgecolor='white', linewidth=0.4)
        ax.axvline(wide['delta_auprc'].mean(), color='tomato', linewidth=1.5, linestyle='--',
                   label=f'mean={wide["delta_auprc"].mean():.3f}')
        ax.set_xlabel('ΔAUPRC (optimized − baseline)')
        ax.set_ylabel('gRNAs')
        ax.set_title(f'{title_prefix}\nAUPRC improvement distribution')
        ax.legend(fontsize=9)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 2: Baseline vs optimized AUPRC scatterplot
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.scatter(wide['baseline_auprc'], wide['auprc'], alpha=0.5, s=20, color='steelblue')
        lims = [min(wide['baseline_auprc'].min(), wide['auprc'].min()) - 0.01,
                max(wide['baseline_auprc'].max(), wide['auprc'].max()) + 0.01]
        ax.plot(lims, lims, 'k--', linewidth=0.8, label='y=x')
        ax.set_xlabel('Baseline AUPRC')
        ax.set_ylabel('Optimized AUPRC')
        ax.set_title(f'{title_prefix}\nBaseline vs optimized AUPRC')
        ax.legend(fontsize=9)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 3: Per-TF mean delta AUPRC (sorted)
        tf_plot = tf_summary.set_index('tf_name')['mean_delta_auprc'].sort_values(ascending=True)
        colors = ['steelblue' if v >= 0.08 else ('lightsteelblue' if v >= 0.05 else 'lightgray')
                  for v in tf_plot.values]
        fig, ax = plt.subplots(figsize=(8, max(6, len(tf_plot) * 0.22)))
        ax.barh(range(len(tf_plot)), tf_plot.values, color=colors)
        ax.set_yticks(range(len(tf_plot)))
        ax.set_yticklabels(tf_plot.index, fontsize=7)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.axvline(wide['delta_auprc'].mean(), color='tomato', linewidth=1, linestyle='--',
                   label=f'mean={wide["delta_auprc"].mean():.3f}')
        ax.set_xlabel('Mean ΔAUPRC across gRNAs')
        ax.set_title(f'{title_prefix}\nPer-TF AUPRC improvement')
        ax.legend(fontsize=8)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 4: Feature mean weight ± std
        means = wide[feat_cols_sorted].mean()
        stds  = wide[feat_cols_sorted].std()
        colors = ['steelblue' if m >= 0 else 'tomato' for m in means.values]
        fig, ax = plt.subplots(figsize=(8, max(4, len(feat_cols_sorted) * 0.38)))
        ax.barh(range(len(feat_cols_sorted)), means.values, xerr=stds.values,
                color=colors, capsize=3, error_kw={'linewidth': 0.8})
        ax.set_yticks(range(len(feat_cols_sorted)))
        ax.set_yticklabels(feat_cols_sorted, fontsize=9)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Weight (mean ± std)')
        ax.set_title(f'{title_prefix}\nFeature weight summary (sorted by |mean|)')
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 5: Feature weight direction consistency (% positive)
        pct_pos = (wide[feat_cols_sorted] > 0).mean() * 100
        colors = ['steelblue' if p >= 50 else 'tomato' for p in pct_pos.values]
        fig, ax = plt.subplots(figsize=(8, max(4, len(feat_cols_sorted) * 0.38)))
        ax.barh(range(len(feat_cols_sorted)), pct_pos.values, color=colors)
        ax.set_yticks(range(len(feat_cols_sorted)))
        ax.set_yticklabels(feat_cols_sorted, fontsize=9)
        ax.axvline(50, color='black', linewidth=0.8, linestyle='--', label='50%')
        ax.set_xlim(0, 100)
        ax.set_xlabel('% of gRNAs with positive weight')
        ax.set_title(f'{title_prefix}\nFeature weight direction consistency')
        ax.legend(fontsize=8)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 6: Feature weight distributions (boxplot per feature)
        fig, ax = plt.subplots(figsize=(max(8, len(feat_cols_sorted) * 0.7), 5))
        data = [wide[f].dropna().values for f in feat_cols_sorted]
        bp = ax.boxplot(data, patch_artist=True, medianprops=dict(color='black', linewidth=1.5))
        for patch, f in zip(bp['boxes'], feat_cols_sorted):
            patch.set_facecolor('steelblue' if wide[f].mean() >= 0 else 'tomato')
            patch.set_alpha(0.6)
        ax.set_xticks(range(1, len(feat_cols_sorted)+1))
        ax.set_xticklabels(feat_cols_sorted, rotation=40, ha='right', fontsize=8)
        ax.axhline(0, color='black', linewidth=0.8, linestyle='--')
        ax.set_ylabel('Weight')
        ax.set_title(f'{title_prefix}\nFeature weight distributions')
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 7: TF × feature weight heatmap (TFs sorted by mean delta AUPRC)
        heatmap_df = wide.groupby('tf_name')[feat_cols_sorted].mean()
        heatmap_df = heatmap_df.loc[tf_summary['tf_name'].values]
        vmax = np.percentile(np.abs(heatmap_df.values), 95)
        fig, ax = plt.subplots(figsize=(max(8, len(feat_cols_sorted) * 0.55),
                                        max(6, len(heatmap_df) * 0.22)))
        im = ax.imshow(heatmap_df.values, aspect='auto', cmap='RdBu_r', vmin=-vmax, vmax=vmax)
        ax.set_xticks(range(len(feat_cols_sorted)))
        ax.set_xticklabels(feat_cols_sorted, rotation=40, ha='right', fontsize=8)
        ax.set_yticks(range(len(heatmap_df)))
        ax.set_yticklabels(heatmap_df.index, fontsize=7)
        plt.colorbar(im, ax=ax, label='Mean weight', shrink=0.5)
        ax.set_title(f'{title_prefix}\nTF × feature weight heatmap (TFs sorted by ΔAUPRC)')
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

    print(f'Written report PDF to {outfile}', flush=True)


#############################################
########## 5. Run CMA-ES global model
#############################################

def runCmaEsGlobal(infiles, outfile):

    import pickle
    import os
    import random
    from collections import defaultdict
    import cma
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from sklearn.metrics import average_precision_score, precision_recall_curve

    candidates_file  = infiles[0]
    grna_labels_file = infiles[1]
    outdir   = os.path.dirname(outfile)
    basename = os.path.basename(outfile)
    # Path: .../04-global/{cell_type}-{direction}-optimization_report.tsv
    stem = basename.replace('-optimization_report.tsv', '')
    cell_type, direction = stem.split('-')

    with open(grna_labels_file, 'rb') as f:
        grna_labels = pickle.load(f)

    grna_info    = grna_labels['grna_info']
    grna_pos     = grna_labels[f'grna_pos_{direction}']
    grna_neg     = grna_labels[f'grna_neg_{direction}']
    grna_to_tf   = grna_labels['grna_to_tf']
    tf_to_datasets = grna_labels['tf_to_datasets']
    feature_cols = grna_labels['feature_cols']

    print(f'=== Global model | Cell type: {cell_type} | Direction: {direction} ===', flush=True)

    # Keep only gRNAs that have both pos/neg labels and ChIP datasets
    valid_ids = [
        gid for gid in grna_info
        if gid in grna_pos and gid in grna_neg
        and len(grna_pos[gid]) > 0 and len(grna_neg[gid]) > 0
        and grna_to_tf.get(gid, '') in tf_to_datasets
    ]
    print(f'Valid gRNAs: {len(valid_ids)}', flush=True)

    # Train/test split: max 2 gRNAs per TF for training, rest for testing
    rng = random.Random(42)
    tf_to_grnas = defaultdict(list)
    for gid in valid_ids:
        tf_to_grnas[grna_to_tf[gid]].append(gid)

    train_ids, test_ids = [], []
    for tf, gids in sorted(tf_to_grnas.items()):
        shuffled = rng.sample(gids, len(gids))
        train_ids.extend(shuffled[:2])
        test_ids.extend(shuffled[2:])

    print(f'Train gRNAs: {len(train_ids)} | Test gRNAs: {len(test_ids)}', flush=True)

    # Load candidates and filter to this cell type
    candidates_df = pd.read_parquet(candidates_file)
    cands_ct = candidates_df[candidates_df['cell_type'] == cell_type].copy()

    # Compute global normalization across all candidates for this cell_type.
    # n_datasets cannot be globalized (it's per-TF), so we normalize the base
    # features globally and add n_datasets with its own global stats afterward.
    feature_cols_ext = feature_cols + ['n_datasets']

    # Build per-TF feature matrices (once, outside CMA-ES loop)
    all_tfs = set(grna_to_tf[gid] for gid in train_ids + test_ids)
    tf_matrices = {}

    # Collect all deduplicated candidates across TFs to compute global normalization
    print('Pre-computing per-TF candidate matrices...', flush=True)
    tf_cands_list = []
    tf_raw_cands  = {}
    for tf_name in sorted(all_tfs):
        ds_ids = tf_to_datasets[tf_name]
        cands = cands_ct[cands_ct['dataset_id'].isin(ds_ids)].copy()
        if len(cands) == 0:
            continue
        n_ds = (cands.groupby(['atac_peak_id', 'gene_id'])['dataset_id']
                .nunique().rename('n_datasets').reset_index())
        cands['abs_z'] = cands['multiome_z'].abs()
        cands = (cands.sort_values('abs_z', ascending=False)
                 .drop_duplicates(subset=['atac_peak_id', 'gene_id'])
                 .drop(columns='abs_z')
                 .reset_index(drop=True))
        cands = cands.merge(n_ds, on=['atac_peak_id', 'gene_id'], how='left')
        tf_raw_cands[tf_name] = cands
        tf_cands_list.append(cands[feature_cols_ext])

    # Global normalization across all TFs' deduplicated candidates
    all_feats = pd.concat(tf_cands_list, ignore_index=True)
    feat_means = all_feats.mean().values.astype(np.float64)
    feat_stds  = all_feats.std().values.astype(np.float64)
    feat_stds[feat_stds == 0] = 1.0

    for tf_name, cands in tf_raw_cands.items():
        X = cands[feature_cols_ext].values.astype(np.float64)
        X = (X - feat_means) / feat_stds
        X = np.hstack([np.ones((len(X), 1)), X])
        gene_arr = cands['gene_id'].values.astype(np.int64)
        unique_genes, gene_inv = np.unique(gene_arr, return_inverse=True)
        sort_order      = np.argsort(gene_inv, kind='stable')
        sorted_gene_inv = gene_inv[sort_order]
        X_sorted        = X[sort_order]
        segment_starts  = np.searchsorted(sorted_gene_inv, np.arange(len(unique_genes))).astype(np.int64)
        tf_matrices[tf_name] = {
            'X_sorted':       X_sorted,
            'segment_starts': segment_starts,
            'unique_genes':   unique_genes,
        }
        print(f'  {tf_name}: {len(cands):,} peak×gene pairs', flush=True)

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    def grna_auprc(theta, gid):
        tf = grna_to_tf[gid]
        if tf not in tf_matrices:
            return None
        mat          = tf_matrices[tf]
        pos          = grna_pos[gid]
        neg          = grna_neg[gid]
        eval_set     = pos | neg
        unique_genes = mat['unique_genes']
        mask         = np.array([g in eval_set for g in unique_genes])
        if not mask.any():
            return None
        y_true = np.array([1 if g in pos else 0 for g in unique_genes[mask]])
        if y_true.sum() == 0:
            return None
        s            = sigmoid(mat['X_sorted'] @ theta)
        gene_strength = np.add.reduceat(s, mat['segment_starts'])
        y_score      = gene_strength[mask]
        return average_precision_score(y_true, y_score)

    def J_global(theta, gids):
        auprcs = [a for gid in gids for a in [grna_auprc(theta, gid)] if a is not None]
        return np.mean(auprcs) if auprcs else 0.0

    theta0        = np.zeros(len(feature_cols_ext) + 1)  # +1 for bias
    baseline_train = J_global(theta0, train_ids)
    print(f'Baseline train AUPRC: {baseline_train:.4f}', flush=True)

    es = cma.CMAEvolutionStrategy(theta0, 0.5, {
        'maxiter':   500,
        'tolx':      1e-6,
        'verbose':   1,
        'verb_disp': 50,
    })
    es.optimize(lambda t: -J_global(np.asarray(t), train_ids))
    theta_star = np.asarray(es.result.xbest)

    final_train_auprc = J_global(theta_star, train_ids)
    final_test_auprc  = J_global(theta_star, test_ids) if test_ids else float('nan')
    baseline_test     = J_global(theta0, test_ids)     if test_ids else float('nan')
    print(f'Optimized train AUPRC: {final_train_auprc:.4f}', flush=True)
    print(f'Optimized test  AUPRC: {final_test_auprc:.4f}', flush=True)

    np.save(os.path.join(outdir, f'{stem}-theta_star.npy'),  theta_star)
    np.save(os.path.join(outdir, f'{stem}-feat_means.npy'), feat_means)
    np.save(os.path.join(outdir, f'{stem}-feat_stds.npy'),  feat_stds)

    feature_names = ['bias'] + feature_cols_ext
    report_df = pd.DataFrame([{
        'feature':            fname,
        'weight':             round(w, 6),
        'mean_train_auprc':   round(final_train_auprc, 4),
        'mean_test_auprc':    round(final_test_auprc,  4) if not np.isnan(final_test_auprc) else None,
        'baseline_train_auprc': round(baseline_train, 4),
        'n_train_grnas':      len(train_ids),
        'n_test_grnas':       len(test_ids),
    } for fname, w in zip(feature_names, theta_star)])
    report_df.to_csv(outfile, sep='\t', index=False)
    print(f'Written optimization report to {outfile}', flush=True)

    # Per-gRNA AUPRC report
    grna_rows = []
    for split, gids in [('train', train_ids), ('test', test_ids)]:
        for gid in gids:
            info  = grna_info[gid]
            auprc = grna_auprc(theta_star, gid)
            base  = grna_auprc(theta0, gid)
            if auprc is None:
                continue
            grna_rows.append({
                'grna_id':        gid,
                'grna_name':      info['grna_name'],
                'tf_name':        info['tf_name'],
                'split':          split,
                'auprc':          round(auprc, 4),
                'baseline_auprc': round(base, 4) if base is not None else None,
            })
    grna_auprc_df = pd.DataFrame(grna_rows)
    grna_auprc_file = os.path.join(outdir, f'{stem}-grna_auprc.tsv')
    grna_auprc_df.to_csv(grna_auprc_file, sep='\t', index=False)
    print(f'Written per-gRNA AUPRC to {grna_auprc_file}', flush=True)

    # PDF report
    pdf_path = os.path.join(outdir, f'{stem}-report.pdf')
    with PdfPages(pdf_path) as pdf:

        title_prefix = f'Global model  |  {cell_type}  |  {direction}'

        # Page 1: feature weights
        w_feat = theta_star[1:]
        n_feat = feature_names[1:]
        order  = np.argsort(np.abs(w_feat))[::-1][:30]
        w_plot = w_feat[order][::-1]
        n_plot = [n_feat[i] for i in order][::-1]
        colors = ['steelblue' if w >= 0 else 'tomato' for w in w_plot]
        fig, ax = plt.subplots(figsize=(8, max(4, len(n_plot) * 0.32)))
        ax.barh(range(len(n_plot)), w_plot, color=colors)
        ax.set_yticks(range(len(n_plot)))
        ax.set_yticklabels(n_plot, fontsize=8)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Weight')
        ax.set_title(f'{title_prefix}\nFeature weights (top 30 by |weight|)')
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # Page 2: mean PR curves — train vs test vs baseline
        def mean_pr_curve(theta, gids):
            all_true, all_score = [], []
            for gid in gids:
                tf = grna_to_tf[gid]
                if tf not in tf_matrices:
                    continue
                mat  = tf_matrices[tf]
                pos  = grna_pos[gid]; neg = grna_neg[gid]
                mask = np.array([g in (pos | neg) for g in mat['unique_genes']])
                if not mask.any():
                    continue
                y_true = np.array([1 if g in pos else 0 for g in mat['unique_genes'][mask]])
                if y_true.sum() == 0:
                    continue
                s  = sigmoid(mat['X_sorted'] @ theta)
                gs = np.add.reduceat(s, mat['segment_starts'])
                all_true.append(y_true)
                all_score.append(gs[mask])
            if not all_true:
                return np.array([0, 1]), np.array([0, 0])
            return precision_recall_curve(
                np.concatenate(all_true), np.concatenate(all_score))[:2][::-1]

        prec_tr, rec_tr = mean_pr_curve(theta_star, train_ids)
        prec_te, rec_te = mean_pr_curve(theta_star, test_ids) if test_ids else (np.array([0,1]), np.array([0,0]))
        prec_b,  rec_b  = mean_pr_curve(theta0, train_ids)
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.plot(rec_tr, prec_tr, color='steelblue', label=f'Train (AUPRC={final_train_auprc:.3f})')
        if test_ids:
            ax.plot(rec_te, prec_te, color='darkorange', label=f'Test  (AUPRC={final_test_auprc:.3f})')
        ax.plot(rec_b,  prec_b,  color='gray', linestyle='--', label=f'Baseline (AUPRC={baseline_train:.3f})')
        ax.set_xlabel('Recall')
        ax.set_ylabel('Precision')
        ax.set_title(f'{title_prefix}\nPrecision-Recall curves')
        ax.legend()
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # Page 3: per-gRNA AUPRC distribution — train vs test
        if not grna_auprc_df.empty:
            groups = [grna_auprc_df[grna_auprc_df['split'] == s]['auprc'].values for s in ['train', 'test']]
            labels = [f'train (n={len(train_ids)})', f'test (n={len(test_ids)})']
            groups = [g for g in groups if len(g) > 0]
            labels = [l for g, l in zip(groups, labels) if len(g) > 0]
            if groups:
                fig, ax = plt.subplots(figsize=(5, 5))
                ax.boxplot(groups, tick_labels=labels, patch_artist=True,
                           boxprops=dict(facecolor='lightgray'), medianprops=dict(color='black'))
                ax.set_ylabel('AUPRC')
                ax.set_title(f'{title_prefix}\nPer-gRNA AUPRC at theta_star')
                fig.tight_layout()
                pdf.savefig(fig)
                plt.close(fig)

    print(f'Written report PDF to {pdf_path}', flush=True)


#############################################
########## 6. Summarize global model results
#############################################

def summarizeCmaEsGlobal(infiles, outfile):

    import os
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    opt_report_file = infiles[0]
    grna_auprc_file = infiles[1]
    outdir   = os.path.dirname(outfile)
    basename = os.path.basename(outfile)
    stem     = basename.replace('-report.pdf', '')
    cell_type, direction = stem.split('-')

    print(f'=== Global summary | Cell type: {cell_type} | Direction: {direction} ===', flush=True)

    opt  = pd.read_csv(opt_report_file, sep='\t')
    grna = pd.read_csv(grna_auprc_file, sep='\t')
    grna['delta_auprc'] = grna['auprc'] - grna['baseline_auprc']

    feat_cols     = [f for f in opt['feature'] if f != 'bias']
    weights_feat  = (opt.set_index('feature').loc[feat_cols, 'weight']
                     .sort_values(key=lambda s: s.abs(), ascending=False))

    mean_train_auprc     = opt['mean_train_auprc'].iloc[0]
    mean_test_auprc      = opt['mean_test_auprc'].iloc[0]
    baseline_train_auprc = opt['baseline_train_auprc'].iloc[0]
    n_train = int(opt['n_train_grnas'].iloc[0])
    n_test  = int(opt['n_test_grnas'].iloc[0])

    title_prefix = f'Global model  |  {cell_type}  |  {direction}'

    with PdfPages(outfile) as pdf:

        # Page 1: AUPRC boxplot — baseline / train / test
        train_auprc    = grna[grna['split'] == 'train']['auprc'].values
        test_auprc     = grna[grna['split'] == 'test']['auprc'].values
        train_baseline = grna[grna['split'] == 'train']['baseline_auprc'].values
        groups = [train_baseline, train_auprc, test_auprc]
        labels = [f'Baseline\n(n={n_train})', f'Train\n(n={n_train})', f'Test\n(n={n_test})']
        box_colors = ['lightgray', 'steelblue', 'darkorange']
        fig, ax = plt.subplots(figsize=(6, 5))
        bp = ax.boxplot(groups, patch_artist=True, medianprops=dict(color='black', linewidth=1.5))
        for patch, color in zip(bp['boxes'], box_colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)
        ax.set_xticks(range(1, 4))
        ax.set_xticklabels(labels, fontsize=9)
        ax.set_ylabel('AUPRC')
        ax.set_title(f'{title_prefix}\nAUPRC distribution: baseline / train / test')
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 2: Baseline vs optimized AUPRC scatter (colored by split)
        fig, ax = plt.subplots(figsize=(6, 5))
        for split, color, label in [('train', 'steelblue', f'Train (n={n_train})'),
                                     ('test',  'darkorange', f'Test (n={n_test})')]:
            sub = grna[grna['split'] == split]
            ax.scatter(sub['baseline_auprc'], sub['auprc'], alpha=0.55, s=22,
                       color=color, label=label, zorder=3)
        lims = [grna['baseline_auprc'].min() - 0.01,
                max(grna['auprc'].max(), grna['baseline_auprc'].max()) + 0.01]
        ax.plot(lims, lims, 'k--', linewidth=0.8, label='y=x')
        ax.set_xlabel('Baseline AUPRC')
        ax.set_ylabel('Optimized AUPRC')
        ax.set_title(f'{title_prefix}\nBaseline vs optimized AUPRC')
        ax.legend(fontsize=9)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 3: Per-gRNA delta AUPRC ranked bar (sorted, colored by split)
        grna_sorted = grna.sort_values('delta_auprc', ascending=True).reset_index(drop=True)
        bar_colors  = ['darkorange' if s == 'test' else 'steelblue' for s in grna_sorted['split']]
        train_delta_mean = grna[grna['split'] == 'train']['delta_auprc'].mean()
        test_delta_mean  = grna[grna['split'] == 'test']['delta_auprc'].mean()
        fig, ax = plt.subplots(figsize=(8, max(6, len(grna_sorted) * 0.18)))
        ax.barh(range(len(grna_sorted)), grna_sorted['delta_auprc'], color=bar_colors, alpha=0.8)
        ax.set_yticks(range(len(grna_sorted)))
        ax.set_yticklabels(grna_sorted['grna_name'], fontsize=6)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.axvline(train_delta_mean, color='steelblue', linewidth=1, linestyle='--',
                   label=f'train mean={train_delta_mean:.3f}')
        ax.axvline(test_delta_mean, color='darkorange', linewidth=1, linestyle='--',
                   label=f'test mean={test_delta_mean:.3f}')
        ax.set_xlabel('ΔAUPRC (optimized − baseline)')
        ax.set_title(f'{title_prefix}\nPer-gRNA ΔAUPRC (blue=train, orange=test)')
        ax.legend(fontsize=8)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 4: Feature weights (sorted by |weight|, bias excluded)
        colors_w = ['steelblue' if w >= 0 else 'tomato' for w in weights_feat.values]
        fig, ax = plt.subplots(figsize=(8, max(4, len(weights_feat) * 0.38)))
        ax.barh(range(len(weights_feat)), weights_feat.values, color=colors_w)
        ax.set_yticks(range(len(weights_feat)))
        ax.set_yticklabels(weights_feat.index, fontsize=9)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Weight')
        ax.set_title(f'{title_prefix}\nGlobal feature weights (sorted by |weight|)')
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 5: Per-TF mean delta AUPRC — train and test bars side by side
        tf_delta   = (grna.groupby(['tf_name','split'])['delta_auprc']
                      .mean().unstack(fill_value=np.nan))
        overall    = grna.groupby('tf_name')['delta_auprc'].mean()
        tf_delta   = tf_delta.loc[overall.sort_values().index]
        y = np.arange(len(tf_delta))
        h = 0.35
        fig, ax = plt.subplots(figsize=(8, max(6, len(tf_delta) * 0.22)))
        if 'train' in tf_delta.columns:
            ax.barh(y + h/2, tf_delta['train'].fillna(0), height=h,
                    color='steelblue', alpha=0.8, label='train')
        if 'test' in tf_delta.columns:
            ax.barh(y - h/2, tf_delta['test'].fillna(0), height=h,
                    color='darkorange', alpha=0.8, label='test')
        ax.set_yticks(y)
        ax.set_yticklabels(tf_delta.index, fontsize=7)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Mean ΔAUPRC')
        ax.set_title(f'{title_prefix}\nPer-TF mean ΔAUPRC (train vs test)')
        ax.legend(fontsize=8)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

    print(f'Written global summary PDF to {outfile}', flush=True)


#############################################
########## 7. Run CMA-ES multi-start (landscape diagnostic)
#############################################

def runCmaEsGrnaMultiStart(infiles, outfile):

    import pickle
    import os
    import cma
    from sklearn.metrics import average_precision_score

    candidates_file  = infiles[0]
    grna_labels_file = infiles[1]
    outdir   = os.path.dirname(outfile)
    basename = os.path.basename(outfile)
    # Path: .../07-grna_multistart/{grna_name}-{cell_type}-{direction}-seed{seed}-optimization_report.tsv
    stem = basename.replace('-optimization_report.tsv', '')
    run_stem, seed_str = stem.rsplit('-seed', 1)
    seed_val = int(seed_str)
    grna_name_from_path, cell_type, direction = run_stem.rsplit('-', 2)

    with open(grna_labels_file, 'rb') as f:
        grna_labels = pickle.load(f)

    grna_id = next((gid for gid, inf in grna_labels['grna_info'].items() if inf.get('grna_name') == grna_name_from_path), None)
    info         = grna_labels['grna_info'].get(grna_id)
    pos_genes    = grna_labels[f'grna_pos_{direction}'].get(grna_id, set())
    neg_genes    = grna_labels[f'grna_neg_{direction}'].get(grna_id, set())
    tf_ds_ids    = grna_labels['tf_to_datasets'].get(info['tf_name'] if info else '', set())
    feature_cols = grna_labels['feature_cols']

    grna_name = info['grna_name'] if info else grna_name_from_path
    tf_name   = info['tf_name']   if info else 'unknown'
    print(f'=== multi-start: {grna_name} | {cell_type} | {direction} | seed={seed_val} ===', flush=True)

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

    n_ds = (cands.groupby(['atac_peak_id', 'gene_id'])['dataset_id']
            .nunique().rename('n_datasets').reset_index())
    cands['abs_z'] = cands['multiome_z'].abs()
    cands = (cands.sort_values('abs_z', ascending=False)
             .drop_duplicates(subset=['atac_peak_id', 'gene_id'])
             .drop(columns='abs_z')
             .reset_index(drop=True))
    cands = cands.merge(n_ds, on=['atac_peak_id', 'gene_id'], how='left')
    feature_cols = feature_cols + ['n_datasets']

    X = cands[feature_cols].values.astype(np.float64)
    feat_means = X.mean(axis=0)
    feat_stds  = X.std(axis=0)
    feat_stds[feat_stds == 0] = 1.0
    X = (X - feat_means) / feat_stds
    X = np.hstack([np.ones((len(X), 1)), X])

    gene_arr = cands['gene_id'].values.astype(np.int64)
    unique_genes, gene_inv = np.unique(gene_arr, return_inverse=True)
    sort_order      = np.argsort(gene_inv, kind='stable')
    sorted_gene_inv = gene_inv[sort_order]
    X_sorted        = X[sort_order]
    segment_starts  = np.searchsorted(sorted_gene_inv, np.arange(len(unique_genes))).astype(np.int64)

    def sigmoid(v):
        return 1.0 / (1.0 + np.exp(-np.clip(v, -50.0, 50.0)))

    def J(theta):
        s_sorted      = sigmoid(X_sorted @ theta)
        gene_strength = np.add.reduceat(s_sorted, segment_starts)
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
        'seed':      seed_val,
    })
    es.optimize(lambda t: -J(np.asarray(t)))
    theta_star  = np.asarray(es.result.xbest)
    final_auprc = J(theta_star)
    print(f'Optimized AUPRC: {final_auprc:.4f}', flush=True)

    feature_names = ['bias'] + feature_cols
    report_df = pd.DataFrame([{
        'grna_id':        grna_id,
        'grna_name':      grna_name,
        'tf_name':        tf_name,
        'cell_type':      cell_type,
        'direction':      direction,
        'seed':           seed_val,
        'feature':        fname,
        'weight':         round(w, 6),
        'auprc':          round(final_auprc, 4),
        'baseline_auprc': round(baseline, 4),
    } for fname, w in zip(feature_names, theta_star)])
    report_df.to_csv(outfile, sep='\t', index=False)
    print(f'Written report to {outfile}', flush=True)


#############################################
########## 8. Summarize multi-start results
#############################################

def summarizeCmaEsGrnaMultiStart(infiles, outfile):

    import glob
    import os
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    outdir   = os.path.dirname(outfile)
    basename = os.path.basename(outfile)
    stem     = basename.replace('-report.pdf', '')
    # stem: {grna_name}-{cell_type}-{direction}
    grna_name_from_stem, cell_type, direction = stem.rsplit('-', 2)

    multistart_dir = os.path.join(os.path.dirname(outdir), '07-grna_multistart')
    pattern = os.path.join(multistart_dir, f'{grna_name_from_stem}-{cell_type}-{direction}-seed*-optimization_report.tsv')
    seed_files = sorted(glob.glob(pattern))

    dfs = []
    for f in seed_files:
        try:
            df = pd.read_csv(f, sep='\t')
            if df.empty or 'feature' not in df.columns:
                continue
            dfs.append(df)
        except Exception:
            continue

    if not dfs:
        print(f'No seed reports found for {stem} — skipping', flush=True)
        pd.DataFrame().to_csv(outfile.replace('-report.pdf', '-summary.tsv'), sep='\t', index=False)
        return

    long_df = pd.concat(dfs, ignore_index=True)
    n_seeds = long_df['seed'].nunique()
    print(f'{stem}: {n_seeds} seeds loaded', flush=True)

    feat_cols = [f for f in long_df['feature'].unique() if f != 'bias']

    # Wide: one row per seed, one column per feature weight
    wide = (long_df.pivot_table(
                index=['seed', 'auprc', 'baseline_auprc'],
                columns='feature', values='weight')
            .reset_index())
    wide.columns.name = None
    wide['delta_auprc'] = wide['auprc'] - wide['baseline_auprc']

    # Pairwise cosine similarity of theta vectors (bias excluded)
    W = wide[feat_cols].values.astype(float)
    norms = np.linalg.norm(W, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    W_norm = W / norms
    cos_matrix = W_norm @ W_norm.T

    # Regime classification thresholds
    auprc_thr  = 0.01
    cosine_thr = 0.90
    mean_offdiag_cosine = cos_matrix[np.triu_indices(n_seeds, k=1)].mean() if n_seeds > 1 else 1.0
    auprc_std = wide['auprc'].std()
    if mean_offdiag_cosine >= cosine_thr:
        regime = 'stable'
    elif auprc_std < auprc_thr:
        regime = 'flat_ridge'
    else:
        regime = 'multimodal'
    print(f'  mean cosine={mean_offdiag_cosine:.3f}  auprc_std={auprc_std:.4f}  regime={regime}', flush=True)

    # Write summary TSV
    summary_tsv = outfile.replace('-report.pdf', '-summary.tsv')
    wide.to_csv(summary_tsv, sep='\t', index=False)

    title_prefix = f'{grna_name_from_stem}  |  {cell_type}  |  {direction}'

    with PdfPages(outfile) as pdf:

        # Page 1: AUPRC across seeds (strip + box)
        fig, ax = plt.subplots(figsize=(5, 4))
        ax.axhline(wide['baseline_auprc'].iloc[0], color='grey', linestyle='--',
                   linewidth=0.8, label='baseline')
        ax.scatter(wide['seed'], wide['auprc'], color='steelblue', s=60, zorder=3)
        ax.set_xlabel('Seed')
        ax.set_ylabel('AUPRC')
        ax.set_title(f'{title_prefix}\nAUPRC across seeds  [{regime}]\n'
                     f'mean={wide["auprc"].mean():.4f}  std={auprc_std:.4f}')
        ax.legend(fontsize=9)
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 2: per-feature weight across seeds (lines)
        fig, ax = plt.subplots(figsize=(10, max(4, len(feat_cols) * 0.4)))
        for seed_i, row in wide.iterrows():
            weights = row[feat_cols].values.astype(float)
            ax.plot(weights, range(len(feat_cols)), alpha=0.6, linewidth=1,
                    marker='o', markersize=4)
        ax.set_yticks(range(len(feat_cols)))
        ax.set_yticklabels(feat_cols, fontsize=8)
        ax.axvline(0, color='black', linewidth=0.8)
        ax.set_xlabel('Weight')
        ax.set_title(f'{title_prefix}\nFeature weights across {n_seeds} seeds\n'
                     f'mean off-diagonal cosine = {mean_offdiag_cosine:.3f}')
        fig.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

        # Page 3: pairwise cosine similarity heatmap
        if n_seeds > 1:
            fig, ax = plt.subplots(figsize=(4, 3.5))
            im = ax.imshow(cos_matrix, vmin=-1, vmax=1, cmap='RdBu_r', aspect='auto')
            ax.set_xticks(range(n_seeds))
            ax.set_xticklabels([f's{s}' for s in wide['seed']], fontsize=8)
            ax.set_yticks(range(n_seeds))
            ax.set_yticklabels([f's{s}' for s in wide['seed']], fontsize=8)
            plt.colorbar(im, ax=ax, label='Cosine similarity', shrink=0.8)
            ax.set_title(f'{title_prefix}\nPairwise θ cosine similarity')
            fig.tight_layout()
            pdf.savefig(fig, bbox_inches='tight')
            plt.close(fig)

    print(f'Written report to {outfile}', flush=True)
