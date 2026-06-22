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

    active_grnas    = grna_table[grna_table['active'] == 1].copy()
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
    outdir    = os.path.dirname(outfile)
    cell_type = os.path.basename(outdir)
    basename  = os.path.basename(outfile)
    # Path: .../02-grna/{cell_type}/{grna_name}-{direction}-{cell_type}-optimization_report.tsv
    stem                = basename.replace(f'-{cell_type}-optimization_report.tsv', '')
    grna_name_from_path, direction = stem.rsplit('-', 1)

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
    cands['abs_z'] = cands['z'].abs()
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

