#################################################################
#################################################################
############### TF-PerturbSeq database - Python Support ############
#################################################################
#################################################################
##### Author: Denis Torre
##### Affiliation: Huangfu Laboratory,
##### Memorial Sloan Kettering Cancer Center

#############################################
########## 1. Load libraries
#############################################
##### 1. Python modules #####
import sqlite3
import pandas as pd
import numpy as np
import os
import time

##### 2. Custom modules #####
# Pipeline running

#############################################
########## 2. General Setup
#############################################
##### 1. Variables #####

# Column renames applied at load time for symlinked tables whose source files
# predate this rename and cannot be reprocessed through R.
LOAD_TIME_RENAMES = {
    'tf_peaks': {'start': 'chrom_start', 'end': 'chrom_end'},
}

# SQLite schema — FK constraints are declared but not enforced during bulk load
# (PRAGMA foreign_keys is turned on only for the verification pass)
SCHEMA = """
CREATE TABLE IF NOT EXISTS gene_table (
    gene_id                  INTEGER PRIMARY KEY,
    ensg_id                  TEXT,
    gene_name                TEXT,
    gene_biotype             TEXT,
    chr                      TEXT,
    chrom_start              INTEGER,
    chrom_end                INTEGER,
    description              TEXT,
    Other_designations       TEXT,
    Summary                  TEXT,
    in_perturbation_library  INTEGER,
    primary_gene             INTEGER
);

CREATE TABLE IF NOT EXISTS gene_tss_table (
    tss_id          INTEGER PRIMARY KEY,
    gene_id         INTEGER,
    chr             TEXT,
    tss_position    INTEGER,
    strand          TEXT,
    promoter_source TEXT,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS atac_peak_table (
    atac_peak_id   INTEGER PRIMARY KEY,
    chr            TEXT,
    chrom_start    INTEGER,
    chrom_end      INTEGER,
    atac_peak_name TEXT
);

CREATE TABLE IF NOT EXISTS atac_peak_counts (
    atac_peak_id    INTEGER,
    sample_name     TEXT,
    normalized_count REAL,
    zscore          REAL,
    FOREIGN KEY (atac_peak_id) REFERENCES atac_peak_table(atac_peak_id)
);

CREATE TABLE IF NOT EXISTS tf_dataset_table (
    dataset_id      INTEGER PRIMARY KEY,
    dataset         TEXT,
    tf_gene_name    TEXT,
    cell_type       TEXT,
    cell_type_group TEXT,
    extra           TEXT,
    source          TEXT
);

CREATE TABLE IF NOT EXISTS tf_dataset_gene_table (
    dataset_id  INTEGER,
    gene_id     INTEGER,
    match_type  TEXT,
    FOREIGN KEY (dataset_id) REFERENCES tf_dataset_table(dataset_id),
    FOREIGN KEY (gene_id)    REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS tf_peaks (
    peak_id      INTEGER PRIMARY KEY,
    chr          TEXT,
    chrom_start  INTEGER,
    chrom_end    INTEGER,
    tf_peak_name TEXT,
    strand       TEXT,
    source       TEXT,
    dataset_id   INTEGER,
    FOREIGN KEY (dataset_id) REFERENCES tf_dataset_table(dataset_id)
);

CREATE TABLE IF NOT EXISTS atac_tf_overlaps (
    overlap_id   INTEGER PRIMARY KEY,
    peak_id      INTEGER,
    atac_peak_id INTEGER,
    overlap_bp   INTEGER,
    FOREIGN KEY (peak_id)      REFERENCES tf_peaks(peak_id),
    FOREIGN KEY (atac_peak_id) REFERENCES atac_peak_table(atac_peak_id)
);

CREATE TABLE IF NOT EXISTS atac_tss_links (
    atac_peak_id INTEGER,
    tss_id       INTEGER,
    gene_id      INTEGER,
    distance_bp  INTEGER,
    FOREIGN KEY (atac_peak_id) REFERENCES atac_peak_table(atac_peak_id),
    FOREIGN KEY (tss_id)       REFERENCES gene_tss_table(tss_id),
    FOREIGN KEY (gene_id)      REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS tf_gene_binding_scores (
    dataset_id      INTEGER NOT NULL,
    gene_id         INTEGER NOT NULL,
    binding_score_A REAL    NOT NULL,
    binding_score_B REAL    NOT NULL,
    binding_score_C REAL    NOT NULL,
    binding_score_D REAL    NOT NULL,
    PRIMARY KEY (dataset_id, gene_id),
    FOREIGN KEY (dataset_id) REFERENCES tf_dataset_table(dataset_id),
    FOREIGN KEY (gene_id)    REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS tf_module_enrichment (
    gene_set_collection TEXT,
    tf_gene_name        TEXT,
    gene_set            TEXT,
    module_id           INTEGER,
    n_overlap           INTEGER,
    n_tf_targets        INTEGER,
    n_module_genes      INTEGER,
    n_total             INTEGER,
    pval_fisher         REAL,
    odds_ratio          REAL,
    chisq_stat          REAL,
    pval_chisq          REAL,
    padj_fisher         REAL,
    FOREIGN KEY (module_id)  REFERENCES module_table(module_id)
);

CREATE TABLE IF NOT EXISTS tf_dataset_module_enrichment (
    gene_set_collection TEXT,
    dataset             TEXT,
    dataset_id          INTEGER,
    tf_gene_name        TEXT,
    gene_set            TEXT,
    module_id           INTEGER,
    n_overlap           INTEGER,
    n_dataset_targets   INTEGER,
    n_module_genes      INTEGER,
    n_total             INTEGER,
    pval_fisher         REAL,
    odds_ratio          REAL,
    chisq_stat          REAL,
    pval_chisq          REAL,
    padj_fisher         REAL,
    FOREIGN KEY (dataset_id) REFERENCES tf_dataset_table(dataset_id),
    FOREIGN KEY (module_id)  REFERENCES module_table(module_id)
);

CREATE TABLE IF NOT EXISTS gmt_enrichment (
    gene_set_collection TEXT,
    tf_gene_name        TEXT,
    gene_id             INTEGER,
    gene_set            TEXT,
    n_overlap           INTEGER,
    n_tf_targets        INTEGER,
    n_module_genes      INTEGER,
    n_total             INTEGER,
    pval_fisher         REAL,
    odds_ratio          REAL,
    chisq_stat          REAL,
    pval_chisq          REAL,
    padj_fisher         REAL,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS multiome_atac_overlaps (
    atac_peak_id    INTEGER,
    gene_id         INTEGER,
    cell_type       TEXT,
    link_type       TEXT,
    distance_to_tss INTEGER,
    beta            REAL,
    se              REAL,
    z               REAL,
    p               REAL,
    boot_basic_p    REAL,
    padj            REAL,
    boot_basic_padj REAL,
    FOREIGN KEY (atac_peak_id) REFERENCES atac_peak_table(atac_peak_id),
    FOREIGN KEY (gene_id)      REFERENCES gene_table(gene_id)
);


CREATE TABLE IF NOT EXISTS grna_table (
    grna_id   INTEGER PRIMARY KEY,
    grna_name TEXT,
    gene_name TEXT,
    gene_id   INTEGER,
    active    INTEGER,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS de_results (
    grna_id INTEGER,
    gene_id INTEGER,
    coef    REAL,
    z_coef  REAL,
    padj    REAL,
    FOREIGN KEY (grna_id) REFERENCES grna_table(grna_id),
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS module_table (
    module_id   INTEGER PRIMARY KEY,
    module_name TEXT,
    source      TEXT,
    size        INTEGER
);

CREATE TABLE IF NOT EXISTS gene_module_table (
    gene_id   INTEGER,
    module_id INTEGER,
    FOREIGN KEY (gene_id)   REFERENCES gene_table(gene_id),
    FOREIGN KEY (module_id) REFERENCES module_table(module_id)
);

CREATE TABLE IF NOT EXISTS go_term_table (
    go_id        INTEGER PRIMARY KEY,
    go_accession TEXT,
    go_name      TEXT,
    namespace    TEXT,
    definition   TEXT,
    is_obsolete  INTEGER
);

CREATE TABLE IF NOT EXISTS go_gene_table (
    gene_id   INTEGER,
    go_id     INTEGER,
    evidence  TEXT,
    qualifier TEXT,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id),
    FOREIGN KEY (go_id)   REFERENCES go_term_table(go_id)
);

CREATE TABLE IF NOT EXISTS bulk_expression (
    gene_id INTEGER,
    sample_name TEXT,
    counts      REAL,
    tpm     REAL,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS gsea_grna_table (
    grna_id             INTEGER,
    gene_set_collection TEXT,
    gene_set            TEXT,
    module_collection   TEXT,
    module              TEXT,
    module_id           INTEGER,
    go_id               INTEGER,
    NES                 REAL,
    pval                REAL,
    padj                REAL,
    size                INTEGER,
    FOREIGN KEY (grna_id)   REFERENCES grna_table(grna_id),
    FOREIGN KEY (module_id) REFERENCES module_table(module_id),
    FOREIGN KEY (go_id)     REFERENCES go_term_table(go_id)
);

CREATE TABLE IF NOT EXISTS gsea_tf_table (
    gene_name           TEXT,
    gene_id             INTEGER,
    gene_set_collection TEXT,
    gene_set            TEXT,
    module_collection   TEXT,
    module              TEXT,
    module_id           INTEGER,
    go_id               INTEGER,
    direction           TEXT,
    n_grnas             INTEGER,
    mean_NES            REAL,
    min_padj            REAL,
    FOREIGN KEY (gene_id)   REFERENCES gene_table(gene_id),
    FOREIGN KEY (module_id) REFERENCES module_table(module_id),
    FOREIGN KEY (go_id)     REFERENCES go_term_table(go_id)
);

CREATE TABLE IF NOT EXISTS go_module_enrichment (
    module_id         INTEGER,
    source            TEXT,
    term_id           TEXT,
    go_id             INTEGER,
    term_name         TEXT,
    p_value           REAL,
    term_size         INTEGER,
    query_size        INTEGER,
    intersection_size INTEGER,
    term_precision    REAL,
    recall            REAL,
    FOREIGN KEY (module_id) REFERENCES module_table(module_id),
    FOREIGN KEY (go_id)     REFERENCES go_term_table(go_id)
);

CREATE TABLE IF NOT EXISTS gene_synonym (
    synonym      TEXT,
    gene_id      INTEGER,
    synonym_type TEXT,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS gene_publication_count (
    gene_id           INTEGER,
    publication_count INTEGER,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS gene_coexpression (
    gene_id_1 INTEGER,
    gene_id_2 INTEGER,
    z_score   REAL,
    FOREIGN KEY (gene_id_1) REFERENCES gene_table(gene_id),
    FOREIGN KEY (gene_id_2) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS module_description (
    module_id INTEGER PRIMARY KEY,
    title     TEXT,
    standard  TEXT,
    extended  TEXT,
    FOREIGN KEY (module_id) REFERENCES module_table(module_id)
);

CREATE TABLE IF NOT EXISTS ptm_dataset_table (
    ptm_dataset_id INTEGER PRIMARY KEY,
    dataset        TEXT,
    source         TEXT,
    ptm_name       TEXT,
    cell_type      TEXT,
    timepoint      TEXT
);

CREATE TABLE IF NOT EXISTS ptm_atac_links (
    ptm_dataset_id INTEGER,
    atac_peak_id   INTEGER,
    FOREIGN KEY (ptm_dataset_id) REFERENCES ptm_dataset_table(ptm_dataset_id),
    FOREIGN KEY (atac_peak_id)   REFERENCES atac_peak_table(atac_peak_id)
);

CREATE TABLE IF NOT EXISTS peak_gene_correlation (
    atac_peak_id INTEGER,
    gene_id      INTEGER,
    correlation  REAL,
    FOREIGN KEY (atac_peak_id) REFERENCES atac_peak_table(atac_peak_id),
    FOREIGN KEY (gene_id)      REFERENCES gene_table(gene_id)
);
"""

# FK verification: (label, parent_table, child_table, fk_col, pk_col, nullable)
FK_CHECKS = [
    ('gene_tss_table.gene_id → gene_table',
     'gene_table', 'gene_tss_table', 'gene_id', 'gene_id', False),

    ('tf_dataset_gene_table.dataset_id → tf_dataset_table',
     'tf_dataset_table', 'tf_dataset_gene_table', 'dataset_id', 'dataset_id', False),
    ('tf_dataset_gene_table.gene_id → gene_table',
     'gene_table', 'tf_dataset_gene_table', 'gene_id', 'gene_id', False),
    ('atac_peak_counts.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'atac_peak_counts', 'atac_peak_id', 'atac_peak_id', False),
    ('tf_peaks.dataset_id → tf_dataset_table',
     'tf_dataset_table', 'tf_peaks', 'dataset_id', 'dataset_id', False),
    ('atac_tf_overlaps.peak_id → tf_peaks',
     'tf_peaks', 'atac_tf_overlaps', 'peak_id', 'peak_id', False),
    ('atac_tf_overlaps.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'atac_tf_overlaps', 'atac_peak_id', 'atac_peak_id', False),
    ('atac_tss_links.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'atac_tss_links', 'atac_peak_id', 'atac_peak_id', False),
    ('atac_tss_links.tss_id → gene_tss_table',
     'gene_tss_table', 'atac_tss_links', 'tss_id', 'tss_id', False),
    ('atac_tss_links.gene_id → gene_table',
     'gene_table', 'atac_tss_links', 'gene_id', 'gene_id', False),
    ('tf_gene_binding_scores.dataset_id → tf_dataset_table',
     'tf_dataset_table', 'tf_gene_binding_scores', 'dataset_id', 'dataset_id', False),
    ('tf_gene_binding_scores.gene_id → gene_table',
     'gene_table', 'tf_gene_binding_scores', 'gene_id', 'gene_id', False),
    ('tf_module_enrichment.module_id → module_table',
     'module_table', 'tf_module_enrichment', 'module_id', 'module_id', True),
    ('tf_dataset_module_enrichment.dataset_id → tf_dataset_table',
     'tf_dataset_table', 'tf_dataset_module_enrichment', 'dataset_id', 'dataset_id', True),
    ('tf_dataset_module_enrichment.module_id → module_table',
     'module_table', 'tf_dataset_module_enrichment', 'module_id', 'module_id', True),
    ('gmt_enrichment.gene_id → gene_table',
     'gene_table', 'gmt_enrichment', 'gene_id', 'gene_id', True),
    ('multiome_atac_overlaps.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'multiome_atac_overlaps', 'atac_peak_id', 'atac_peak_id', False),
    ('multiome_atac_overlaps.gene_id → gene_table',
     'gene_table', 'multiome_atac_overlaps', 'gene_id', 'gene_id', False),
    ('grna_table.gene_id → gene_table',
     'gene_table', 'grna_table', 'gene_id', 'gene_id', True),
    ('de_results.grna_id → grna_table',
     'grna_table', 'de_results', 'grna_id', 'grna_id', False),
    ('de_results.gene_id → gene_table',
     'gene_table', 'de_results', 'gene_id', 'gene_id', False),
    ('gene_module_table.gene_id → gene_table',
     'gene_table', 'gene_module_table', 'gene_id', 'gene_id', True),
    ('gene_module_table.module_id → module_table',
     'module_table', 'gene_module_table', 'module_id', 'module_id', False),
    ('bulk_expression.gene_id → gene_table',
     'gene_table', 'bulk_expression', 'gene_id', 'gene_id', False),
    ('gsea_grna_table.grna_id → grna_table',
     'grna_table', 'gsea_grna_table', 'grna_id', 'grna_id', False),
    ('gsea_grna_table.module_id → module_table',
     'module_table', 'gsea_grna_table', 'module_id', 'module_id', True),
    ('gsea_grna_table.go_id → go_term_table',
     'go_term_table', 'gsea_grna_table', 'go_id', 'go_id', True),
    ('gsea_tf_table.gene_id → gene_table',
     'gene_table', 'gsea_tf_table', 'gene_id', 'gene_id', True),
    ('gsea_tf_table.module_id → module_table',
     'module_table', 'gsea_tf_table', 'module_id', 'module_id', True),
    ('gsea_tf_table.go_id → go_term_table',
     'go_term_table', 'gsea_tf_table', 'go_id', 'go_id', True),
    ('go_gene_table.gene_id → gene_table',
     'gene_table', 'go_gene_table', 'gene_id', 'gene_id', False),
    ('go_gene_table.go_id → go_term_table',
     'go_term_table', 'go_gene_table', 'go_id', 'go_id', False),
    ('go_module_enrichment.module_id → module_table',
     'module_table', 'go_module_enrichment', 'module_id', 'module_id', False),
    ('go_module_enrichment.go_id → go_term_table',
     'go_term_table', 'go_module_enrichment', 'go_id', 'go_id', True),
    ('gene_synonym.gene_id → gene_table',
     'gene_table', 'gene_synonym', 'gene_id', 'gene_id', False),
    ('gene_publication_count.gene_id → gene_table',
     'gene_table', 'gene_publication_count', 'gene_id', 'gene_id', False),
    ('gene_coexpression.gene_id_1 → gene_table',
     'gene_table', 'gene_coexpression', 'gene_id_1', 'gene_id', False),
    ('gene_coexpression.gene_id_2 → gene_table',
     'gene_table', 'gene_coexpression', 'gene_id_2', 'gene_id', False),
    ('module_description.module_id → module_table',
     'module_table', 'module_description', 'module_id', 'module_id', False),
    ('ptm_atac_links.ptm_dataset_id → ptm_dataset_table',
     'ptm_dataset_table', 'ptm_atac_links', 'ptm_dataset_id', 'ptm_dataset_id', False),
    ('ptm_atac_links.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'ptm_atac_links', 'atac_peak_id', 'atac_peak_id', False),
    ('peak_gene_correlation.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'peak_gene_correlation', 'atac_peak_id', 'atac_peak_id', False),
    ('peak_gene_correlation.gene_id → gene_table',
     'gene_table', 'peak_gene_correlation', 'gene_id', 'gene_id', False),
]

INDEXES = [
    # gene_table
    'CREATE INDEX IF NOT EXISTS idx_gene_table_ensg_id      ON gene_table(ensg_id)',
    'CREATE INDEX IF NOT EXISTS idx_gene_table_gene_name    ON gene_table(gene_name)',
    'CREATE INDEX IF NOT EXISTS idx_gene_table_primary      ON gene_table(gene_name, primary_gene)',
    # gene_tss_table
    'CREATE INDEX IF NOT EXISTS idx_gene_tss_gene_id        ON gene_tss_table(gene_id)',
    # atac_peak_counts
    'CREATE INDEX IF NOT EXISTS idx_atac_counts_peak_id     ON atac_peak_counts(atac_peak_id)',
    # tf_dataset_table

    'CREATE INDEX IF NOT EXISTS idx_tf_dataset_dataset      ON tf_dataset_table(dataset)',
    # tf_dataset_gene_table
    'CREATE INDEX IF NOT EXISTS idx_tf_dg_dataset_id        ON tf_dataset_gene_table(dataset_id)',
    'CREATE INDEX IF NOT EXISTS idx_tf_dg_gene_id           ON tf_dataset_gene_table(gene_id)',
    # tf_peaks
    'CREATE INDEX IF NOT EXISTS idx_tf_peaks_dataset_id     ON tf_peaks(dataset_id)',
    # atac_tf_overlaps
    'CREATE INDEX IF NOT EXISTS idx_atac_tf_peak_id         ON atac_tf_overlaps(peak_id)',
    'CREATE INDEX IF NOT EXISTS idx_atac_tf_atac_id         ON atac_tf_overlaps(atac_peak_id)',
    # atac_tss_links
    'CREATE INDEX IF NOT EXISTS idx_atac_tss_peak_id        ON atac_tss_links(atac_peak_id)',
    'CREATE INDEX IF NOT EXISTS idx_atac_tss_tss_id         ON atac_tss_links(tss_id)',
    'CREATE INDEX IF NOT EXISTS idx_atac_tss_gene_id        ON atac_tss_links(gene_id)',
    # tf_gene_binding_scores
    'CREATE INDEX IF NOT EXISTS idx_tf_bs_dataset_id        ON tf_gene_binding_scores(dataset_id)',
    'CREATE INDEX IF NOT EXISTS idx_tf_bs_gene_id           ON tf_gene_binding_scores(gene_id)',
    # tf_module_enrichment
    'CREATE INDEX IF NOT EXISTS idx_enrichment_tf_gene_name ON tf_module_enrichment(tf_gene_name)',
    'CREATE INDEX IF NOT EXISTS idx_enrichment_module_id    ON tf_module_enrichment(module_id)',
    # tf_dataset_module_enrichment
    'CREATE INDEX IF NOT EXISTS idx_tf_dataset_enr_dataset_id ON tf_dataset_module_enrichment(dataset_id)',
    'CREATE INDEX IF NOT EXISTS idx_tf_dataset_enr_module_id  ON tf_dataset_module_enrichment(module_id)',
    'CREATE INDEX IF NOT EXISTS idx_tf_dataset_enr_tf_gene_name ON tf_dataset_module_enrichment(tf_gene_name)',
    # gmt_enrichment
    'CREATE INDEX IF NOT EXISTS idx_gmt_tf_gene_name        ON gmt_enrichment(tf_gene_name)',
    'CREATE INDEX IF NOT EXISTS idx_gmt_gene_id             ON gmt_enrichment(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_gmt_gene_set_coll       ON gmt_enrichment(gene_set_collection)',
    # multiome_atac_overlaps
    'CREATE INDEX IF NOT EXISTS idx_multiome_atac_peak_id   ON multiome_atac_overlaps(atac_peak_id)',
    'CREATE INDEX IF NOT EXISTS idx_multiome_atac_gene_id   ON multiome_atac_overlaps(gene_id)',
    # grna_table
    'CREATE INDEX IF NOT EXISTS idx_grna_name               ON grna_table(grna_name)',
    'CREATE INDEX IF NOT EXISTS idx_grna_gene_id            ON grna_table(gene_id)',
    # de_results
    'CREATE INDEX IF NOT EXISTS idx_de_results_grna         ON de_results(grna_id)',
    'CREATE INDEX IF NOT EXISTS idx_de_results_gene         ON de_results(gene_id)',
    # module_table
    'CREATE INDEX IF NOT EXISTS idx_module_source           ON module_table(source)',
    # gene_module_table
    'CREATE INDEX IF NOT EXISTS idx_gene_module_gene_id     ON gene_module_table(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_gene_module_module_id   ON gene_module_table(module_id)',
    # bulk_expression
    'CREATE INDEX IF NOT EXISTS idx_bulk_expr_gene_id       ON bulk_expression(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_bulk_expr_sample        ON bulk_expression(sample_name)',
    # gsea_grna_table
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_grna_id       ON gsea_grna_table(grna_id)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_collection    ON gsea_grna_table(gene_set_collection)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_module        ON gsea_grna_table(module_collection, module)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_module_id     ON gsea_grna_table(module_id)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_go_id         ON gsea_grna_table(go_id)',
    # gsea_tf_table
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_gene_id         ON gsea_tf_table(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_collection      ON gsea_tf_table(gene_set_collection)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_module          ON gsea_tf_table(module_collection, module)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_module_id       ON gsea_tf_table(module_id)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_go_id           ON gsea_tf_table(go_id)',
    # go_gene_table
    'CREATE INDEX IF NOT EXISTS idx_go_gene_gene_id         ON go_gene_table(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_go_gene_go_id           ON go_gene_table(go_id)',
    'CREATE INDEX IF NOT EXISTS idx_go_gene_evidence        ON go_gene_table(evidence)',
    # go_term_table
    'CREATE INDEX IF NOT EXISTS idx_go_term_accession       ON go_term_table(go_accession)',
    'CREATE INDEX IF NOT EXISTS idx_go_term_namespace       ON go_term_table(namespace)',
    'CREATE INDEX IF NOT EXISTS idx_go_term_name            ON go_term_table(go_name)',
    # go_module_enrichment
    'CREATE INDEX IF NOT EXISTS idx_go_mod_enr_module_id    ON go_module_enrichment(module_id)',
    'CREATE INDEX IF NOT EXISTS idx_go_mod_enr_go_id        ON go_module_enrichment(go_id)',
    'CREATE INDEX IF NOT EXISTS idx_go_mod_enr_source       ON go_module_enrichment(source)',
    # gene_synonym
    'CREATE INDEX IF NOT EXISTS idx_gene_synonym_synonym     ON gene_synonym(synonym)',
    'CREATE INDEX IF NOT EXISTS idx_gene_synonym_gene_id     ON gene_synonym(gene_id)',
    # gene_publication_count
    'CREATE INDEX IF NOT EXISTS idx_pub_count_gene_id        ON gene_publication_count(gene_id)',
    # gene_coexpression
    'CREATE INDEX IF NOT EXISTS idx_coexp_gene_id_1          ON gene_coexpression(gene_id_1)',
    'CREATE INDEX IF NOT EXISTS idx_coexp_gene_id_2          ON gene_coexpression(gene_id_2)',
    # ptm_dataset_table
    'CREATE INDEX IF NOT EXISTS idx_ptm_dataset_ptm_name     ON ptm_dataset_table(ptm_name)',
    'CREATE INDEX IF NOT EXISTS idx_ptm_dataset_source       ON ptm_dataset_table(source)',
    # ptm_atac_links
    'CREATE INDEX IF NOT EXISTS idx_ptm_atac_dataset_id      ON ptm_atac_links(ptm_dataset_id)',
    'CREATE INDEX IF NOT EXISTS idx_ptm_atac_peak_id         ON ptm_atac_links(atac_peak_id)',
    # peak_gene_correlation
    'CREATE INDEX IF NOT EXISTS idx_pgcorr_atac_peak_id      ON peak_gene_correlation(atac_peak_id)',
    'CREATE INDEX IF NOT EXISTS idx_pgcorr_gene_id           ON peak_gene_correlation(gene_id)',
]

#######################################################
#######################################################
########## SQLite database
#######################################################
#######################################################

#############################################
########## 1. Create schema
#############################################

def _fmt(seconds):
    return f'{seconds:.1f}s'

def create_sqlite_schema(infiles, outfile):

    if os.path.exists(outfile):
        print(f'Removing existing database: {outfile}', flush=True)
        os.remove(outfile)

    print(f'Creating schema at {outfile}...', flush=True)
    with sqlite3.connect(outfile) as con:
        con.execute('PRAGMA page_size = 16384')      # must be set before any tables exist
        con.execute('PRAGMA journal_mode = WAL')
        con.execute('PRAGMA synchronous = NORMAL')
        con.execute('PRAGMA cache_size = -1000000')  # ~1 GB page cache
        con.executescript(SCHEMA)
        con.commit()
    n_tables = len(SCHEMA.split('CREATE TABLE')[1:])
    print(f'Schema created ({n_tables} tables)', flush=True)

#############################################
########## 2. Load data
#############################################

def load_sqlite_data(infiles, outfile):

    import sys

    t_total = time.time()

    log_path = outfile.replace('.log', '-progress.log')
    _log_fh = open(log_path, 'w', buffering=1)
    _orig_out, _orig_err = sys.stdout, sys.stderr
    sys.stdout = sys.stderr = _log_fh

    # Unpack infiles
    (gene_table_file, gene_tss_table_file,
     atac_peak_table_file, atac_peak_counts_file, atac_tss_links_file,
     multiome_atac_overlaps_file,
     tf_dataset_table_file, tf_dataset_gene_table_file, tf_peaks_file, atac_tf_overlaps_file,
     tf_gene_binding_scores_file,
     tf_module_enrichment_file, tf_dataset_module_enrichment_file, gmt_enrichment_file,
     grna_table_file, de_results_file,
     module_table_file, gene_module_table_file, go_term_table_file,
     go_module_enrichment_file, go_gene_table_file,
     gsea_grna_table_file, gsea_tf_table_file,
     bulk_expression_file,
     gene_synonym_table_file,
     gene_publication_count_file,
     gene_coexpression_file,
     module_descriptions_file,
     ptm_dataset_table_file,
     ptm_atac_links_file,
     peak_gene_correlation_file) = infiles

    db_path = os.path.join(os.path.dirname(outfile), 'tf-perturbseq.db')
    print(f'Connecting to {db_path}...', flush=True)
    with sqlite3.connect(db_path) as con:
        # FK enforcement off during bulk load for speed; turned on for verification pass
        con.execute('PRAGMA journal_mode = WAL')
        con.execute('PRAGMA synchronous = NORMAL')
        con.execute('PRAGMA cache_size = -1000000')  # ~1 GB page cache

        # ----------------------------------------
        # Load tables
        # ----------------------------------------

        # Small tables — load in one shot
        small_tables = [
            (gene_table_file,           'gene_table',            '\t', None),
            (gene_tss_table_file,       'gene_tss_table',        '\t', None),
            (atac_peak_table_file,      'atac_peak_table',       '\t', None),
            (tf_dataset_table_file,     'tf_dataset_table',      '\t', None),
            (tf_dataset_gene_table_file,'tf_dataset_gene_table', '\t', None),
            (multiome_atac_overlaps_file,  'multiome_atac_overlaps',  '\t', None),
            (grna_table_file,              'grna_table',              '\t', None),
            (module_table_file,         'module_table',          '\t', None),
            (gene_module_table_file,    'gene_module_table',     '\t', None),
            (go_term_table_file,        'go_term_table',         '\t', None),
            (go_module_enrichment_file, 'go_module_enrichment',  '\t', None),
            (gsea_tf_table_file,        'gsea_tf_table',         '\t', None),
            (gene_synonym_table_file,   'gene_synonym',          '\t', None),
            (gene_publication_count_file, 'gene_publication_count', '\t', None),
            (module_descriptions_file,   'module_description',     '\t', None),
            (ptm_dataset_table_file,     'ptm_dataset_table',      '\t', None),
        ]

        # Large tables — chunked inserts
        chunk_size = 500_000
        large_tables = [
            (atac_peak_counts_file,    'atac_peak_counts',    '\t', None),
            (atac_tss_links_file,      'atac_tss_links',      '\t', None),
            (tf_module_enrichment_file,'tf_module_enrichment','\t', None),
            (tf_dataset_module_enrichment_file, 'tf_dataset_module_enrichment', '\t', None),
            (tf_peaks_file,            'tf_peaks',            '\t', 'gzip'),
            (atac_tf_overlaps_file,    'atac_tf_overlaps',    '\t', 'gzip'),
            (tf_gene_binding_scores_file, 'tf_gene_binding_scores', '\t', None),
            (gmt_enrichment_file,          'gmt_enrichment',           '\t', None),
            (de_results_file,          'de_results',          '\t', 'gzip'),
            (go_gene_table_file,       'go_gene_table',       '\t', 'gzip'),
            (gsea_grna_table_file,     'gsea_grna_table',     '\t', 'gzip'),
            (bulk_expression_file,     'bulk_expression',     '\t', 'gzip'),
            (gene_coexpression_file,   'gene_coexpression',   '\t', 'gzip'),
            (ptm_atac_links_file,         'ptm_atac_links',         '\t', 'gzip'),
            (peak_gene_correlation_file,  'peak_gene_correlation',  '\t', 'gzip'),
        ]

        # Clear all tables before loading to prevent duplication on re-runs
        # PLEASE KEEP THIS COMMENTED!!!!!!
        all_table_names = [t for _, t, _, _ in small_tables] + [t for _, t, _, _ in large_tables]
        # print(f'\n[{_fmt(time.time()-t_total)}] Truncating existing tables...', flush=True)
        # for table in all_table_names:
        #     con.execute(f'DELETE FROM "{table}"')
        # con.commit()

        print(f'\n[{_fmt(time.time()-t_total)}] Loading small tables...', flush=True)
        for path, table, sep, compression in small_tables:
            t0 = time.time()
            print(f'  {table}: reading...', flush=True)
            df = pd.read_csv(path, sep=sep, compression=compression, low_memory=False)
            print(f'  {table}: inserting {len(df):,} rows...', flush=True)
            df.to_sql(table, con, if_exists='append', index=False)
            print(f'  {table}: done  ({len(df):,} rows, {_fmt(time.time()-t0)})', flush=True)

        print(f'\n[{_fmt(time.time()-t_total)}] Loading large tables (chunked at {chunk_size:,} rows)...', flush=True)
        for path, table, sep, compression in large_tables:
            t0 = time.time()
            total_rows = 0
            print(f'\n  [{_fmt(time.time()-t_total)}] {table}: starting...', flush=True)
            for i, chunk in enumerate(pd.read_csv(path, sep=sep, chunksize=chunk_size,
                                                   compression=compression, low_memory=False)):
                if table in LOAD_TIME_RENAMES:
                    chunk = chunk.rename(columns=LOAD_TIME_RENAMES[table])
                chunk.to_sql(table, con, if_exists='append', index=False)
                total_rows += len(chunk)
                elapsed = time.time() - t0
                rate = total_rows / elapsed if elapsed > 0 else 0
                print(f'  [{_fmt(time.time()-t_total)}] {table}: chunk {i+1}  —  {total_rows:,} rows  ({rate/1e6:.2f}M rows/s)', flush=True)
            print(f'  [{_fmt(time.time()-t_total)}] {table}: done  ({total_rows:,} rows total, {_fmt(time.time()-t0)})', flush=True)

        # ----------------------------------------
        # Build indexes (before FK checks so they run fast)
        # ----------------------------------------
        print(f'\n[{_fmt(time.time()-t_total)}] Building indexes...', flush=True)
        for idx_sql in INDEXES:
            idx_name = idx_sql.split('idx_')[1].split(' ')[0] if 'idx_' in idx_sql else idx_sql
            t0 = time.time()
            con.execute(idx_sql)
            print(f'  idx_{idx_name}: {_fmt(time.time()-t0)}', flush=True)
        con.commit()
        print(f'[{_fmt(time.time()-t_total)}] All indexes built', flush=True)

        # ----------------------------------------
        # FK verification
        # ----------------------------------------
        print(f'\n[{_fmt(time.time()-t_total)}] --- FK Verification Report ---', flush=True)
        con.execute('PRAGMA foreign_keys = ON')
        all_ok = True

        for label, parent, child, fk_col, pk_col, nullable in FK_CHECKS:
            t0 = time.time()
            null_filter = f' AND c."{fk_col}" IS NOT NULL' if nullable else ''
            query = (
                f'SELECT COUNT(*) FROM "{child}" c '
                f'LEFT JOIN "{parent}" p ON c."{fk_col}" = p."{pk_col}" '
                f'WHERE p."{pk_col}" IS NULL{null_filter}'
            )
            n_violations = con.execute(query).fetchone()[0]
            status = 'OK' if n_violations == 0 else f'FAIL  ({n_violations:,} unmatched rows)'
            flag = '' if n_violations == 0 else ' <<<'
            print(f'  [{_fmt(time.time()-t0)}] {label}: {status}{flag}', flush=True)
            if n_violations > 0:
                all_ok = False

        # ----------------------------------------
        # VACUUM to reclaim free pages and apply page_size
        # ----------------------------------------
        print(f'\n[{_fmt(time.time()-t_total)}] Running VACUUM...', flush=True)
        t0 = time.time()
        con.execute('VACUUM')
        print(f'[{_fmt(time.time()-t_total)}] VACUUM done ({_fmt(time.time()-t0)})', flush=True)

    print(f'\n[{_fmt(time.time()-t_total)}] Data loaded into: {db_path}', flush=True)
    if not all_ok:
        print('WARNING: FK violations detected — review report above.', flush=True)
    with open(outfile, 'w') as f:
        status = 'OK' if all_ok else 'FK violations detected'
        f.write(f'load_sqlite_data completed: {status}\n')

    sys.stdout.flush()
    _log_fh.close()
    sys.stdout, sys.stderr = _orig_out, _orig_err

#############################################
########## 3. Module summary
#############################################

def prepare_module_summary(infiles, outfile):

    # Unpack inputs
    (module_table_file, gene_module_file, go_enrichment_file,
     tf_enrichment_file, pub_count_file,
     gene_table_file, gsea_tf_file) = infiles

    # Read tables
    module_df   = pd.read_csv(module_table_file,   sep='\t')
    gene_mod_df = pd.read_csv(gene_module_file,    sep='\t')
    go_enr_df   = pd.read_csv(go_enrichment_file,  sep='\t')
    tf_enr_df   = pd.read_csv(tf_enrichment_file,  sep='\t')
    pub_df      = pd.read_csv(pub_count_file,      sep='\t')
    gene_df     = pd.read_csv(gene_table_file,     sep='\t')[['gene_id', 'gene_name']]
    gsea_df     = pd.read_csv(gsea_tf_file,        sep='\t')

    # --- 1. Top 5 genes by publication count ---
    gm = gene_mod_df[['gene_id', 'module_id']].dropna(subset=['gene_id'])
    gm = gm.merge(pub_df, on='gene_id', how='inner')
    gm = gm.merge(gene_df, on='gene_id', how='left')
    gm = gm.sort_values(['module_id', 'publication_count'], ascending=[True, False])
    top5_genes = gm.groupby('module_id').head(5)
    top_pub_genes = (
        top5_genes
        .sort_values(['module_id', 'publication_count'], ascending=[True, False])
        .groupby('module_id')['gene_name']
        .apply(', '.join)
        .reset_index(name='top_pub_genes')
    )

    # --- 2. Top 5 TFs by binding enrichment (ChIP) ---
    tf_sig = tf_enr_df[
        (tf_enr_df['padj_fisher'] < 0.05) &
        tf_enr_df['module_id'].notna() &
        tf_enr_df['tf_gene_name'].notna()
    ].copy()
    # Best OR per (module_id, tf_gene_name) across datasets/conditions
    tf_best = (
        tf_sig
        .groupby(['module_id', 'tf_gene_name'])['odds_ratio']
        .max()
        .reset_index()
    )
    tf_best = tf_best.sort_values(['module_id', 'odds_ratio'], ascending=[True, False])
    top_tfs_binding = (
        tf_best.groupby('module_id')
        .head(5)
        .groupby('module_id')['tf_gene_name']
        .apply(lambda x: ', '.join(x.tolist()))
        .reset_index(name='top_tfs_binding')
    )

    # --- 3. Top TFs by perturbation effect (GSEA) ---
    # module_id now comes directly from gsea_tf_table (resolved upstream in
    # prepare_gsea_tf_table); the inner join here only ever existed to drop rows
    # with no matching module, so a notna() filter is equivalent and simpler.
    gsea_sig = gsea_df[(gsea_df['min_padj'] < 0.05) & gsea_df['module_id'].notna()].copy()
    # Activating TFs: knockdown reduces module expression (direction=down, NES<0)
    #   → TF normally drives the module; rank by NES ascending (most negative first)
    gsea_act = (
        gsea_sig[gsea_sig['direction'] == 'down']
        .sort_values(['module_id', 'mean_NES'], ascending=[True, True])
    )
    top_tfs_activating = (
        gsea_act.groupby('module_id')
        .head(5)
        .groupby('module_id')['gene_name']
        .apply(', '.join)
        .reset_index(name='top_tfs_activating')
    )
    # Repressing TFs: knockdown increases module expression (direction=up, NES>0)
    #   → TF normally suppresses the module; rank by NES descending (most positive first)
    gsea_rep = (
        gsea_sig[gsea_sig['direction'] == 'up']
        .sort_values(['module_id', 'mean_NES'], ascending=[True, False])
    )
    top_tfs_repressing = (
        gsea_rep.groupby('module_id')
        .head(5)
        .groupby('module_id')['gene_name']
        .apply(', '.join)
        .reset_index(name='top_tfs_repressing')
    )

    # --- 4. Non-redundant enriched pathways (GO only) ---
    go_sig = go_enr_df[
        go_enr_df['source'].isin(['GO:BP', 'GO:MF', 'GO:CC']) &
        (go_enr_df['p_value'] < 0.05) &
        (go_enr_df['intersection_size'] >= 5) &
        (go_enr_df['term_size'] <= 500)
    ].copy()
    go_sig = go_sig.sort_values(['module_id', 'source', 'p_value'])
    # Top 3 per (module_id, source), then cap at 15 total per module
    go_top3 = go_sig.groupby(['module_id', 'source']).head(3)
    go_top3 = go_top3.sort_values(['module_id', 'p_value'])
    go_capped = go_top3.groupby('module_id').head(15)
    enriched_terms = (
        go_capped
        .groupby('module_id')
        .apply(lambda x: '; '.join(
            f"{r['term_name']} [{r['source']}] (p={r['p_value']:.2e})"
            for _, r in x.iterrows()
        ), include_groups=False)
        .reset_index(name='enriched_terms')
    )

    # --- Assemble output ---
    result = (
        module_df
        .merge(top_pub_genes,      on='module_id', how='left')
        .merge(top_tfs_binding,    on='module_id', how='left')
        .merge(top_tfs_activating, on='module_id', how='left')
        .merge(top_tfs_repressing, on='module_id', how='left')
        .merge(enriched_terms,     on='module_id', how='left')
    )
    for col in ['top_pub_genes', 'top_tfs_binding', 'top_tfs_activating',
                'top_tfs_repressing', 'enriched_terms']:
        result[col] = result[col].fillna('')

    os.makedirs(os.path.dirname(os.path.abspath(outfile)), exist_ok=True)
    result.to_csv(outfile, sep='\t', index=False)

#############################################
########## 4. Generate module descriptions
#############################################

def generate_module_descriptions(infiles, outfile, semaphore_n=4):
    import anthropic
    import asyncio
    from tqdm.asyncio import tqdm as atqdm
    import os
    import time
    import random
    import json

    summary_file, prompt_file = infiles
    summary_df = pd.read_csv(summary_file, sep='\t').fillna('')
    with open(prompt_file) as f:
        system_prompt = f.read().strip()

    tmp = outfile + '.tmp'

    async def _run():

        # Load checkpoint — skip already-completed module_ids on re-run
        done_ids = set()
        if os.path.exists(tmp):
            done_ids = set(pd.read_csv(tmp, sep='\t')['module_id'].tolist())
            print(f'  Resuming: {len(done_ids)} modules already done', flush=True)

        pending = summary_df[~summary_df['module_id'].isin(done_ids)]
        if pending.empty:
            print('  All modules already processed', flush=True)
            return

        # Configuration via environment (can override function arg)
        TF_MAX_CONCURRENCY = int(os.environ.get('TF_DESCR_MAX_CONCURRENCY', str(semaphore_n)))
        TF_RPM_LIMIT = int(os.environ.get('TF_DESCR_RPM_LIMIT', '40'))
        TF_RETRIES = int(os.environ.get('TF_DESCR_RETRIES', '5'))
        TF_MODEL = os.environ.get('TF_DESCR_MODEL', 'claude-haiku-4-5-20251001')
        TF_MODEL_FALLBACK = [m.strip() for m in os.environ.get('TF_DESCR_MODEL_FALLBACK', '').split(',') if m.strip()]

        sem       = asyncio.Semaphore(TF_MAX_CONCURRENCY)
        file_lock = asyncio.Lock()
        failed_ids = []
        metrics = {'requests': 0, '429s': 0, 'retries': 0}

        # Simple async token-bucket rate limiter
        class TokenBucket:
            def __init__(self, rate_per_min, capacity=None):
                self.rate_per_min = max(1, rate_per_min)
                self.rate_per_sec = self.rate_per_min / 60.0
                # reduce burst capacity so we don't exceed minute quota in bursts
                default_capacity = max(1, int(self.rate_per_min // 4))
                self.capacity = capacity or default_capacity
                # start empty to avoid an initial burst
                self._tokens = 0.0
                self._last = time.monotonic()
                self._lock = asyncio.Lock()

            async def acquire(self, tokens=1):
                while True:
                    async with self._lock:
                        now = time.monotonic()
                        elapsed = now - self._last
                        self._tokens = min(self.capacity, self._tokens + elapsed * self.rate_per_sec)
                        self._last = now
                        if self._tokens >= tokens:
                            self._tokens -= tokens
                            return
                        needed = tokens - self._tokens
                        wait_seconds = needed / self.rate_per_sec
                    await asyncio.sleep(wait_seconds)

        rate_limiter = TokenBucket(TF_RPM_LIMIT)

        def _build_user_msg(row):
            parts = [
                f"Module: {row['module_name']}",
                f"Source: {row['source']}",
                f"Size: {int(row['size'])} genes",
            ]
            if row['top_pub_genes']:
                parts.append(f"Top genes by publication count: {row['top_pub_genes']}")
            if row['enriched_terms']:
                parts.append(f"Enriched terms: {row['enriched_terms']}")
            if row['top_tfs_activating']:
                parts.append(f"TFs whose knockdown activates this module: {row['top_tfs_activating']}")
            if row['top_tfs_repressing']:
                parts.append(f"TFs whose knockdown represses this module: {row['top_tfs_repressing']}")
            return '\n'.join(parts)

        def _parse(text):
            title = standard = extended = ''
            current = None
            for line in text.split('\n'):
                if line.startswith('TITLE:'):
                    current = 'title';    title    = line[len('TITLE:'):].strip()
                elif line.startswith('STANDARD:'):
                    current = 'standard'; standard = line[len('STANDARD:'):].strip()
                elif line.startswith('EXTENDED:'):
                    current = 'extended'; extended = line[len('EXTENDED:'):].strip()
                elif current == 'standard' and line.strip():
                    standard += ' ' + line.strip()
                elif current == 'extended' and line.strip():
                    extended += ' ' + line.strip()
            return title, standard, extended

        async def process_row(row, client):
            async with sem:
                text = None
                attempt = 0
                model_idx = 0
                models = [TF_MODEL] + TF_MODEL_FALLBACK
                while attempt < TF_RETRIES:
                    # small random jitter to stagger concurrent tasks at startup
                    await asyncio.sleep(random.uniform(0, 0.5))
                    await rate_limiter.acquire()
                    try:
                        metrics['requests'] += 1
                        resp = await client.messages.create(
                            model=models[min(model_idx, len(models)-1)],
                            max_tokens=600,
                            system=system_prompt,
                            messages=[{'role': 'user', 'content': _build_user_msg(row)}],
                        )
                        text = resp.content[0].text.strip()
                        break
                    except anthropic.APIStatusError as e:
                        metrics['retries'] += 1
                        # Respect non-retryable 4xx except 429
                        status = getattr(e, 'status_code', None)
                        # try to extract headers from known attributes
                        headers = {}
                        if hasattr(e, 'headers') and e.headers:
                            headers = e.headers
                        elif hasattr(e, 'response') and getattr(e.response, 'headers', None):
                            headers = e.response.headers
                        elif isinstance(e.args, tuple) and len(e.args) > 1 and isinstance(e.args[1], dict):
                            headers = e.args[1]
                        # log headers for debugging
                        if headers:
                            print(f'  DEBUG: received error headers: {headers}', flush=True)
                        if status and status < 500 and status != 429:
                            raise
                        # 429 handling: try to respect any reset header if provided
                        if status == 429:
                            metrics['429s'] += 1
                            reset = None
                            # common header names to check
                            for hn in ('x-request-limit-reset', 'x-rate-limit-reset', 'retry-after'):
                                if hn in headers:
                                    try:
                                        reset = float(headers[hn])
                                    except Exception:
                                        pass
                                    break
                            if reset:
                                wait = max(0.5, reset - time.time()) if reset > 100000 else reset
                            else:
                                # exponential backoff with full jitter
                                base = 0.5
                                cap = 60.0
                                wait = min(cap, base * (2 ** attempt))
                                wait = random.uniform(0, wait)
                            await asyncio.sleep(wait)
                            # on repeated 429s, optionally switch model
                            if model_idx + 1 < len(models):
                                model_idx += 1
                                print(f'  INFO: switching to fallback model {models[model_idx]} after 429', flush=True)
                            attempt += 1
                            continue
                        # other 5xx / transient errors
                        base = 0.5
                        cap = 60.0
                        wait = min(cap, base * (2 ** attempt))
                        wait = random.uniform(0, wait)
                        await asyncio.sleep(wait)
                        attempt += 1
                    except anthropic.APIError:
                        metrics['retries'] += 1
                        base = 0.5
                        cap = 60.0
                        wait = min(cap, base * (2 ** attempt))
                        wait = random.uniform(0, wait)
                        await asyncio.sleep(wait)
                        attempt += 1

            title, standard, extended = _parse(text if text else '')

            missing = [k for k, v in [('title', title), ('standard', standard), ('extended', extended)] if not v]
            if missing:
                print(f'\n  WARNING: module {int(row["module_id"])} ({row["module_name"]}): '
                      f'blank fields {missing} — raw: {str(text)[:200]!r}', flush=True)

            record = {'module_id': int(row['module_id']), 'title': title,
                      'standard': standard, 'extended': extended}

            async with file_lock:
                write_header = not os.path.exists(tmp)
                pd.DataFrame([record]).to_csv(tmp, sep='\t', index=False,
                                              mode='a', header=write_header)
            return record

        async def safe_process(row, client):
            try:
                return await process_row(row, client)
            except Exception as e:
                mid = int(row['module_id'])
                failed_ids.append(mid)
                print(f'\n  ERROR: module {mid} ({row["module_name"]}): {e}', flush=True)
                # persist failure for later retry
                os.makedirs(os.path.join(os.path.dirname(outfile), 'logs'), exist_ok=True)
                failure_log = os.path.join(os.path.dirname(outfile), 'logs', 'description_failures.jsonl')
                with open(failure_log, 'a') as fh:
                    fh.write(json.dumps({'module_id': mid, 'module_name': row.get('module_name'), 'error': str(e)}) + '\n')
                return None

        async with anthropic.AsyncAnthropic() as client:
            tasks = [safe_process(row, client) for _, row in pending.iterrows()]
            await atqdm.gather(*tasks, desc='Generating descriptions')

        if failed_ids:
            print(f'\n  FAILED module_ids (re-run to retry): {sorted(failed_ids)}', flush=True)
            print(f'  Wrote failures to {os.path.join(os.path.dirname(outfile), "logs", "description_failures.jsonl")}', flush=True)

        # print simple metrics
        print(f"  Metrics: requests={metrics['requests']} retries={metrics['retries']} 429s={metrics['429s']}", flush=True)

        # Merge with any prior checkpoint rows and write final output
        all_records = pd.read_csv(tmp, sep='\t')
        os.makedirs(os.path.dirname(os.path.abspath(outfile)), exist_ok=True)
        all_records.to_csv(outfile, sep='\t', index=False)
        os.remove(tmp)
        print(f'  Written {len(all_records)} rows to {outfile}', flush=True)

    # Compatible with both plain Python (asyncio.run) and existing event loops (Jupyter)
    try:
        loop = asyncio.get_running_loop()
        import nest_asyncio
        nest_asyncio.apply()
        loop.run_until_complete(_run())
    except RuntimeError:
        asyncio.run(_run())


#############################################
########## 4b. Retry failed description queue
#############################################

def retry_description_failures(infiles, outfile, failure_log=None, semaphore_n=2):
    """Retry previously failed module description requests.

    Strategy:
    - Read JSONL failure log (each line: {module_id, module_name, error}) and gather module_ids.
    - Create a temporary summary TSV containing only the failed rows from the original summary file.
    - Invoke generate_module_descriptions on that reduced summary writing to a temp output.
    - Merge successful retry results into `outfile` (dedupe on module_id).
    - Remove successful module_ids from the failure log.
    """
    import json
    import shutil

    summary_file, prompt_file = infiles
    if failure_log is None:
        failure_log = os.path.join(os.path.dirname(outfile), 'logs', 'description_failures.jsonl')

    if not os.path.exists(failure_log):
        print(f'No failure log found at {failure_log} — nothing to retry', flush=True)
        return

    # Read failed module ids
    failed_ids = []
    with open(failure_log) as fh:
        for line in fh:
            try:
                obj = json.loads(line)
                mid = int(obj.get('module_id'))
                failed_ids.append(mid)
            except Exception:
                continue

    failed_ids = sorted(set(failed_ids))
    if not failed_ids:
        print('No valid failed module_ids found in failure log', flush=True)
        return

    # Load full summary and pick rows for failed_ids
    summary_df = pd.read_csv(summary_file, sep='\t').fillna('')
    failed_rows = summary_df[summary_df['module_id'].isin(failed_ids)]
    if failed_rows.empty:
        print('No matching rows found in summary for failed ids — cleaning failure log', flush=True)
        # clear file
        open(failure_log, 'w').close()
        return

    tmp_summary = outfile + '.retry_summary.tsv'
    tmp_retry_out = outfile + '.retry_output.tsv'

    os.makedirs(os.path.dirname(os.path.abspath(tmp_summary)), exist_ok=True)
    failed_rows.to_csv(tmp_summary, sep='\t', index=False)

    print(f'Retrying {len(failed_rows)} modules; temp summary: {tmp_summary}', flush=True)

    # Call the existing generator on the reduced summary; it will write tmp files adjacent to tmp_retry_out
    try:
        generate_module_descriptions([tmp_summary, prompt_file], tmp_retry_out, semaphore_n=semaphore_n)
    finally:
        # Always remove the temporary summary file
        try:
            os.remove(tmp_summary)
        except Exception:
            pass

    if not os.path.exists(tmp_retry_out):
        print(f'Retry run did not produce output at {tmp_retry_out}', flush=True)
        return

    # Read retry results and merge into main outfile (dedupe by module_id)
    retry_df = pd.read_csv(tmp_retry_out, sep='\t')
    os.remove(tmp_retry_out)

    # Load existing outfile if present
    if os.path.exists(outfile):
        existing = pd.read_csv(outfile, sep='\t').fillna('')
        combined = pd.concat([existing, retry_df], axis=0, ignore_index=True)
        combined = combined.drop_duplicates(subset=['module_id'], keep='last')
    else:
        combined = retry_df

    combined.to_csv(outfile, sep='\t', index=False)
    print(f'Appended {len(retry_df)} retry results to {outfile} (total {len(combined)})', flush=True)

    # Remove successful ids from failure log
    success_ids = set(retry_df['module_id'].astype(int).tolist())
    remaining = []
    with open(failure_log) as fh:
        for line in fh:
            try:
                obj = json.loads(line)
                mid = int(obj.get('module_id'))
                if mid in success_ids:
                    continue
                remaining.append(line)
            except Exception:
                remaining.append(line)

    with open(failure_log, 'w') as fh:
        fh.writelines(remaining)

    if remaining:
        print(f'{len(remaining)} failures remain in {failure_log}', flush=True)
    else:
        print(f'All retried failures cleared from {failure_log}', flush=True)


