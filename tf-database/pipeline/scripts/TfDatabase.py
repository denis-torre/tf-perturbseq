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

# SQLite schema — FK constraints are declared but not enforced during bulk load
# (PRAGMA foreign_keys is turned on only for the verification pass)
SCHEMA = """
CREATE TABLE IF NOT EXISTS gene_table (
    gene_id                  INTEGER PRIMARY KEY,
    ensg_id                  TEXT,
    gene_name                TEXT,
    gene_biotype             TEXT,
    chr                      TEXT,
    start                    INTEGER,
    "end"                    INTEGER,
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
    start          INTEGER,
    end            INTEGER,
    atac_peak_name TEXT
);

CREATE TABLE IF NOT EXISTS atac_peak_counts (
    atac_peak_id    INTEGER,
    sample          TEXT,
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
    start        INTEGER,
    end          INTEGER,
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

CREATE TABLE IF NOT EXISTS gene_region_table (
    gene_region_id       INTEGER PRIMARY KEY,
    chr                  TEXT,
    start                INTEGER,
    end                  INTEGER,
    gene_region          TEXT,
    score                REAL,
    strand               TEXT,
    gene_id              INTEGER,
    gene_region_type     TEXT,
    gene_region_subtype  TEXT,
    multiome_hicar_support TEXT,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS tf_gene_overlaps (
    overlap_id     INTEGER PRIMARY KEY,
    gene_region_id INTEGER,
    peak_id        INTEGER,
    FOREIGN KEY (gene_region_id) REFERENCES gene_region_table(gene_region_id),
    FOREIGN KEY (peak_id)        REFERENCES tf_peaks(peak_id)
);

CREATE TABLE IF NOT EXISTS tf_gene_links (
    dataset_id INTEGER,
    gene_id    INTEGER,
    FOREIGN KEY (dataset_id) REFERENCES tf_dataset_table(dataset_id),
    FOREIGN KEY (gene_id)    REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS tf_module_enrichment (
    gene_set_collection TEXT,
    dataset_id          INTEGER,
    gene_set            TEXT,
    module_id           INTEGER,
    n_overlap           INTEGER,
    n_tf_targets        INTEGER,
    n_module_genes      INTEGER,
    N                   INTEGER,
    pval_fisher         REAL,
    "OR"                REAL,
    chisq_stat          REAL,
    pval_chisq          REAL,
    padj_fisher         REAL,
    FOREIGN KEY (dataset_id) REFERENCES tf_dataset_table(dataset_id),
    FOREIGN KEY (module_id)  REFERENCES module_table(module_id)
);

CREATE TABLE IF NOT EXISTS gmt_enrichment (
    gene_set_collection TEXT,
    dataset_id          INTEGER,
    gene_set            TEXT,
    n_overlap           INTEGER,
    n_tf_targets        INTEGER,
    n_module_genes      INTEGER,
    N                   INTEGER,
    pval_fisher         REAL,
    "OR"                REAL,
    chisq_stat          REAL,
    pval_chisq          REAL,
    padj_fisher         REAL,
    FOREIGN KEY (dataset_id) REFERENCES tf_dataset_table(dataset_id)
);

CREATE TABLE IF NOT EXISTS multiome_linked_peaks (
    chr             TEXT,
    start           INTEGER,
    end             INTEGER,
    gene_id         INTEGER,
    cell_type       TEXT,
    link_type       TEXT,
    distance_to_tss INTEGER,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS multiome_atac_overlaps (
    atac_peak_id    INTEGER,
    gene_id         INTEGER,
    cell_type       TEXT,
    link_type       TEXT,
    distance_to_tss INTEGER,
    FOREIGN KEY (atac_peak_id) REFERENCES atac_peak_table(atac_peak_id),
    FOREIGN KEY (gene_id)      REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS peak_tss_distances (
    gene_id      INTEGER,
    atac_peak_id INTEGER,
    tss_id       INTEGER,
    distance     INTEGER,
    FOREIGN KEY (gene_id)      REFERENCES gene_table(gene_id),
    FOREIGN KEY (atac_peak_id) REFERENCES atac_peak_table(atac_peak_id),
    FOREIGN KEY (tss_id)       REFERENCES gene_tss_table(tss_id)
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
    sample  TEXT,
    counts  REAL,
    tpm     REAL,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id)
);

CREATE TABLE IF NOT EXISTS gsea_grna_table (
    grna_id             INTEGER,
    gene_set_collection TEXT,
    gene_set            TEXT,
    module_collection   TEXT,
    module              TEXT,
    go_id               INTEGER,
    NES                 REAL,
    pval                REAL,
    padj                REAL,
    size                INTEGER,
    FOREIGN KEY (grna_id) REFERENCES grna_table(grna_id),
    FOREIGN KEY (go_id)   REFERENCES go_term_table(go_id)
);

CREATE TABLE IF NOT EXISTS gsea_tf_table (
    gene_name           TEXT,
    gene_id             INTEGER,
    gene_set_collection TEXT,
    gene_set            TEXT,
    module_collection   TEXT,
    module              TEXT,
    go_id               INTEGER,
    direction           TEXT,
    n_grnas             INTEGER,
    mean_NES            REAL,
    min_padj            REAL,
    FOREIGN KEY (gene_id) REFERENCES gene_table(gene_id),
    FOREIGN KEY (go_id)   REFERENCES go_term_table(go_id)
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
    precision         REAL,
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
    ('gene_region_table.gene_id → gene_table',
     'gene_table', 'gene_region_table', 'gene_id', 'gene_id', False),
    ('tf_gene_overlaps.gene_region_id → gene_region_table',
     'gene_region_table', 'tf_gene_overlaps', 'gene_region_id', 'gene_region_id', False),
    ('tf_gene_overlaps.peak_id → tf_peaks',
     'tf_peaks', 'tf_gene_overlaps', 'peak_id', 'peak_id', False),
    ('tf_gene_links.dataset_id → tf_dataset_table',
     'tf_dataset_table', 'tf_gene_links', 'dataset_id', 'dataset_id', True),
    ('tf_gene_links.gene_id → gene_table',
     'gene_table', 'tf_gene_links', 'gene_id', 'gene_id', False),
    ('tf_module_enrichment.dataset_id → tf_dataset_table',
     'tf_dataset_table', 'tf_module_enrichment', 'dataset_id', 'dataset_id', True),
    ('tf_module_enrichment.module_id → module_table',
     'module_table', 'tf_module_enrichment', 'module_id', 'module_id', True),
    ('gmt_enrichment.dataset_id → tf_dataset_table',
     'tf_dataset_table', 'gmt_enrichment', 'dataset_id', 'dataset_id', True),
    ('multiome_linked_peaks.gene_id → gene_table',
     'gene_table', 'multiome_linked_peaks', 'gene_id', 'gene_id', False),
    ('multiome_atac_overlaps.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'multiome_atac_overlaps', 'atac_peak_id', 'atac_peak_id', False),
    ('multiome_atac_overlaps.gene_id → gene_table',
     'gene_table', 'multiome_atac_overlaps', 'gene_id', 'gene_id', False),
    ('peak_tss_distances.gene_id → gene_table',
     'gene_table', 'peak_tss_distances', 'gene_id', 'gene_id', False),
    ('peak_tss_distances.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'peak_tss_distances', 'atac_peak_id', 'atac_peak_id', False),
    ('peak_tss_distances.tss_id → gene_tss_table',
     'gene_tss_table', 'peak_tss_distances', 'tss_id', 'tss_id', False),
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
    ('gsea_grna_table.go_id → go_term_table',
     'go_term_table', 'gsea_grna_table', 'go_id', 'go_id', True),
    ('gsea_tf_table.gene_id → gene_table',
     'gene_table', 'gsea_tf_table', 'gene_id', 'gene_id', True),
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
    # gene_region_table
    'CREATE INDEX IF NOT EXISTS idx_gene_region_gene_id     ON gene_region_table(gene_id)',
    # tf_gene_overlaps
    'CREATE INDEX IF NOT EXISTS idx_tf_go_region_id         ON tf_gene_overlaps(gene_region_id)',
    'CREATE INDEX IF NOT EXISTS idx_tf_go_peak_id           ON tf_gene_overlaps(peak_id)',
    # tf_gene_links
    'CREATE INDEX IF NOT EXISTS idx_tf_links_dataset_id     ON tf_gene_links(dataset_id)',
    'CREATE INDEX IF NOT EXISTS idx_tf_links_gene_id        ON tf_gene_links(gene_id)',
    # tf_module_enrichment
    'CREATE INDEX IF NOT EXISTS idx_enrichment_dataset_id   ON tf_module_enrichment(dataset_id)',
    'CREATE INDEX IF NOT EXISTS idx_enrichment_module_id    ON tf_module_enrichment(module_id)',
    # gmt_enrichment
    'CREATE INDEX IF NOT EXISTS idx_gmt_dataset_id          ON gmt_enrichment(dataset_id)',
    'CREATE INDEX IF NOT EXISTS idx_gmt_gene_set_coll       ON gmt_enrichment(gene_set_collection)',
    # multiome_linked_peaks
    'CREATE INDEX IF NOT EXISTS idx_multiome_gene_id        ON multiome_linked_peaks(gene_id)',
    # multiome_atac_overlaps
    'CREATE INDEX IF NOT EXISTS idx_multiome_atac_peak_id   ON multiome_atac_overlaps(atac_peak_id)',
    'CREATE INDEX IF NOT EXISTS idx_multiome_atac_gene_id   ON multiome_atac_overlaps(gene_id)',
    # peak_tss_distances
    'CREATE INDEX IF NOT EXISTS idx_peak_tss_dist_gene_id   ON peak_tss_distances(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_peak_tss_dist_peak_id   ON peak_tss_distances(atac_peak_id)',
    'CREATE INDEX IF NOT EXISTS idx_peak_tss_dist_tss_id    ON peak_tss_distances(tss_id)',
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
    'CREATE INDEX IF NOT EXISTS idx_bulk_expr_sample        ON bulk_expression(sample)',
    # gsea_grna_table
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_grna_id       ON gsea_grna_table(grna_id)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_collection    ON gsea_grna_table(gene_set_collection)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_module        ON gsea_grna_table(module_collection, module)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_grna_go_id         ON gsea_grna_table(go_id)',
    # gsea_tf_table
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_gene_id         ON gsea_tf_table(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_collection      ON gsea_tf_table(gene_set_collection)',
    'CREATE INDEX IF NOT EXISTS idx_gsea_tf_module          ON gsea_tf_table(module_collection, module)',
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
    sys.stdout = sys.stderr = open(log_path, 'w', buffering=1)

    # Unpack infiles
    (gene_table_file, gene_tss_table_file,
     atac_peak_table_file, atac_peak_counts_file, multiome_linked_peaks_file,
     multiome_atac_overlaps_file, peak_tss_distances_file,
     tf_dataset_table_file, tf_dataset_gene_table_file, tf_peaks_file, atac_tf_overlaps_file,
     gene_region_table_file, tf_gene_overlaps_file,
     tf_gene_links_file, tf_module_enrichment_file, gmt_enrichment_file,
     grna_table_file, de_results_file,
     module_table_file, gene_module_table_file, go_term_table_file,
     go_module_enrichment_file, go_gene_table_file,
     gsea_grna_table_file, gsea_tf_table_file,
     bulk_expression_file,
     gene_synonym_table_file,
     gene_publication_count_file,
     gene_coexpression_file,
     module_descriptions_file) = infiles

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
            (gene_region_table_file,    'gene_region_table',     '\t', None),
            (multiome_linked_peaks_file,   'multiome_linked_peaks',   '\t', None),
            (multiome_atac_overlaps_file,  'multiome_atac_overlaps',  '\t', None),
            (peak_tss_distances_file,      'peak_tss_distances',      '\t', None),
            (grna_table_file,              'grna_table',              '\t', None),
            (module_table_file,         'module_table',          '\t', None),
            (gene_module_table_file,    'gene_module_table',     '\t', None),
            (go_term_table_file,        'go_term_table',         '\t', None),
            (go_module_enrichment_file, 'go_module_enrichment',  '\t', None),
            (gsea_tf_table_file,        'gsea_tf_table',         '\t', None),
            (gene_synonym_table_file,   'gene_synonym',          '\t', None),
            (gene_publication_count_file, 'gene_publication_count', '\t', None),
            (module_descriptions_file,   'module_description',     '\t', None),
        ]

        # Large tables — chunked inserts
        chunk_size = 500_000
        large_tables = [
            (atac_peak_counts_file,    'atac_peak_counts',    '\t', None),
            (tf_module_enrichment_file,'tf_module_enrichment','\t', None),
            (tf_peaks_file,            'tf_peaks',            '\t', 'gzip'),
            (atac_tf_overlaps_file,    'atac_tf_overlaps',    '\t', 'gzip'),
            (tf_gene_overlaps_file,    'tf_gene_overlaps',    '\t', 'gzip'),
            (tf_gene_links_file,       'tf_gene_links',       '\t', None),
            (gmt_enrichment_file,      'gmt_enrichment',      '\t', None),
            (de_results_file,          'de_results',          '\t', 'gzip'),
            (go_gene_table_file,       'go_gene_table',       '\t', 'gzip'),
            (gsea_grna_table_file,     'gsea_grna_table',     '\t', 'gzip'),
            (bulk_expression_file,     'bulk_expression',     '\t', 'gzip'),
            (gene_coexpression_file,   'gene_coexpression',   '\t', 'gzip'),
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

#############################################
########## 3. Module summary
#############################################

def prepare_module_summary(infiles, outfile):

    # Unpack inputs
    (module_table_file, gene_module_file, go_enrichment_file,
     tf_enrichment_file, pub_count_file, dataset_table_file,
     gene_table_file, gsea_tf_file) = infiles

    # Read tables
    module_df   = pd.read_csv(module_table_file,   sep='\t')
    gene_mod_df = pd.read_csv(gene_module_file,    sep='\t')
    go_enr_df   = pd.read_csv(go_enrichment_file,  sep='\t')
    tf_enr_df   = pd.read_csv(tf_enrichment_file,  sep='\t')
    pub_df      = pd.read_csv(pub_count_file,      sep='\t')
    dataset_df  = pd.read_csv(dataset_table_file,  sep='\t')[['dataset_id', 'tf_gene_name']]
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
        .groupby('module_id')
        .apply(lambda x: ', '.join(
            f"{r['gene_name']} ({int(r['publication_count'])})"
            for _, r in x.iterrows()
        ))
        .reset_index(name='top_pub_genes')
    )

    # --- 2. Top 5 TFs by binding enrichment (ChIP) ---
    tf_sig = tf_enr_df[
        (tf_enr_df['padj_fisher'] < 0.05) &
        tf_enr_df['module_id'].notna() &
        tf_enr_df['dataset_id'].notna()
    ].copy()
    tf_sig = tf_sig.merge(dataset_df, on='dataset_id', how='left')
    tf_sig = tf_sig.dropna(subset=['tf_gene_name'])
    # Best OR per (module_id, tf_gene_name) across datasets/conditions
    tf_best = (
        tf_sig
        .groupby(['module_id', 'tf_gene_name'])['OR']
        .max()
        .reset_index()
    )
    tf_best = tf_best.sort_values(['module_id', 'OR'], ascending=[True, False])
    top_tfs_binding = (
        tf_best.groupby('module_id')
        .head(5)
        .groupby('module_id')['tf_gene_name']
        .apply(lambda x: ', '.join(x.tolist()))
        .reset_index(name='top_tfs_binding')
    )

    # --- 3. Top TFs by perturbation effect (GSEA) ---
    # Join gsea_tf_table to module_id via module_collection + module → source + module_name
    gsea_sig = gsea_df[gsea_df['min_padj'] < 0.05].copy()
    gsea_sig = gsea_sig.merge(
        module_df[['module_id', 'source', 'module_name']],
        left_on=['module_collection', 'module'],
        right_on=['source', 'module_name'],
        how='inner'
    )
    # Activating TFs: knockdown reduces module expression (direction=down, NES<0)
    #   → TF normally drives the module; rank by NES ascending (most negative first)
    gsea_act = (
        gsea_sig[gsea_sig['direction'] == 'down']
        .sort_values(['module_id', 'mean_NES'], ascending=[True, True])
    )
    top_tfs_activating = (
        gsea_act.groupby('module_id')
        .head(5)
        .groupby('module_id')
        .apply(lambda x: ', '.join(
            f"{r['gene_name']} (NES={r['mean_NES']:.2f})"
            for _, r in x.iterrows()
        ))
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
        .groupby('module_id')
        .apply(lambda x: ', '.join(
            f"{r['gene_name']} (NES={r['mean_NES']:.2f})"
            for _, r in x.iterrows()
        ))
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
        ))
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

def generate_module_descriptions(infiles, outfile):

    import anthropic

    summary_file, prompt_file = infiles

    summary_df = pd.read_csv(summary_file, sep='\t').fillna('')
    with open(prompt_file) as f:
        system_prompt = f.read().strip()

    client = anthropic.Anthropic()
    records = []

    for _, row in summary_df.iterrows():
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

        response = client.messages.create(
            model='claude-haiku-4-5-20251001',
            max_tokens=600,
            system=system_prompt,
            messages=[{'role': 'user', 'content': '\n'.join(parts)}],
        )
        text = response.content[0].text.strip()

        # Parse TITLE / STANDARD / EXTENDED; continuation lines appended to last key
        title = standard = extended = ''
        current = None
        for line in text.split('\n'):
            if line.startswith('TITLE:'):
                current = 'title'
                title = line[len('TITLE:'):].strip()
            elif line.startswith('STANDARD:'):
                current = 'standard'
                standard = line[len('STANDARD:'):].strip()
            elif line.startswith('EXTENDED:'):
                current = 'extended'
                extended = line[len('EXTENDED:'):].strip()
            elif current == 'standard' and line.strip():
                standard += ' ' + line.strip()
            elif current == 'extended' and line.strip():
                extended += ' ' + line.strip()

        records.append({
            'module_id': int(row['module_id']),
            'title':     title,
            'standard':  standard,
            'extended':  extended,
        })
        print(f"  [{int(row['module_id'])}] {row['module_name']}: {title}", flush=True)

    result = pd.DataFrame(records)
    os.makedirs(os.path.dirname(os.path.abspath(outfile)), exist_ok=True)
    result.to_csv(outfile, sep='\t', index=False)

