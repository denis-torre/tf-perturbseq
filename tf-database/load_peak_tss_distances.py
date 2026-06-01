#!/usr/bin/env python3
"""Reload the peak_tss_distances table in the SQLite database from its TSV source.

Run from the project root:
    python load_peak_tss_distances.py
    python load_peak_tss_distances.py --tsv path/to/file.tsv --db path/to/db.sqlite
"""

import argparse
import sqlite3
import time

import pandas as pd

DEFAULT_TSV = 'data/tf-database/s02-atac_tables.dir/ESC_DE-peak_tss_distances.tsv'
DEFAULT_DB  = 'data/tf-database/sqlite.dir/tf-perturbseq.db'

INDEXES = [
    'CREATE INDEX IF NOT EXISTS idx_peak_tss_dist_gene_id ON peak_tss_distances(gene_id)',
    'CREATE INDEX IF NOT EXISTS idx_peak_tss_dist_peak_id ON peak_tss_distances(atac_peak_id)',
    'CREATE INDEX IF NOT EXISTS idx_peak_tss_dist_tss_id  ON peak_tss_distances(tss_id)',
]

FK_CHECKS = [
    ('peak_tss_distances.gene_id → gene_table',
     'gene_table',      'peak_tss_distances', 'gene_id',      'gene_id',      False),
    ('peak_tss_distances.atac_peak_id → atac_peak_table',
     'atac_peak_table', 'peak_tss_distances', 'atac_peak_id', 'atac_peak_id', False),
    ('peak_tss_distances.tss_id → gene_tss_table',
     'gene_tss_table',  'peak_tss_distances', 'tss_id',       'tss_id',       False),
]


def _fmt(seconds):
    m, s = divmod(int(seconds), 60)
    return f'{m:02d}:{s:02d}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tsv', default=DEFAULT_TSV, help='Path to peak_tss_distances TSV')
    parser.add_argument('--db',  default=DEFAULT_DB,  help='Path to SQLite database')
    args = parser.parse_args()

    t_total = time.time()

    print(f'TSV : {args.tsv}')
    print(f'DB  : {args.db}')

    with sqlite3.connect(args.db) as con:
        con.execute('PRAGMA journal_mode = WAL')
        con.execute('PRAGMA synchronous = NORMAL')
        con.execute('PRAGMA cache_size = -1000000')

        # Clear existing rows
        print(f'\n[{_fmt(time.time()-t_total)}] Clearing peak_tss_distances...', flush=True)
        con.execute('DELETE FROM peak_tss_distances')
        con.commit()

        # Load new data
        print(f'[{_fmt(time.time()-t_total)}] Reading {args.tsv}...', flush=True)
        df = pd.read_csv(args.tsv, sep='\t', low_memory=False)
        print(f'[{_fmt(time.time()-t_total)}] Inserting {len(df):,} rows...', flush=True)
        t0 = time.time()
        df.to_sql('peak_tss_distances', con, if_exists='append', index=False)
        print(f'[{_fmt(time.time()-t_total)}] Inserted  ({_fmt(time.time()-t0)})', flush=True)

        # Rebuild indexes
        print(f'\n[{_fmt(time.time()-t_total)}] Rebuilding indexes...', flush=True)
        for idx_sql in INDEXES:
            idx_name = idx_sql.split('idx_')[1].split(' ')[0]
            t0 = time.time()
            con.execute(f'DROP INDEX IF EXISTS idx_{idx_name}')
            con.execute(idx_sql)
            print(f'  idx_{idx_name}: {_fmt(time.time()-t0)}', flush=True)
        con.commit()

        # FK verification
        print(f'\n[{_fmt(time.time()-t_total)}] --- FK Verification ---', flush=True)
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
            n = con.execute(query).fetchone()[0]
            status = 'OK' if n == 0 else f'FAIL  ({n:,} unmatched rows)'
            flag   = '' if n == 0 else ' <<<'
            print(f'  [{_fmt(time.time()-t0)}] {label}: {status}{flag}', flush=True)
            if n > 0:
                all_ok = False

    print(f'\n[{_fmt(time.time()-t_total)}] Done.')
    if not all_ok:
        print('WARNING: FK violations detected — review report above.')


if __name__ == '__main__':
    main()
