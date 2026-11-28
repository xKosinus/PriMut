"""Build a minimal v1 SQLite database for migration tests."""

from __future__ import annotations

import sqlite3
from pathlib import Path


def build_v1_database(path: Path) -> None:
    """
    Create a v1-layout SQLite database at ``path``.

    The v1 schema has two tables: ``wildtypesequence`` and ``variant``.
    The variant table lacks all v2 columns (no plasmid_id, status,
    verification, origin, sequence_hash).

    :param path: file path for the SQLite database.
    """
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE wildtypesequence (
            id INTEGER PRIMARY KEY,
            created_at DATETIME,
            modified_at DATETIME,
            name VARCHAR,
            dna VARCHAR,
            protein VARCHAR
        );
        CREATE TABLE variant (
            id INTEGER PRIMARY KEY,
            created_at DATETIME,
            modified_at DATETIME,
            label VARCHAR,
            mutations VARCHAR,
            dna VARCHAR,
            wt_label VARCHAR
        );
        INSERT INTO wildtypesequence (name, dna, protein)
        VALUES ('3FCR_WT', 'ATGAAATAG', 'MK*');
        INSERT INTO wildtypesequence (name, dna, protein)
        VALUES ('protein_only', NULL, 'MK*');
        INSERT INTO variant (label, mutations, dna, wt_label)
        VALUES ('v1', 'K2N', 'ATGAAATAG', '3FCR_WT');
        -- v2 intentionally has a NULL wt_label and NULL dna: the migration
        -- must still assign it a plasmid ("Imported constructs"), and the
        -- idempotency test counts exactly 3 plasmids (2 legacy WTs + 1
        -- imported placeholder).
        INSERT INTO variant (label, mutations, dna, wt_label)
        VALUES ('v2', 'K2N,L58A', NULL, NULL);
        """
    )
    conn.commit()
    conn.close()
