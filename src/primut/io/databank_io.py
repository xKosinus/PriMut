"""
High-level operations on the variant databank (SQLModel-backed).

Compatibility wrapper: the implementation lives in :mod:`primut.io.variant_io`
(v2 repository) and is re-exported here so existing call sites keep working.
"""

from __future__ import annotations

from primut.io.variant_io import (
    IMPORTED_CONSTRUCTS_NAME,
    IMPORTED_CONSTRUCTS_SOURCE,
    _undo_stack,
    add_variant,
    apply_undo,
    archive_variants,
    canonical_mutations,
    delete_variants,
    get_variant,
    get_variant_by_id,
    load_databank,
    push_undo,
    search_variants,
    update_variant,
)

__all__ = [
    "IMPORTED_CONSTRUCTS_NAME",
    "IMPORTED_CONSTRUCTS_SOURCE",
    "_undo_stack",
    "add_variant",
    "apply_undo",
    "archive_variants",
    "canonical_mutations",
    "delete_variants",
    "get_variant",
    "get_variant_by_id",
    "load_databank",
    "push_undo",
    "search_variants",
    "update_variant",
]
