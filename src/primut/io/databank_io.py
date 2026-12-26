"""
High-level operations on the variant databank (SQLModel-backed).

Compatibility wrapper: the implementation lives in :mod:`primut.io.variant_io`
(v2 repository) and is re-exported here so existing call sites keep working.
"""

from __future__ import annotations

from sqlalchemy.engine import Engine

from primut.io.models import Variant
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
    update_variant,
)
from primut.io.variant_io import search_variants as _search_all_variants


def is_construct(variant: Variant) -> bool:
    """
    Return whether ``variant`` is a real construct that belongs in the databank.

    Variants created by planning (``origin == "planned"``) only count once a clone exists:
    ``achieved``, ``verified`` or ``salvage`` (a clone kept without its failed mutations), or sequenced.
    Planned and failed variants stay inside their plan. Variants added by hand are always listed.
    """
    return (
        variant.origin != "planned"
        or variant.status in ("achieved", "verified", "salvage")
        or variant.verification != "none"
    )


def search_variants(
    engine: Engine,
    query: str = "",
    mutation_count: int | None = None,
    status: str | None = None,
    plasmid_id: int | None = None,
) -> list[Variant]:
    """
    Search the databank: like :func:`primut.io.variant_io.search_variants`, but only real constructs.

    :param engine: the database engine.
    :param query: substring to match against the label.
    :param mutation_count: exact number of mutations, if given.
    :param status: only variants with this status, if given.
    :param plasmid_id: only variants on this plasmid, if given.
    :return: matching variants that exist as clones.
    """
    rows = _search_all_variants(engine, query, mutation_count, status, plasmid_id)
    return [row for row in rows if is_construct(row)]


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
    "is_construct",
    "load_databank",
    "push_undo",
    "search_variants",
    "update_variant",
]
