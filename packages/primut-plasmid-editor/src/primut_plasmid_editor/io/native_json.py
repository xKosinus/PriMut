"""
Native JSON I/O for the plasmid editor.

The native format is the document's own Pydantic model: ``model_dump_json`` /
``model_validate_json`` with the ``__type__`` annotation tags, so a round trip
is lossless (sequence, hash, topology and every annotation survive).
"""

from __future__ import annotations

from pathlib import Path

from primut_plasmid_editor.io._atomic import atomic_write_path
from primut_plasmid_editor.model.document import PlasmidDocument


def document_to_json(document: PlasmidDocument) -> str:
    """Return the native JSON serialization of ``document`` (indented)."""
    return document.model_dump_json(indent=2)


def document_from_json(text: str) -> PlasmidDocument:
    """Parse native JSON ``text`` back into a ``PlasmidDocument``."""
    return PlasmidDocument.model_validate_json(text)


def write_native(document: PlasmidDocument, path: str | Path) -> Path:
    """
    Write ``document`` as native JSON to ``path``, creating parent directories.

    The write is atomic: the file is replaced only once it has been written
    completely, so a failed save leaves any existing file untouched. Returns
    the written path.
    """
    target = Path(path)
    text = document_to_json(document)
    with atomic_write_path(target) as temp:
        temp.write_text(text, encoding="utf-8")
    return target


def read_native(path: str | Path) -> PlasmidDocument:
    """Read the native JSON document at ``path``."""
    return document_from_json(Path(path).read_text(encoding="utf-8"))
