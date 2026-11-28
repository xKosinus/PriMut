"""
FASTA I/O for the plasmid editor.

FASTA carries sequence only, so reads and writes are lossy by design: the
sequence is uppercased on read, the name comes from the record id/description,
topology is fixed to ``linear``, and all annotations are dropped.
"""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from primut_plasmid_editor.io._atomic import MULTI_RECORD_MESSAGE, atomic_write_path, sanitize_record_id
from primut_plasmid_editor.model.document import PlasmidDocument


def read_fasta(path: str | Path) -> PlasmidDocument:
    """
    Read the FASTA record at ``path`` into a new ``PlasmidDocument``.

    The sequence is uppercased, the document id and name come from the record
    id (falling back to the description), topology is ``linear`` and no
    annotations are carried. A multi-record file raises ``ValueError`` (the
    multi-record chooser is not part of Phase 1).
    """
    try:
        record = SeqIO.read(str(path), "fasta")
    except ValueError as exc:
        if "more than one record" in str(exc).lower():
            raise ValueError(MULTI_RECORD_MESSAGE) from exc
        raise
    name = record.id or record.description
    sequence = str(record.seq).upper()
    return PlasmidDocument.from_sequence(name, sequence, topology="linear")


def write_fasta(document: PlasmidDocument, path: str | Path) -> Path:
    """
    Write ``document`` as a single FASTA record to ``path`` (sequence only).

    The record carries a sanitized record id (whitespace-free, no more than
    16 characters) with the document's name kept as the description, and
    ``molecule_type="DNA"``; annotations are not written. The write is atomic:
    the file is replaced only once it has been written completely. Returns the
    written path.
    """
    record = SeqRecord(
        Seq(document.sequence),
        id=sanitize_record_id(document.name),
        name=sanitize_record_id(document.name),
        description=document.description or document.name,
        annotations={"molecule_type": "DNA"},
    )
    target = Path(path)
    with atomic_write_path(target) as temp:
        SeqIO.write([record], temp, "fasta")
    return target
