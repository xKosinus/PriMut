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

from primut_plasmid_editor.model.document import PlasmidDocument


def read_fasta(path: str | Path) -> PlasmidDocument:
    """
    Read the first FASTA record at ``path`` into a new ``PlasmidDocument``.

    The sequence is uppercased, the document id and name come from the record
    id (falling back to the description), topology is ``linear`` and no
    annotations are carried.
    """
    record = SeqIO.read(str(path), "fasta")
    name = record.id or record.description
    sequence = str(record.seq).upper()
    return PlasmidDocument.from_sequence(name, sequence, topology="linear")


def write_fasta(document: PlasmidDocument, path: str | Path) -> Path:
    """
    Write ``document`` as a single FASTA record to ``path`` (sequence only).

    The record carries the document's name and description, with
    ``molecule_type="DNA"``; annotations are not written. Returns the written
    path.
    """
    record = SeqRecord(
        Seq(document.sequence),
        id=document.name,
        name=document.name,
        description=document.description or document.name,
        annotations={"molecule_type": "DNA"},
    )
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write([record], target, "fasta")
    return target
