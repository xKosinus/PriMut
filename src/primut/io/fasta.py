"""FASTA reading/writing for PriMut, using ``biopython``."""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    """
    Read a FASTA file.

    :param path: the path to the FASTA file.
    :return: a list of ``(header, sequence)`` tuples.
    """
    with Path(path).open(encoding="utf-8") as handle:
        return [(record.id, str(record.seq)) for record in SeqIO.parse(handle, "fasta")]


def read_fasta_first(path: str | Path) -> tuple[str, str]:
    """
    Read the first record of a FASTA file.

    :param path: the path to the FASTA file.
    :return: the ``(header, sequence)`` of the first record.
    :raises ValueError: if the file contains no records.
    """
    records = read_fasta(path)
    if not records:
        raise ValueError(f"No sequences found in {path}")
    return records[0]


def write_fasta(records: list[tuple[str, str]], path: str | Path) -> None:
    """
    Write records to a FASTA file.

    :param records: a list of ``(header, sequence)`` tuples.
    :param path: the destination path.
    """
    SeqIO.write(
        (SeqRecord(id=header, seq=Seq(seq)) for header, seq in records),
        path,
        "fasta",
    )
