"""
Sequence retrieval from public databases via BioPython.

Two retrieval paths are supported:

- **PDB** (Protein Data Bank) — fetch a structure by PDB code, extract the
  polypeptide chain sequences using ``Bio.PDB``.
- **UniProt** — fetch a Swiss-Prot (UniProtKB/Swiss-Prot) entry by accession and
  extract the protein sequence from the raw flat-file, using ``Bio.ExPASy``.

Both functions perform network I/O and raise :class:`OSError` (or a Biopython
exception) on failure. Callers (the GUI) run them on a background worker thread so
the UI never blocks.
"""

from __future__ import annotations

import re
import tempfile
import urllib.request
from typing import Any

from Bio.ExPASy import get_sprot_raw
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import PPBuilder

#: Base URL for downloading PDB files from the RCSB.
_RCSB_URL = "https://files.rcsb.org/download/{code}.pdb"

#: Default network timeout (seconds) for fetch operations.
_DEFAULT_TIMEOUT = 30


def fetch_pdb_sequences(pdb_code: str, timeout: int = _DEFAULT_TIMEOUT) -> list[str]:
    """
    Fetch the polypeptide chain sequences of a PDB structure.

    Downloads the PDB file from the RCSB, parses it with :class:`Bio.PDB.PDBParser`,
    and builds polypeptides with :class:`Bio.PDB.Polypeptide.PPBuilder`.

    :param pdb_code: the 4-character PDB identifier (e.g. ``"4HHB"``).
    :param timeout: network timeout in seconds.
    :return: a list of one-letter protein sequences (one per polypeptide chain).
    :raises OSError: if the download or parsing fails.
    """
    code = pdb_code.strip().upper()
    if not code:
        raise ValueError("PDB code is empty.")
    # Only allow alphanumeric PDB codes (the RCSB uses 4-char [0-9A-Z] ids).
    if not re.fullmatch(r"[0-9A-Z]{1,6}", code):
        raise ValueError(f"PDB code {pdb_code!r} is not a valid identifier.")
    url = _RCSB_URL.format(code=code)
    # The URL is built from a fixed https host; assert the scheme for safety.
    if not url.startswith("https://"):
        raise ValueError("PDB fetch URL must use https.")
    with urllib.request.urlopen(url, timeout=timeout) as response:  # noqa: S310 - URL is a fixed https://host
        pdb_text = response.read().decode("utf-8", errors="replace")
    tmp_path = _write_temp_pdb(pdb_text)
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure(code, tmp_path)
        polypeptides = PPBuilder().build_peptides(structure)
        return [str(pp.get_sequence()) for pp in polypeptides]
    finally:
        try:
            from os import remove

            remove(tmp_path)
        except OSError:
            pass


def _write_temp_pdb(pdb_text: str) -> str:
    """
    Write the PDB text to a temporary file and return its path.

    :param pdb_text: the PDB file contents.
    :return: the path of the temporary file.
    """
    handle = tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False, encoding="utf-8")
    with handle:
        handle.write(pdb_text)
    return handle.name


def fetch_uniprot_sequence(accession: str, timeout: int = _DEFAULT_TIMEOUT) -> str:
    """
    Fetch the protein sequence of a UniProt (Swiss-Prot) entry by accession.

    Uses :func:`Bio.ExPASy.get_sprot_raw` to retrieve the raw flat-file, then
    parses the ``SQ`` (sequence) field.

    :param accession: the UniProt accession (e.g. ``"P68871"``).
    :param timeout: network timeout in seconds (reserved for future use; the
        Biopython fetcher uses its own timeout).
    :return: the one-letter protein sequence.
    :raises ValueError: if the accession is empty or the ``SQ`` field is missing.
    :raises OSError: if the network request fails.
    """
    del timeout  # reserved for a future Biopython version that accepts it
    acc = accession.strip().upper()
    if not acc:
        raise ValueError("UniProt accession is empty.")
    handle: Any = get_sprot_raw(acc)
    try:
        text = handle.read() if hasattr(handle, "read") else str(handle)
    finally:
        if hasattr(handle, "close"):
            try:
                handle.close()
            except OSError:
                pass
    return _parse_uniprot_sq(text)


def _parse_uniprot_sq(flatfile: str) -> str:
    """
    Extract the protein sequence from a raw UniProt flat-file.

    The sequence lives in the ``SQ`` field: a header line (``SQ   SEQUENCE   NNN
    AA; ...``) followed by lines of 60 characters, each indented by 5 spaces.

    :param flatfile: the raw flat-file text.
    :return: the one-letter protein sequence.
    :raises ValueError: if the ``SQ`` field or its length header is missing.
    """
    lines = flatfile.splitlines()
    sq_index: int | None = None
    for i, line in enumerate(lines):
        if line.startswith("SQ"):
            sq_index = i
            break
    if sq_index is None:
        raise ValueError("UniProt entry has no SQ (sequence) field.")
    match = re.search(r"(\d+)\s+AA", lines[sq_index])
    if not match:
        raise ValueError("UniProt SQ field has no parseable length.")
    length = int(match.group(1))
    seq_chars: list[str] = []
    for line in lines[sq_index + 1 :]:
        # Sequence lines are indented by 5 spaces; any other tag ends the field.
        if not line.startswith("     "):
            break
        for ch in line:
            if ch.isalpha():
                seq_chars.append(ch)
        if len(seq_chars) >= length:
            break
    if not seq_chars:
        raise ValueError("UniProt entry has an empty sequence.")
    return "".join(seq_chars[:length])
