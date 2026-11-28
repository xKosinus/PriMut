"""
Shared helpers for the format readers and writers.

Two concerns live here because every writer shares them: a record id that
Biopython accepts (whitespace-free, bounded length) and an atomic save (a
temporary file in the target directory, replaced onto the target only once the
write succeeded, so a failed save never truncates or corrupts an existing
file).
"""

from __future__ import annotations

import os
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

#: Longest record id written to GenBank/FASTA (Biopython's LOCUS id limit).
MAX_RECORD_ID_LENGTH = 16

#: Record id used when a document name has no usable characters.
FALLBACK_RECORD_ID = "plasmid"

#: Message raised when a single-record reader is given a multi-record file.
MULTI_RECORD_MESSAGE = "file contains more than one record; multi-record import is not yet supported"


def sanitize_record_id(name: str) -> str:
    """
    Return a Biopython-safe record id derived from the human-readable ``name``.

    Runs of whitespace become single underscores, the result is stripped and
    truncated to :data:`MAX_RECORD_ID_LENGTH` characters, and an empty result
    falls back to :data:`FALLBACK_RECORD_ID`. The original name stays in the
    record's ``description``.
    """
    record_id = "_".join(name.split()).strip("_")[:MAX_RECORD_ID_LENGTH]
    return record_id or FALLBACK_RECORD_ID


@contextmanager
def atomic_write_path(target: Path) -> Iterator[Path]:
    """
    Yield a temporary path in ``target``'s directory, then move it onto ``target``.

    The caller writes to the yielded path (which must not exist beforehand).
    On success the file is ``os.replace``-d onto ``target``; on any exception
    the temporary file is removed and ``target`` keeps its original bytes.
    Parent directories are created first.
    """
    target.parent.mkdir(parents=True, exist_ok=True)
    handle, temp_name = tempfile.mkstemp(dir=target.parent, prefix=f".{target.name}.", suffix=".tmp")
    os.close(handle)
    temp = Path(temp_name)
    temp.unlink()  # Biopython refuses to overwrite; the writers create it themselves.
    try:
        yield temp
        os.replace(temp, target)
    except BaseException:
        temp.unlink(missing_ok=True)
        raise
