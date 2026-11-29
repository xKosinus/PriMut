"""
Frame translation for plasmid sequences.

Pure functions that translate a DNA sequence in the six reading frames.
Frames ``0``/``1``/``2`` read the sense strand starting at base ``frame``;
frames ``-1``/``-2``/``-3`` are the translations of the reverse complement
in the corresponding sense frames.
"""

from __future__ import annotations

from Bio.Seq import Seq


def translate_frame(sequence: str, frame: int) -> str:
    """
    Translate ``sequence`` in the sense reading frame ``frame`` (0, 1, or 2).

    Uses the standard genetic code (table 1) and translates to the end of the
    sequence (``to_stop=False``), so internal stops remain in the output as
    ``*``. The first ``frame`` bases are skipped and a trailing partial codon
    is dropped; unknown codons are rendered as ``X``.
    """
    if frame not in (0, 1, 2):
        msg = f"frame must be 0, 1 or 2, got {frame}"
        raise ValueError(msg)
    full = sequence.upper()[: len(sequence) // 3 * 3]
    trimmed = full[frame:]
    return str(Seq(trimmed).translate(table=1, cds=False, to_stop=False))


def six_frame_translation(sequence: str) -> dict[int, str]:
    """
    Return the translations of ``sequence`` in all six reading frames.

    The result maps frames ``0``, ``1``, ``2`` (sense) and ``-1``, ``-2``,
    ``-3`` (reverse complement translated in frames 0, 1, 2 respectively) to
    their protein sequences.
    """
    frames: dict[int, str] = {frame: translate_frame(sequence, frame) for frame in (0, 1, 2)}
    rc = str(Seq(sequence.upper()).reverse_complement())
    for sense in (0, 1, 2):
        frames[-(sense + 1)] = translate_frame(rc, sense)
    return frames
