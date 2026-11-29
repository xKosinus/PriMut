"""
Frame translation for plasmid sequences.

Pure functions that translate a DNA sequence in the six reading frames.
Frames ``0``/``1``/``2`` read the sense strand starting at base ``frame``;
frames ``-1``/``-2``/``-3`` are the translations of the reverse complement
in the corresponding sense frames.
"""

from __future__ import annotations

from Bio.Seq import Seq


def _translate_codons(codons: list[str]) -> str:
    """Translate a list of complete codons in the standard code (table 1)."""
    return str(Seq("".join(codons)).translate(table=1, cds=False, to_stop=False))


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
    upper = sequence.upper()
    if len(upper) <= frame:
        return ""
    end = frame + ((len(upper) - frame) // 3) * 3
    trimmed = upper[frame:end]
    return _translate_codons([trimmed[i : i + 3] for i in range(0, len(trimmed), 3)])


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


def translation_row_entries(
    sequence: str, frame: int, row_start: int, bases_per_row: int = 60
) -> list[tuple[int, str]]:
    """
    Return the amino acids of the residues whose codon starts inside ``[row_start, row_start + bases_per_row)``.

    Each entry is ``(column, residue)`` where ``column`` is the 0-based
    position of the codon's first base within the row, so residues align
    under the base that starts their codon. For a positive frame ``f`` the
    codon starts at base ``f + 3*k``; for a negative frame ``-f`` the
    reverse-complement codon maps back to the plus-strand start base
    ``len(sequence) - (f - 1) - 3*k - 3``. Only complete codons are
    translated (standard code, table 1); entries are sorted by column.
    """
    if frame not in (0, 1, 2, -1, -2, -3):
        msg = f"frame must be one of 0, 1, 2, -1, -2, -3, got {frame}"
        raise ValueError(msg)
    upper = sequence.upper()
    length = len(upper)
    row_end = row_start + bases_per_row
    codons: list[tuple[int, str]] = []
    if frame >= 0:
        start = frame
        while start < row_start:
            start += 3
        while start < row_end and start + 3 <= length:
            codons.append((start - row_start, upper[start : start + 3]))
            start += 3
    else:
        sense = -frame
        rc = str(Seq(upper).reverse_complement())
        rc_start = len(rc) - (length - (sense - 1))
        k = 0
        while rc_start + 3 * k < row_start:
            k += 1
        while rc_start + 3 * k < row_end and rc_start + 3 * (k + 1) <= len(rc):
            plus_start = length - (sense - 1) - 3 * k - 3
            codons.append((plus_start - row_start, rc[rc_start + 3 * k : rc_start + 3 * k + 3]))
            k += 1
    codons.sort(key=lambda entry: entry[0])
    if not codons:
        return []
    residues = _translate_codons([codon for _, codon in codons])
    return [(column, residues[i]) for i, (column, _) in enumerate(codons)]
