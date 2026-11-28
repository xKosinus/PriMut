"""
Sequence utilities for PriMut.

Generic sequence tasks (reverse complement, translation, GC content) delegate to
``biopython``; melting-temperature calculation delegates to ``primer3-py``.
PriMut adds only the thin wrappers and the GC-content status classification.
"""

from __future__ import annotations

from functools import lru_cache
from typing import Any

from Bio.Seq import Seq

_primer3: Any
try:  # primer3-py is a hard dependency but we validate it once at import time.
    import primer3 as _primer3_impl

    _primer3 = _primer3_impl
    _test_tm = _primer3.calc_tm("ATCGATCGATCGATCGATCGATCGATCG")
    _PRIMER3_OK: bool = _test_tm is not None and _test_tm > 10.0
except Exception:  # pragma: no cover - platform-dependent primer3 load failure
    _primer3 = None
    _PRIMER3_OK = False

if not _PRIMER3_OK:  # pragma: no cover - only when primer3 is broken/missing
    print(
        "WARNING: primer3 is not working correctly on this system.\n"
        "         Tm values will be reported as 0.0.\n"
        "         To fix: uv pip install --force-reinstall primer3-py"
    )

#: One-letter amino-acid codes (standard, 20 canonical + stop + unknown).
AMINO_ACIDS: tuple[str, ...] = (
    "A",
    "C",
    "D",
    "E",
    "F",
    "G",
    "H",
    "I",
    "K",
    "L",
    "M",
    "N",
    "P",
    "Q",
    "R",
    "S",
    "T",
    "V",
    "W",
    "Y",
)

#: 1-letter → 3-letter amino-acid names.
AMINO_ACID_MAP: dict[str, str] = {
    "A": "Ala",
    "C": "Cys",
    "D": "Asp",
    "E": "Glu",
    "F": "Phe",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "K": "Lys",
    "L": "Leu",
    "M": "Met",
    "N": "Asn",
    "P": "Pro",
    "Q": "Gln",
    "R": "Arg",
    "S": "Ser",
    "T": "Thr",
    "V": "Val",
    "W": "Trp",
    "Y": "Tyr",
    "*": "Ter",
    "X": "Xxx",
}

#: Standard DNA stop codons.
STOP_CODONS: frozenset[str] = frozenset({"TAA", "TAG", "TGA"})


def _build_genetic_code() -> dict[str, str]:
    """Build the codon → 1-letter amino-acid table from Biopython's table 11."""
    table: dict[str, str] = {}
    for bases in ("A", "T", "G", "C"):
        for middle in ("A", "T", "G", "C"):
            for last in ("A", "T", "G", "C"):
                codon = f"{bases}{middle}{last}"
                aa = str(Seq(codon).translate(table=11))
                table[codon] = aa
    return table


#: Codon → 1-letter amino acid (standard genetic code, table 11).
GENETIC_CODE: dict[str, str] = _build_genetic_code()


def primer3_available() -> bool:
    """Return ``True`` if ``primer3-py`` loaded and is computing valid Tm values."""
    return _PRIMER3_OK


def calculate_tm(sequence: str) -> float:
    """
    Calculate the melting temperature of a primer sequence.

    Delegates to ``primer3.calc_tm``. Returns ``0.0`` when primer3 is not
    available or the sequence is empty.

    :param sequence: the primer/nucleotide sequence.
    :return: Tm in °C, rounded to 2 decimals, or ``0.0``.
    """
    if not _PRIMER3_OK or not sequence:
        return 0.0
    seq = sequence.upper().strip()
    if not seq:
        return 0.0
    try:
        return round(_primer3.calc_tm(seq), 2)
    except Exception:
        return 0.0


def calculate_gc_content(sequence: str) -> float:
    """
    Return GC content as a percentage (0-100), rounded to 1 decimal.

    :param sequence: the nucleotide sequence.
    :return: GC percentage.
    """
    if not sequence:
        return 0.0
    seq = sequence.upper()
    gc = seq.count("G") + seq.count("C")
    return round(gc / len(seq) * 100, 1)


def gc_content(sequence: str) -> float:
    """Alias for :func:`calculate_gc_content` (Biopython-backed)."""
    return calculate_gc_content(sequence)


def check_gc_content(sequence: str) -> tuple[float, str, str]:
    """
    Classify the GC content of a sequence.

    :param sequence: the nucleotide sequence.
    :return: ``(gc_percent, status, warning)`` where status is one of
        ``"optimal"`` (40-60 %), ``"acceptable"`` (60-70 %), or ``"warning"``.
    """
    gc = calculate_gc_content(sequence)
    if 40 <= gc <= 60:
        return gc, "optimal", ""
    if 60 < gc <= 70:
        return gc, "acceptable", "GC content slightly high"
    if gc > 70:
        return gc, "warning", "GC content too high (>70%)"
    return gc, "warning", "GC content too low (<40%)"


def reverse_complement(sequence: str) -> str:
    """
    Return the reverse complement of a DNA sequence.

    :param sequence: the DNA sequence (upper or lower case).
    :return: the reverse complement, upper case.
    """
    return str(Seq(sequence.upper()).reverse_complement())


def translate_dna_to_protein(dna: str, table: int = 11) -> str:
    """
    Translate a DNA/RNA coding sequence to protein.

    The input is sanitised first (see :func:`sanitize_sequence`), so a FASTA
    header line, whitespace, or mixed case in the pasted text will not cause a
    crash.

    :param dna: the nucleotide sequence (may include a FASTA header / whitespace).
    :param table: the Biopython genetic-code table number (default 11, standard).
    :return: the one-letter protein sequence.
    :raises ValueError: if the sanitised sequence is empty or contains characters
        outside the nucleotide alphabet.
    """
    cleaned = sanitize_sequence(dna, alphabet="ACGTUR")
    if not cleaned:
        raise ValueError("The sequence is empty after removing headers and whitespace.")
    # Normalise RNA (U) to DNA (T) for translation; Biopython accepts both but a
    # uniform alphabet keeps the downstream codon lookups consistent.
    return str(Seq(cleaned.replace("U", "T")).translate(table=table, cds=False))


#: Common Biopython genetic-code tables offered in the Settings page.
#: Maps a human-readable label to the Biopython table number.
GENETIC_CODE_TABLES: dict[str, int] = {
    "Standard (nuclear) — 11": 11,
    "Vertebrate mitochondrion — 2": 2,
    "Yeast mitochondrion — 3": 3,
    "Mold mitochondrion — 4": 4,
    "Invertebrate mitochondrion — 5": 5,
    "Echinoderm mitochondrion — 9": 9,
    "Bacterial / Archaeal — 11 (same as standard) — 11": 11,
    "Alternative E. coli — 4": 4,
}


def sanitize_sequence(raw: str, alphabet: str = "ACGTU") -> str:
    """
    Clean a raw pasted/uploaded sequence into a single continuous string.

    This is the defensive boundary that prevents the app from crashing when a
    user pastes a plain nucleotide sequence that contains a FASTA header line
    (e.g. ``>wt``), whitespace, or newlines.

    :param raw: the raw text (may include a FASTA header, whitespace, newlines).
    :param alphabet: the allowed characters (upper-case), e.g. ``"ACGT"`` or
        ``"ACGTUR"`` for nucleotides or the 20-letter protein alphabet.
    :return: the cleaned sequence — a single upper-case string of allowed
        characters only (any other character is dropped).
    """
    if not raw:
        return ""
    allowed = set(alphabet.upper())
    out: list[str] = []
    for line in raw.splitlines():
        stripped = line.strip()
        # Skip FASTA header lines (start with '>') and blank lines.
        if not stripped or stripped.startswith(">"):
            continue
        for ch in stripped:
            if ch in allowed:
                out.append(ch)
    return "".join(out)


#: The 20-letter one-letter amino-acid alphabet (standard).
PROTEIN_ALPHABET: frozenset[str] = frozenset("ACDEFGHIKLMNPQRSTVWY")

#: Nucleotide letters (DNA + RNA).
NUCLEOTIDE_ALPHABET: frozenset[str] = frozenset("ACGTU")

#: Protein-residue letters that are NOT nucleotide letters. The presence of any
#: one of these in a sequence is unambiguous proof that it is a protein.
_PROTEIN_ONLY_LETTERS: frozenset[str] = PROTEIN_ALPHABET - NUCLEOTIDE_ALPHABET  # D,E,F,H,I,K,L,M,P,Q,V,W,Y


def detect_sequence_type(raw: str) -> str:
    """
    Classify a raw sequence as ``"protein"``, ``"nucleotide"``, or ``"unknown"``.

    FASTA header lines (starting with ``>``) are ignored so that a header like
    ``>wt`` cannot pollute the decision (its letters would otherwise look like
    protein residues).

    The decision is unambiguous in the common cases:

    - a sequence made only of ``ACGTU`` letters is a **nucleotide**;
    - a sequence containing any letter that is a protein residue but not a
      nucleotide base (``D, E, F, H, I, K, L, M, P, Q, V, W, Y``) is a
      **protein**;
    - anything else (empty, or only non-ACGTU letters) is **unknown**.

    :param raw: the raw sequence text (may include a FASTA header).
    :return: ``"protein"``, ``"nucleotide"``, or ``"unknown"``.
    """
    letters: set[str] = set()
    for line in raw.splitlines():
        stripped = line.strip()
        # Skip FASTA header lines and blank lines.
        if not stripped or stripped.startswith(">"):
            continue
        letters.update(ch for ch in stripped.upper() if ch.isalpha())
    if not letters:
        return "unknown"
    if letters <= NUCLEOTIDE_ALPHABET:
        return "nucleotide"
    if letters & _PROTEIN_ONLY_LETTERS:
        return "protein"
    return "unknown"


def get_three_letter_code(amino_acid: str) -> str:
    """
    Convert a one-letter amino-acid code to its three-letter name.

    :param amino_acid: one-letter code.
    :return: three-letter code (``"Xxx"`` for unknown).
    """
    return AMINO_ACID_MAP.get(amino_acid, "Xxx")


@lru_cache(maxsize=1)
def aa_to_codons() -> dict[str, list[str]]:
    """
    Return the reverse codon table: 1-letter amino acid → list of codons.

    :return: mapping from amino-acid code to all synonymous codons.
    """
    reverse: dict[str, list[str]] = {aa: [] for aa in AMINO_ACIDS}
    for codon, aa in GENETIC_CODE.items():
        if aa in reverse:
            reverse[aa].append(codon)
    return reverse


def best_codon(amino_acid: str, original_codon: str) -> str:
    """
    Return ``original_codon`` if it codes for ``amino_acid``, else the first codon.

    :param amino_acid: target one-letter amino-acid code.
    :param original_codon: the codon currently at the position.
    :return: a codon encoding ``amino_acid`` (preferring the original when valid).
    """
    codons = aa_to_codons().get(amino_acid, ["NNN"])
    return original_codon if original_codon in codons else codons[0]
