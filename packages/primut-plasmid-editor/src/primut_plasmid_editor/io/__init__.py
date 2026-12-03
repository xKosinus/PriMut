"""
Format dispatch for opening and saving plasmid documents.

Dispatch is by file extension. ``open_document`` accepts every supported input
format (GenBank, FASTA, native JSON, SnapGene); ``save_document`` accepts the
writable formats (GenBank, FASTA, native JSON). SnapGene is read-only. Format
modules that are added by later tasks (native JSON, SnapGene) are imported
lazily so this dispatch works before they exist.
"""

from __future__ import annotations

from pathlib import Path

from primut_plasmid_editor.io.genbank import read_genbank, write_genbank
from primut_plasmid_editor.model.document import PlasmidDocument

#: Input formats and the file extensions they cover.
GENBANK_EXTENSIONS = (".gb", ".gbk", ".genbank", ".gbf", ".gbff", ".seq")
FASTA_EXTENSIONS = (".fa", ".fasta")
NATIVE_JSON_EXTENSIONS = (".json",)
SNAPGENE_EXTENSIONS = (".dna",)


def _extension(path: str | Path) -> str:
    """Return the lowercased extension of ``path`` (including the dot)."""
    return Path(path).suffix.lower()


def _open_fasta(path: Path) -> PlasmidDocument:
    """Open a FASTA file (sequence only, no annotations)."""
    from primut_plasmid_editor.io.fasta import read_fasta

    return read_fasta(path)


def _open_native_json(path: Path) -> PlasmidDocument:
    """Open a native JSON document file."""
    from primut_plasmid_editor.io.native_json import read_native

    return read_native(path)


def _open_snapgene(path: Path) -> PlasmidDocument:
    """Open a SnapGene ``.dna`` file."""
    from primut_plasmid_editor.io.snapgene import read_snapgene

    return read_snapgene(path)


def _save_fasta(document: PlasmidDocument, path: Path) -> Path:
    """Save ``document`` as a FASTA file (sequence only)."""
    from primut_plasmid_editor.io.fasta import write_fasta

    return write_fasta(document, path)


def _save_native_json(document: PlasmidDocument, path: Path) -> Path:
    """Save ``document`` as a native JSON file."""
    from primut_plasmid_editor.io.native_json import write_native

    return write_native(document, path)


def open_document(path: str | Path) -> PlasmidDocument:
    """
    Open the plasmid document stored at ``path``, dispatching by extension.

    Supports ``.gb``/``.gbk``/``.genbank`` (GenBank), ``.fa``/``.fasta``
    (FASTA), ``.json`` (native), and ``.dna`` (SnapGene, read-only). Any other
    extension raises ``ValueError`` naming it.
    """
    target = Path(path)
    ext = _extension(target)
    if ext in GENBANK_EXTENSIONS:
        return read_genbank(target)
    if ext in FASTA_EXTENSIONS:
        return _open_fasta(target)
    if ext in NATIVE_JSON_EXTENSIONS:
        return _open_native_json(target)
    if ext in SNAPGENE_EXTENSIONS:
        return _open_snapgene(target)
    msg = f"unsupported file extension {ext!r}; supported: "
    msg += ", ".join([*GENBANK_EXTENSIONS, *FASTA_EXTENSIONS, *NATIVE_JSON_EXTENSIONS, *SNAPGENE_EXTENSIONS])
    raise ValueError(msg)


def save_document(document: PlasmidDocument, path: str | Path, fmt: str | None = None) -> Path:
    """
    Save ``document`` to ``path``, dispatching by extension (or ``fmt``).

    Supports ``.gb``/``.gbk``/``.genbank`` (GenBank), ``.fa``/``.fasta``
    (FASTA) and ``.json`` (native). A ``.dna`` path raises
    ``ValueError("SnapGene export is not supported")``. An explicit ``fmt``
    (``"genbank"``, ``"fasta"``, ``"json"``) overrides the extension.
    """
    target = Path(path)
    # ``kind`` is the dot-less extension or an explicit format name.
    kind = (fmt or _extension(target)).strip().lower().lstrip(".")
    if kind in ("gb", "gbk", "genbank"):
        return write_genbank(document, target)
    if kind in ("fa", "fasta"):
        return _save_fasta(document, target)
    if kind in ("json",):
        return _save_native_json(document, target)
    if kind in ("dna",):
        msg = "SnapGene export is not supported"
        raise ValueError(msg)
    msg = f"unsupported format {kind!r}; supported: genbank, fasta, json"
    raise ValueError(msg)
