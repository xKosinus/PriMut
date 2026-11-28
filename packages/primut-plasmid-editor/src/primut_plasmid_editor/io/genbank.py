"""
GenBank I/O for the plasmid editor.

Reads GenBank records into a ``PlasmidDocument`` and writes documents back as
GenBank records. The coordinate conversion happens only at this boundary:
Biopython's GenBank reader/writer use 0-based positions (a file location
``n..m`` round-trips as the 0-based half-open segment ``[n - 1, m)``), which
matches the editor's 0-based half-open convention. Feature-to-annotation
conversion is shared with the SnapGene reader in ``io._biopython``.
"""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from primut_plasmid_editor.io._atomic import MULTI_RECORD_MESSAGE, atomic_write_path, sanitize_record_id
from primut_plasmid_editor.io._biopython import annotation_for_feature
from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation
from primut_plasmid_editor.model.document import PlasmidDocument, Topology, _sequence_hash


def read_genbank(path: str | Path) -> PlasmidDocument:
    """
    Read a GenBank record at ``path`` into a new ``PlasmidDocument``.

    Biopython's GenBank reader yields 0-based positions, which map directly
    onto the editor's 0-based half-open segments; compound locations become
    ordered segments. ``CDS`` and ``primer_bind`` features become
    ``CDSAnnotation``/``PrimerAnnotation``; all other features become generic
    ``Annotation`` entries. A multi-record file raises ``ValueError`` (the
    multi-record chooser is not part of Phase 1).
    """
    try:
        record = SeqIO.read(str(path), "genbank")
    except ValueError as exc:
        if "more than one record" in str(exc).lower():
            raise ValueError(MULTI_RECORD_MESSAGE) from exc
        raise
    topology: Topology = "circular" if "circular" in record.annotations.get("topology", "") else "linear"
    sequence = str(record.seq).upper()
    # The GenBank ``source`` feature spans the whole record and carries no
    # editor-relevant data, so drop it (a real CDS/primer can legitimately
    # start at position 0).
    features = [feature for feature in record.features if feature.type != "source"]
    annotations: list[Annotation] = [
        annotation_for_feature(feature, index, sequence) for index, feature in enumerate(features)
    ]
    description = record.description or record.id
    source = str(record.annotations.get("source", [""])[0]) if record.annotations.get("source") else ""
    return PlasmidDocument(
        id=record.id,
        name=record.id,
        sequence=sequence,
        topology=topology,
        annotations=annotations,
        description=description,
        source=source,
        sequence_hash=_sequence_hash(sequence),
    )


def _location_for_annotation(annotation: Annotation) -> SimpleLocation | CompoundLocation:
    """
    Convert an annotation's 0-based half-open segments back to a GenBank location.

    Segments are written in the annotation's order; the strand comes from the
    annotation. A single segment yields a ``SimpleLocation``; several yield a
    compound (join) location.
    """
    # The editor's 0-based half-open segments map directly onto Biopython's
    # 0-based ``SimpleLocation`` (a segment ``[s, e)`` is written as the file
    # location ``s + 1 .. e``). The strand is carried on each part so a
    # negative-strand annotation re-exports as ``complement(...)``.
    strand = annotation.strand
    parts = [SimpleLocation(int(segment.start), int(segment.end), strand=strand) for segment in annotation.segments]
    if len(parts) == 1:
        return parts[0]
    return CompoundLocation(parts, operator="join")


def _feature_for_annotation(annotation: Annotation) -> SeqFeature:
    """Convert one editor annotation to the matching GenBank feature."""
    qualifiers: dict[str, list[str]] = {key: [value] for key, value in annotation.qualifiers.items()}
    # Always carry the display name as /label so it survives a round-trip:
    # CDS/primer re-export under a fixed feature type and generic features as
    # "misc_feature", so the name must come from the label, not the type.
    if annotation.name:
        qualifiers["label"] = [annotation.name]
    if annotation.notes:
        qualifiers["note"] = [annotation.notes]
    if annotation.color:
        qualifiers["color"] = [annotation.color]

    if isinstance(annotation, CDSAnnotation):
        if annotation.frame:
            qualifiers["codon_start"] = [str(annotation.frame + 1)]
        if annotation.protein:
            qualifiers["translation"] = [annotation.protein]
        feature_type = "CDS"
    elif isinstance(annotation, PrimerAnnotation):
        qualifiers["sequence"] = [annotation.sequence]
        feature_type = "primer_bind"
    else:
        # "feature" is not a valid GenBank feature key; generic features use
        # "misc_feature". The display name is preserved via the /label qualifier.
        feature_type = "misc_feature"

    location = _location_for_annotation(annotation)
    return SeqFeature(location, feature_type, qualifiers=qualifiers)


def write_genbank(document: PlasmidDocument, path: str | Path) -> Path:
    """
    Write ``document`` as a GenBank record to ``path``.

    The record carries a sanitized record id (whitespace-free, at most 16
    characters; see :func:`sanitize_record_id`) with the document's name kept
    as the description, its topology and molecule type; annotations are
    written in document order, with primer features carrying a ``/sequence``
    qualifier. The write is atomic: the file is replaced only once it has been
    written completely. Returns the written path.
    """
    features = [_feature_for_annotation(annotation) for annotation in document.annotations]
    record = SeqRecord(
        Seq(document.sequence),
        id=sanitize_record_id(document.name),
        name=sanitize_record_id(document.name),
        description=document.description or document.name,
        annotations={"molecule_type": "DNA", "topology": document.topology},
        features=features,
    )
    target = Path(path)
    with atomic_write_path(target) as temp:
        SeqIO.write([record], temp, "genbank")
    return target
