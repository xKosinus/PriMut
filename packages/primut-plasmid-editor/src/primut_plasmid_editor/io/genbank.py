"""
GenBank I/O for the plasmid editor.

Reads GenBank records into a ``PlasmidDocument`` and writes documents back as
GenBank records. The coordinate conversion happens only at this boundary:
Biopython's GenBank reader/writer use 0-based positions (a file location
``n..m`` round-trips as the 0-based half-open segment ``[n - 1, m)``), which
matches the editor's 0-based half-open convention.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from primut_plasmid_editor.model.annotations import (
    Annotation,
    CDSAnnotation,
    PrimerAnnotation,
    Segment,
)
from primut_plasmid_editor.model.document import PlasmidDocument, Topology, _sequence_hash

#: Qualifiers consumed into dedicated model fields (not stored as generic qualifiers).
_CONSUMED_QUALIFIERS = ("label", "translation", "codon_start", "sequence")


def _location_to_segments(
    location: SimpleLocation | CompoundLocation,
) -> tuple[list[Segment], int]:
    """
    Convert a GenBank location to ordered 0-based half-open segments and a strand.

    Returns the segments in order of position and the strand as +1 or -1
    (an absent strand defaults to +1).
    """
    strand = 1 if location.strand in (None, 0, 1) else -1
    # Biopython's GenBank reader returns 0-based positions (a file location
    # ``n..m`` reads back with ``start = n - 1``), which already matches the
    # editor's 0-based half-open convention.
    segments: list[Segment] = []
    for part in location.parts:
        segments.append(Segment(start=int(part.start), end=int(part.end)))
    segments.sort(key=lambda segment: segment.start)
    return segments, strand


def _qualifiers(feature: SeqFeature) -> dict[str, str]:
    """
    Return the feature's qualifiers minus the consumed ones, flattened to strings.

    ``/note`` and ``/color`` are excluded here (the caller moves them into the
    dedicated ``notes``/``color`` fields); every other qualifier is
    stringified, with lists joined by commas.
    """
    result: dict[str, str] = {}
    for key, value in feature.qualifiers.items():
        if key in _CONSUMED_QUALIFIERS or key in ("note", "color"):
            continue
        result[key] = ", ".join(value) if isinstance(value, list) else str(value)
    return result


def _annotation_id(feature_type: str, index: int) -> str:
    """Return a stable, unique annotation ID for ``feature_type`` at ``index``."""
    safe = "".join(char if char.isalnum() else "-" for char in feature_type).strip("-")
    return f"{safe or 'feature'}-{index}"


def _cds_codons(
    sequence: str,
    segments: list[Segment],
    strand: int,
) -> tuple[str, str]:
    """
    Derive the start and stop codons of a CDS from its coding sequence.

    On the positive strand the coding sequence is read directly from the
    document. On the negative strand it is the reverse complement, read in
    biological order (reverse segment order, each segment reverse-complemented).
    Returns ``(start_codon, stop_codon)``; an empty string when a flanking
    segment is shorter than three bases.
    """
    if strand == 1:
        bases = "".join(sequence[segment.start : segment.end] for segment in segments)
    else:
        bases = "".join(
            str(Seq(sequence[segment.start : segment.end]).reverse_complement()) for segment in reversed(segments)
        )
    start_codon = bases[:3].upper() if len(bases) >= 3 else ""
    stop_codon = bases[-3:].upper() if len(bases) >= 3 else ""
    return start_codon, stop_codon


def _annotation_for_feature(
    feature: SeqFeature,
    index: int,
    sequence: str,
) -> Annotation:
    """Convert one GenBank feature to the matching editor annotation."""
    location = feature.location
    if location is None:
        msg = f"feature {feature.type!r} has no location"
        raise ValueError(msg)
    segments, strand = _location_to_segments(location)
    name = str(feature.qualifiers.get("label", [feature.type])[0])
    qualifiers = _qualifiers(feature)
    # Keep /label for every feature so the display name survives a round-trip:
    # CDS/primer re-export under a fixed feature type, and generic features
    # export as "feature", so the name must come from the label, not the type.
    if "label" in feature.qualifiers:
        qualifiers["label"] = str(feature.qualifiers["label"][0])
    notes = str(feature.qualifiers.get("note", [""])[0]) if "note" in feature.qualifiers else ""
    color = str(feature.qualifiers["color"][0]) if "color" in feature.qualifiers else None
    kwargs: dict[str, Any] = {
        "id": _annotation_id(feature.type, index),
        "name": name,
        "segments": segments,
        "strand": strand,
        "qualifiers": qualifiers,
        "notes": notes,
    }
    if color is not None:
        kwargs["color"] = color

    if feature.type == "CDS":
        codon_start = feature.qualifiers.get("codon_start", [1])[0]
        frame = int(codon_start) - 1
        translation = feature.qualifiers.get("translation", [""])[0]
        start_codon, stop_codon = _cds_codons(sequence, segments, strand)
        cds = CDSAnnotation(  # type: ignore[call-arg]
            frame=frame,
            protein=str(translation),
            start_codon=start_codon,
            stop_codon=stop_codon,
            is_target=False,
            **kwargs,
        )
        return cds

    if feature.type == "primer_bind":
        primer_seq = feature.qualifiers.get("sequence", [""])[0]
        if not primer_seq:
            primer_seq = sequence[segments[0].start : segments[0].end]
        primer = PrimerAnnotation(  # type: ignore[call-arg]
            sequence=str(primer_seq),
            binding_site=segments[0],
            **kwargs,
        )
        return primer

    return Annotation(kind="feature", **kwargs)


def read_genbank(path: str | Path) -> PlasmidDocument:
    """
    Read a GenBank record at ``path`` into a new ``PlasmidDocument``.

    Biopython's GenBank reader yields 0-based positions, which map directly
    onto the editor's 0-based half-open segments; compound locations become
    ordered segments. ``CDS`` and ``primer_bind`` features become
    ``CDSAnnotation``/``PrimerAnnotation``; all other features become generic
    ``Annotation`` entries.
    """
    record = SeqIO.read(str(path), "genbank")
    topology: Topology = "circular" if "circular" in record.annotations.get("topology", "") else "linear"
    sequence = str(record.seq).upper()
    # The GenBank ``source`` feature spans the whole record and carries no
    # editor-relevant data, so drop it (a real CDS/primer can legitimately
    # start at position 0).
    features = [feature for feature in record.features if feature.type != "source"]
    annotations: list[Annotation] = [
        _annotation_for_feature(feature, index, sequence) for index, feature in enumerate(features)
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

    The record carries the document's name, description, topology and
    molecule type; annotations are written in document order, with primer
    features carrying a ``/sequence`` qualifier. Returns the written path.
    """
    features = [_feature_for_annotation(annotation) for annotation in document.annotations]
    record = SeqRecord(
        Seq(document.sequence),
        id=document.name,
        name=document.name,
        description=document.description or document.name,
        annotations={"molecule_type": "DNA", "topology": document.topology},
        features=features,
    )
    target = Path(path)
    SeqIO.write([record], target, "genbank")
    return target
