"""
Shared helpers for Biopython-backed format readers (GenBank, SnapGene).

Both readers convert Biopython ``SeqFeature`` locations into the editor's
0-based half-open ``Segment`` lists. Biopython yields 0-based positions for
both formats (SnapGene's 1-based file coordinates are shifted by its reader),
so the conversion is identical and lives here.
"""

from __future__ import annotations

from typing import Any

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation

from primut_plasmid_editor.model.annotations import (
    Annotation,
    CDSAnnotation,
    PrimerAnnotation,
    Segment,
)

#: Qualifiers consumed into dedicated model fields (not stored as generic qualifiers).
CONSUMED_QUALIFIERS = ("label", "translation", "codon_start", "sequence")


def location_to_segments(
    location: SimpleLocation | CompoundLocation,
) -> tuple[list[Segment], int]:
    """
    Convert a feature location to ordered 0-based half-open segments and a strand.

    Returns the segments in order of position and the strand as +1 or -1
    (an absent strand defaults to +1).
    """
    strand = 1 if location.strand in (None, 0, 1) else -1
    # Biopython's GenBank and SnapGene readers both return 0-based positions
    # (a file location ``n..m`` reads back with ``start = n - 1``), which
    # matches the editor's 0-based half-open convention.
    segments: list[Segment] = []
    for part in location.parts:
        segments.append(Segment(start=int(part.start), end=int(part.end)))
    # Segments are normalized to ascending position order. For a join that
    # crosses the origin, the biological join order is therefore not preserved
    # in Phase 1: the feature exports as a join of sorted segments.
    segments.sort(key=lambda segment: segment.start)
    return segments, strand


def qualifiers_for_feature(feature: SeqFeature) -> dict[str, str]:
    """
    Return the feature's qualifiers minus the consumed ones, flattened to strings.

    ``/note`` and ``/color`` are excluded here (the caller moves them into the
    dedicated ``notes``/``color`` fields); every other qualifier is
    stringified, with lists joined by commas.
    """
    result: dict[str, str] = {}
    for key, value in feature.qualifiers.items():
        if key in CONSUMED_QUALIFIERS or key in ("note", "color"):
            continue
        result[key] = ", ".join(value) if isinstance(value, list) else str(value)
    return result


def annotation_id(feature_type: str, index: int) -> str:
    """Return a stable, unique annotation ID for ``feature_type`` at ``index``."""
    safe = "".join(char if char.isalnum() else "-" for char in feature_type).strip("-")
    return f"{safe or 'feature'}-{index}"


def cds_codons(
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


def annotation_for_feature(
    feature: SeqFeature,
    index: int,
    sequence: str,
) -> Annotation:
    """Convert one feature to the matching editor annotation."""
    location = feature.location
    if location is None:
        msg = f"feature {feature.type!r} has no location"
        raise ValueError(msg)
    segments, strand = location_to_segments(location)
    name = str(feature.qualifiers.get("label", [feature.type])[0])
    qualifiers = qualifiers_for_feature(feature)
    # Keep /label for every feature so the display name survives a round-trip:
    # CDS/primer re-export under a fixed feature type, and generic features
    # export under a generic key, so the name must come from the label, not
    # the type.
    if "label" in feature.qualifiers:
        qualifiers["label"] = str(feature.qualifiers["label"][0])
    notes = str(feature.qualifiers.get("note", [""])[0]) if "note" in feature.qualifiers else ""
    color = str(feature.qualifiers["color"][0]) if "color" in feature.qualifiers else None
    kwargs: dict[str, Any] = {
        "id": annotation_id(feature.type, index),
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
        start_codon, stop_codon = cds_codons(sequence, segments, strand)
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
