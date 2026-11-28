"""
SnapGene import for the plasmid editor.

Reads SnapGene ``.dna`` files (via Biopython's ``Bio.SeqIO`` SnapGene
support) into a ``PlasmidDocument``. The reader yields 0-based locations,
which map directly onto the editor's 0-based half-open segments; the
feature-to-annotation conversion is shared with the GenBank reader in
``io._biopython``. SnapGene export is not supported: ``io.save_document``
raises for ``.dna`` paths.
"""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO

from primut_plasmid_editor.io._biopython import annotation_for_feature
from primut_plasmid_editor.model.annotations import Annotation
from primut_plasmid_editor.model.document import PlasmidDocument, Topology, _sequence_hash


def read_snapgene(path: str | Path) -> PlasmidDocument:
    """
    Read the SnapGene document at ``path`` into a new ``PlasmidDocument``.

    The sequence is uppercased, the topology comes from the record's
    annotations, and the document id and name come from the record id (a
    Notes-packet accession or comment name when present) falling back to the
    file's stem. Features become ``CDSAnnotation``/``PrimerAnnotation``/
    ``Annotation`` entries, using the same 0-based conversion as GenBank.
    """
    record = SeqIO.read(str(path), "snapgene")
    # Biopython's SnapGene reader only ever sets "circular" or "linear".
    topology: Topology = "circular" if record.annotations.get("topology") == "circular" else "linear"
    sequence = str(record.seq).upper()
    annotations: list[Annotation] = [
        annotation_for_feature(feature, index, sequence) for index, feature in enumerate(record.features)
    ]
    # ``<unknown id>`` is Biopython's placeholder when no Notes packet set the id.
    name = record.id if record.id not in ("", "<unknown id>") else Path(path).stem
    return PlasmidDocument(
        id=name,
        name=name,
        sequence=sequence,
        topology=topology,
        annotations=annotations,
        description=record.description or name,
        sequence_hash=_sequence_hash(sequence),
    )
