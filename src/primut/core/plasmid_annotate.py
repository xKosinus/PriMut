"""
Plasmid feature annotation for PriMut.

Restriction-site detection delegates to ``biopython``'s ``Bio.Restriction``;
regulatory features (promoters, terminators, origins of replication) are detected
by regex.
"""

from __future__ import annotations

import re
from typing import Any

from Bio.Restriction import RestrictionBatch  # type: ignore[attr-defined]
from Bio.Seq import Seq

#: Common restriction enzymes checked by default.
RESTRICTION_ENZYMES: tuple[str, ...] = (
    "EcoRI",
    "BamHI",
    "HindIII",
    "PstI",
    "SalI",
    "NheI",
    "NdeI",
    "BsaI",
    "AarI",
)

#: Regex patterns for regulatory features (non-restriction).
REGEX_FEATURES: dict[str, list[tuple[str, str]]] = {
    "bacterial_promoter": [
        (r"TTGACA.{8,13}TATAAT", "Bacterial -35/-10 promoter"),
    ],
    "tata_box": [
        (r"TATAAA", "TATA box"),
    ],
    "colE1_ori": [
        (r"ATGAAAAAAAAAATAAGGCTGCAACTGGGGGAT", "ColE1 origin of replication"),
    ],
}


class PlasmidAnnotator:
    """Annotate a plasmid sequence for restriction sites and regulatory features."""

    @staticmethod
    def annotate_sequence(sequence: str) -> list[dict[str, Any]]:
        """
        Annotate a plasmid sequence.

        :param sequence: the plasmid DNA sequence.
        :return: a list of feature dicts (``type``, ``start``, ``end``,
            ``description``, ``sequence``), sorted by position.
        """
        seq = sequence.upper()
        features: list[dict[str, Any]] = []

        # Restriction sites via Bio.Restriction
        try:
            batch = RestrictionBatch(RESTRICTION_ENZYMES)
            hits = batch.search(Seq(seq))
            for enzyme, positions in hits.items():
                for pos in positions:
                    cut = int(pos)
                    name = str(enzyme)
                    features.append(
                        {
                            "type": "restriction",
                            "start": cut,
                            "end": cut + 1,
                            "description": f"Restriction site: {name}",
                            "sequence": seq[cut : cut + 1],
                        }
                    )
        except Exception as exc:
            # Restriction detection is best-effort; log and ignore if Bio fails.
            import sys

            print(f"WARNING: restriction-site detection failed: {exc}", file=sys.stderr)

        # Regulatory features via regex
        for feature_type, patterns in REGEX_FEATURES.items():
            for pattern, description in patterns:
                for match in re.finditer(pattern, seq):
                    features.append(
                        {
                            "type": feature_type,
                            "start": match.start(),
                            "end": match.end(),
                            "description": description,
                            "sequence": match.group(0),
                        }
                    )

        features.sort(key=lambda f: f["start"])
        return features
