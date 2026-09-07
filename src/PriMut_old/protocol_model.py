"""
Protocol data model for the multi-purpose mutagenesis protocol.

This module defines the pure, serialisable data structures that represent a
site-directed-mutagenesis (SDM) protocol.  They are the **single source of
truth** from which every output format (HTML, PDF, JSON) is rendered.

The model is intentionally GUI-free and I/O-free so that it can be shared
between the core planning logic and the exporters without coupling them.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from datetime import datetime
from typing import Any


def format_timestamp(value: str | None) -> str:
    """
    Return a human-readable generation timestamp.

    :param value: an ISO-8601 timestamp, or ``None`` for ``not recorded``.
    :return: a formatted string suitable for document footers/metadata.
    """
    if not value:
        return "not recorded"
    try:
        return datetime.fromisoformat(value).strftime("%Y-%m-%d %H:%M:%S")
    except ValueError:
        return value


def mutation_position(mutation: str) -> int:
    """
    Extract the numeric position from a mutation string like ``A123B``.

    :param mutation: single-letter mutation notation, e.g. ``N123G``.
    :return: the integer position, or ``0`` if no digit is present.
    """
    matches = re.findall(r"\d+", mutation)
    return int(matches[0]) if matches else 0


def natural_sort_key(text: str) -> list[str | int]:
    """
    Natural (alphanumeric) sort key — sorts ``A9`` before ``A10``.

    :param text: the label to derive a sort key from.
    :return: a list of mixed str/int tokens suitable for ``sorted``.
    """
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def normalize_mutations(mutations: list[str]) -> list[str]:
    """
    Sort a list of mutation strings by their numeric position.

    :param mutations: raw mutation strings.
    :return: the mutations sorted by position.
    """
    return sorted(mutations, key=mutation_position)


def variant_key(mutations: list[str]) -> str:
    """
    Build a canonical, order-insensitive key for a set of mutations.

    :param mutations: raw mutation strings.
    :return: a comma-joined, position-sorted string.
    """
    return ",".join(normalize_mutations(mutations))


@dataclass(slots=True)
class Variant:
    """
    A single construct (variant) identified by a label and its mutations.

    :param label: unique construct identifier, e.g. ``3FCR-4M-001``.
    :param mutations: the mutations relative to the wild-type.
    """

    label: str
    mutations: list[str] = field(default_factory=list)

    def sorted_mutations(self) -> list[str]:
        """Return the mutations sorted by their position."""
        return normalize_mutations(self.mutations)

    def mutations_str(self) -> str:
        """Return the mutations as a position-sorted, comma-separated string."""
        return ", ".join(self.sorted_mutations())


@dataclass(slots=True)
class ExistingVariant:
    """
    A variant already present in the databank that is reused.

    :param target_mutations: the targeted mutations of the input variant.
    :param existing_label: the label of the existing databank variant.
    """

    target_mutations: str
    existing_label: str


@dataclass(slots=True)
class ProtocolStep:
    """
    One mutagenesis reaction: a new variant built from a parent.

    :param new_variant: label of the construct produced by this step.
    :param parent_variant: label of the template used as the starting point.
    :param mutations_added: the mutations introduced by this step.
    """

    new_variant: str
    parent_variant: str
    mutations_added: list[str] = field(default_factory=list)


@dataclass(slots=True)
class ProtocolRound:
    """
    A group of steps that are executed in the same sequential round.

    :param round_number: the number of mutations carried by variants in this round.
    :param steps: the individual steps performed in this round.
    """

    round_number: int
    steps: list[ProtocolStep] = field(default_factory=list)


@dataclass(slots=True)
class Protocol:
    """
    The complete, serialisable mutagenesis protocol.

    This is the canonical representation that all exporters consume.  It is
    produced by the planning logic and rendered to HTML / PDF / JSON.

    :param title: human-readable title of the protocol.
    :param variant_prefix: the user-defined label prefix.
    :param existing_variants: variants reused from the databank.
    :param final_variants: the target variants with their mutations.
    :param rounds: the step-by-step protocol grouped by round.
    :param all_variants: every construct produced, mapping label -> mutations.
    :param generated_at: ISO-8601 timestamp of generation (optional).
    """

    title: str = "Site-Directed Mutagenesis Protocol"
    variant_prefix: str = ""
    existing_variants: list[ExistingVariant] = field(default_factory=list)
    final_variants: list[Variant] = field(default_factory=list)
    rounds: list[ProtocolRound] = field(default_factory=list)
    all_variants: list[Variant] = field(default_factory=list)
    generated_at: str | None = None

    @property
    def is_empty(self) -> bool:
        """Return ``True`` when no new variants were generated."""
        return not any(round.steps for round in self.rounds)

    def to_dict(self) -> dict[str, Any]:
        """
        Serialise the protocol to a plain dictionary (JSON-compatible).

        :return: a dictionary representation of the protocol.
        """
        data = asdict(self)
        # Store mutation lists as their canonical comma-joined form for
        # stable, human-readable JSON output.
        for variant in data["final_variants"]:
            variant["mutations"] = ", ".join(variant["mutations"])
        for variant in data["all_variants"]:
            variant["mutations"] = ", ".join(variant["mutations"])
        for round_data in data["rounds"]:
            for step in round_data["steps"]:
                step["mutations_added"] = ", ".join(step["mutations_added"])
        return data

    def to_json(self, indent: int = 2) -> str:
        """
        Serialise the protocol to a JSON string.

        :param indent: indentation level for the JSON output.
        :return: the JSON-encoded protocol.
        """
        import json

        return json.dumps(self.to_dict(), indent=indent, ensure_ascii=False)
