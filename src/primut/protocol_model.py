"""
Protocol data model for the multi-purpose mutagenesis protocol.

This module defines the pure, serialisable data structures that represent a
site-directed-mutagenesis (SDM) protocol. They are the **single source of
truth** from which every output format (HTML, PDF, JSON) is rendered.

The model is intentionally GUI-free and I/O-free so that it can be shared
between the core planning logic and the exporters without coupling them.
All data structures are ``pydantic`` dataclasses.
"""

from __future__ import annotations

import json
from dataclasses import field
from enum import StrEnum
from typing import Any

from pydantic.dataclasses import dataclass

from primut.core.mutation import normalize_mutations


class ProtocolMode(StrEnum):
    """The protocol variant to render."""

    STANDARD = "standard"
    COLONY_BASED = "colony_based"


def format_timestamp(value: str | None) -> str:
    """
    Return a human-readable generation timestamp.

    :param value: an ISO-8601 timestamp, or ``None`` for ``not recorded``.
    :return: a formatted string suitable for document footers/metadata.
    """
    if not value:
        return "not recorded"
    try:
        from datetime import datetime

        return datetime.fromisoformat(value).strftime("%Y-%m-%d %H:%M:%S")
    except ValueError:
        return value


@dataclass
class Variant:
    """A single construct (variant) identified by a label and its mutations."""

    label: str
    mutations: list[str] = field(default_factory=list)

    def sorted_mutations(self) -> list[str]:
        """Return the mutations sorted by their position."""
        return normalize_mutations(self.mutations)

    def mutations_str(self) -> str:
        """Return the mutations as a position-sorted, comma-separated string."""
        return ", ".join(self.sorted_mutations())


@dataclass
class ExistingVariant:
    """A variant already present in the databank that is reused."""

    target_mutations: str
    existing_label: str


@dataclass
class ProtocolStep:
    """One mutagenesis reaction: a new variant built from a parent."""

    new_variant: str
    parent_variant: str
    mutations_added: list[str] = field(default_factory=list)


@dataclass
class ProtocolRound:
    """A group of steps executed in the same sequential round."""

    round_number: int
    steps: list[ProtocolStep] = field(default_factory=list)


@dataclass
class Protocol:
    """The complete, serialisable mutagenesis protocol."""

    title: str = "Site-Directed Mutagenesis Protocol"
    variant_prefix: str = ""
    existing_variants: list[ExistingVariant] = field(default_factory=list)
    final_variants: list[Variant] = field(default_factory=list)
    rounds: list[ProtocolRound] = field(default_factory=list)
    all_variants: list[Variant] = field(default_factory=list)
    generated_at: str | None = None
    mode: str = ProtocolMode.STANDARD.value

    @property
    def is_empty(self) -> bool:
        """Return ``True`` when no new variants were generated."""
        return not any(round.steps for round in self.rounds)

    @property
    def reaction_count(self) -> int:
        """Return the total number of mutagenesis reactions (steps)."""
        return sum(len(round.steps) for round in self.rounds)

    def round_summary(self) -> dict[int, int]:
        """Return a mapping of round number → number of steps in that round."""
        return {round.round_number: len(round.steps) for round in self.rounds}

    def to_dict(self) -> dict[str, Any]:
        """Serialise the protocol to a plain (JSON-compatible) dictionary."""
        data: dict[str, Any] = {
            "title": self.title,
            "variant_prefix": self.variant_prefix,
            "existing_variants": [ev.__dict__ for ev in self.existing_variants],
            "final_variants": [{"label": v.label, "mutations": ", ".join(v.mutations)} for v in self.final_variants],
            "rounds": [
                {
                    "round_number": round_.round_number,
                    "steps": [
                        {
                            "new_variant": step.new_variant,
                            "parent_variant": step.parent_variant,
                            "mutations_added": ", ".join(step.mutations_added),
                        }
                        for step in round_.steps
                    ],
                }
                for round_ in self.rounds
            ],
            "all_variants": [{"label": v.label, "mutations": ", ".join(v.mutations)} for v in self.all_variants],
            "generated_at": self.generated_at,
            "mode": self.mode,
        }
        return data

    def to_json(self, indent: int = 2) -> str:
        """Serialise the protocol to a JSON string."""
        return json.dumps(self.to_dict(), indent=indent, ensure_ascii=False)


def from_dict(data: dict[str, Any]) -> Protocol:
    """
    Rebuild a :class:`Protocol` from a plain dictionary (e.g. parsed JSON).

    :param data: a dictionary as produced by :meth:`Protocol.to_dict`.
    :return: the reconstructed protocol.
    """

    def _variant(label: str, mutations: str) -> Variant:
        muts = [m.strip() for m in mutations.split(",") if m.strip()]
        return Variant(label=label, mutations=muts)

    existing = [ExistingVariant(**ev) for ev in data.get("existing_variants", [])]
    final = [_variant(v["label"], v["mutations"]) for v in data.get("final_variants", [])]
    all_variants = [_variant(v["label"], v["mutations"]) for v in data.get("all_variants", [])]
    protocol_rounds: list[ProtocolRound] = []
    for round_data in data.get("rounds", []):
        steps = [
            ProtocolStep(
                new_variant=step["new_variant"],
                parent_variant=step["parent_variant"],
                mutations_added=[m.strip() for m in step["mutations_added"].split(",") if m.strip()],
            )
            for step in round_data.get("steps", [])
        ]
        protocol_rounds.append(ProtocolRound(round_number=round_data["round_number"], steps=steps))
    return Protocol(
        title=data.get("title", "Site-Directed Mutagenesis Protocol"),
        variant_prefix=data.get("variant_prefix", ""),
        existing_variants=existing,
        final_variants=final,
        rounds=protocol_rounds,
        all_variants=all_variants,
        generated_at=data.get("generated_at"),
        mode=data.get("mode", ProtocolMode.STANDARD.value),
    )
