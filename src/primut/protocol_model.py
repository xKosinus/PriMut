"""
Plan protocol data model.

The :class:`Protocol` is the single, serialisable source of truth from which
every output format (HTML, PDF, JSON, CSV, SVG) is rendered. It is built from a
plan's relational rows by :mod:`primut.plan_export` and carries the plan
header, variants, rounds/steps with primers and outcomes, notes, amendments,
reuse records, and warnings. Pure and I/O-free (pydantic dataclasses).
"""

from __future__ import annotations

import json
from dataclasses import field
from typing import Any

from pydantic.dataclasses import dataclass

from primut.core.mutation import normalize_mutations
from primut.planning.model import ProtocolMode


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
class ProtocolVariant:
    """A construct (variant) of the plan with its status and provenance."""

    label: str
    mutations: list[str] = field(default_factory=list)
    status: str = ""
    verification: str = ""
    source: str = ""

    def sorted_mutations(self) -> list[str]:
        """Return the mutations sorted by their position."""
        return normalize_mutations(self.mutations)

    def mutations_str(self) -> str:
        """Return the mutations as a position-sorted, comma-separated string."""
        return ", ".join(self.sorted_mutations())


@dataclass
class PrimerInfo:
    """One designed primer pair for a step."""

    round_number: int
    parent: str
    child: str
    mutations: list[str] = field(default_factory=list)
    forward: str = ""
    reverse: str = ""
    forward_tm: float = 0.0
    reverse_tm: float = 0.0
    forward_gc: float = 0.0
    reverse_gc: float = 0.0
    warnings: list[str] = field(default_factory=list)


@dataclass
class ProtocolStep:
    """One mutagenesis reaction: a new variant built from a parent."""

    round_number: int
    parent_variant: str
    new_variant: str
    mutations_added: list[str] = field(default_factory=list)
    status: str = ""
    outcome: str = ""
    clone_label: str = ""
    notes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    primers: list[PrimerInfo] = field(default_factory=list)


@dataclass
class ProtocolRound:
    """A group of steps executed in the same sequential round."""

    round_number: int
    steps: list[ProtocolStep] = field(default_factory=list)


@dataclass
class AmendmentInfo:
    """One recorded plan amendment."""

    version: int
    base_version: int
    restart_label: str
    retained: str
    abandoned: str
    reason: str = ""


@dataclass
class NoteInfo:
    """One note attached to a plan, variant, or step."""

    subject: str
    subject_id: str
    body: str
    author: str = ""
    tags: str = ""


@dataclass
class OutcomeInfo:
    """One recorded step outcome."""

    step_label: str
    outcome: str
    observed: str = ""
    unexpected: str = ""
    clone_label: str = ""
    verified: bool = False


@dataclass
class ReuseInfo:
    """A reused construct and the targets it helps build."""

    construct: str
    source: str
    reused_by: list[str] = field(default_factory=list)
    reactions_saved: int = 0
    projects: list[str] = field(default_factory=list)


@dataclass
class Protocol:
    """The complete, serialisable plan protocol."""

    plan_id: int
    plan_version: int
    title: str
    status: str = ""
    base_plasmid_name: str = ""
    target_cds_name: str = ""
    parent_plan_name: str = ""
    variant_prefix: str = ""
    final_variants: list[ProtocolVariant] = field(default_factory=list)
    all_variants: list[ProtocolVariant] = field(default_factory=list)
    rounds: list[ProtocolRound] = field(default_factory=list)
    amendments: list[AmendmentInfo] = field(default_factory=list)
    notes: list[NoteInfo] = field(default_factory=list)
    outcomes: list[OutcomeInfo] = field(default_factory=list)
    reuse: list[ReuseInfo] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    label_prefix: str = ""
    generated_at: str | None = None
    mode: str = ProtocolMode.STANDARD.value

    @property
    def existing_projects(self) -> dict[str, str]:
        """Return ``{variant label: "project(s)"}`` for constructs that already exist (reused, not rebuilt)."""
        return {r.construct: ", ".join(r.projects) if r.projects else "databank" for r in self.reuse}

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
        return {
            "plan_id": self.plan_id,
            "plan_version": self.plan_version,
            "title": self.title,
            "status": self.status,
            "base_plasmid_name": self.base_plasmid_name,
            "target_cds_name": self.target_cds_name,
            "parent_plan_name": self.parent_plan_name,
            "variant_prefix": self.variant_prefix,
            "final_variants": [self._variant_to_dict(v) for v in self.final_variants],
            "all_variants": [self._variant_to_dict(v) for v in self.all_variants],
            "rounds": [
                {
                    "round_number": round_.round_number,
                    "steps": [
                        {
                            "round_number": step.round_number,
                            "new_variant": step.new_variant,
                            "parent_variant": step.parent_variant,
                            "mutations_added": ", ".join(step.mutations_added),
                            "status": step.status,
                            "outcome": step.outcome,
                            "clone_label": step.clone_label,
                            "notes": list(step.notes),
                            "warnings": list(step.warnings),
                            "primers": [self._primer_to_dict(p) for p in step.primers],
                        }
                        for step in round_.steps
                    ],
                }
                for round_ in self.rounds
            ],
            "amendments": [self._amendment_to_dict(a) for a in self.amendments],
            "notes": [self._note_to_dict(n) for n in self.notes],
            "outcomes": [self._outcome_to_dict(o) for o in self.outcomes],
            "reuse": [self._reuse_to_dict(r) for r in self.reuse],
            "warnings": list(self.warnings),
            "label_prefix": self.label_prefix,
            "generated_at": self.generated_at,
            "mode": self.mode,
        }

    def to_json(self, indent: int = 2) -> str:
        """Serialise the protocol to a JSON string."""
        return json.dumps(self.to_dict(), indent=indent, ensure_ascii=False)

    @staticmethod
    def _variant_to_dict(v: ProtocolVariant) -> dict[str, Any]:
        """Serialise a variant."""
        return {
            "label": v.label,
            "mutations": ", ".join(v.mutations),
            "status": v.status,
            "verification": v.verification,
            "source": v.source,
        }

    @staticmethod
    def _primer_to_dict(p: PrimerInfo) -> dict[str, Any]:
        """Serialise a primer pair."""
        return {
            "round_number": p.round_number,
            "parent": p.parent,
            "child": p.child,
            "mutations": ", ".join(p.mutations),
            "forward": p.forward,
            "reverse": p.reverse,
            "forward_tm": p.forward_tm,
            "reverse_tm": p.reverse_tm,
            "forward_gc": p.forward_gc,
            "reverse_gc": p.reverse_gc,
            "warnings": list(p.warnings),
        }

    @staticmethod
    def _amendment_to_dict(a: AmendmentInfo) -> dict[str, Any]:
        """Serialise an amendment."""
        return {
            "version": a.version,
            "base_version": a.base_version,
            "restart_label": a.restart_label,
            "retained": a.retained,
            "abandoned": a.abandoned,
            "reason": a.reason,
        }

    @staticmethod
    def _note_to_dict(n: NoteInfo) -> dict[str, Any]:
        """Serialise a note."""
        return {"subject": n.subject, "subject_id": n.subject_id, "body": n.body, "author": n.author, "tags": n.tags}

    @staticmethod
    def _outcome_to_dict(o: OutcomeInfo) -> dict[str, Any]:
        """Serialise an outcome."""
        return {
            "step_label": o.step_label,
            "outcome": o.outcome,
            "observed": o.observed,
            "unexpected": o.unexpected,
            "clone_label": o.clone_label,
            "verified": o.verified,
        }

    @staticmethod
    def _reuse_to_dict(r: ReuseInfo) -> dict[str, Any]:
        """Serialise a reuse record."""
        return {
            "construct": r.construct,
            "source": r.source,
            "reused_by": list(r.reused_by),
            "reactions_saved": r.reactions_saved,
            "projects": list(r.projects),
        }


def _split(value: str | None) -> list[str]:
    """Split a comma-separated mutation string into a list."""
    return [m.strip() for m in (value or "").split(",") if m.strip()]


def from_dict(data: dict[str, Any]) -> Protocol:
    """
    Rebuild a :class:`Protocol` from a plain dictionary (e.g. parsed JSON).

    Requires the plan keys ``plan_id``, ``plan_version``, and ``title``.

    :param data: a dictionary as produced by :meth:`Protocol.to_dict`.
    :return: the reconstructed protocol.
    :raises KeyError: if a required plan key is missing.
    """

    def _variant(v: dict[str, Any]) -> ProtocolVariant:
        return ProtocolVariant(
            label=v["label"],
            mutations=_split(v.get("mutations")),
            status=v.get("status", ""),
            verification=v.get("verification", ""),
            source=v.get("source", ""),
        )

    rounds: list[ProtocolRound] = []
    for round_data in data.get("rounds", []):
        steps = [
            ProtocolStep(
                round_number=int(step.get("round_number", round_data["round_number"])),
                parent_variant=step["parent_variant"],
                new_variant=step["new_variant"],
                mutations_added=[m.strip() for m in (step.get("mutations_added") or "").split(",") if m.strip()],
                status=step.get("status", ""),
                outcome=step.get("outcome", ""),
                clone_label=step.get("clone_label", ""),
                notes=list(step.get("notes", [])),
                warnings=list(step.get("warnings", [])),
                primers=[
                    PrimerInfo(
                        round_number=int(p.get("round_number", round_data["round_number"])),
                        parent=p.get("parent", ""),
                        child=p.get("child", ""),
                        mutations=_split(p.get("mutations")),
                        forward=p.get("forward", ""),
                        reverse=p.get("reverse", ""),
                        forward_tm=float(p.get("forward_tm", 0.0)),
                        reverse_tm=float(p.get("reverse_tm", 0.0)),
                        forward_gc=float(p.get("forward_gc", 0.0)),
                        reverse_gc=float(p.get("reverse_gc", 0.0)),
                        warnings=list(p.get("warnings", [])),
                    )
                    for p in step.get("primers", [])
                ],
            )
            for step in round_data.get("steps", [])
        ]
        rounds.append(ProtocolRound(round_number=int(round_data["round_number"]), steps=steps))
    return Protocol(
        plan_id=int(data["plan_id"]),
        plan_version=int(data["plan_version"]),
        title=str(data["title"]),
        status=str(data.get("status", "")),
        base_plasmid_name=str(data.get("base_plasmid_name", "")),
        target_cds_name=str(data.get("target_cds_name", "")),
        parent_plan_name=str(data.get("parent_plan_name", "")),
        variant_prefix=str(data.get("variant_prefix", "")),
        final_variants=[_variant(v) for v in data.get("final_variants", [])],
        all_variants=[_variant(v) for v in data.get("all_variants", [])],
        rounds=rounds,
        amendments=[AmendmentInfo(**a) for a in data.get("amendments", [])],
        notes=[NoteInfo(**n) for n in data.get("notes", [])],
        outcomes=[OutcomeInfo(**o) for o in data.get("outcomes", [])],
        reuse=[ReuseInfo(**r) for r in data.get("reuse", [])],
        warnings=list(data.get("warnings", [])),
        label_prefix=str(data.get("label_prefix", "")),
        generated_at=data.get("generated_at"),
        mode=str(data.get("mode", ProtocolMode.STANDARD.value)),
    )
