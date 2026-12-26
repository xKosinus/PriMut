"""
Planning-layer dataclasses for PriMut.

These frozen dataclasses are the pure planning vocabulary: they intentionally
share names with the ORM rows but not identity. ``primut.io.plan_io`` maps
them to :class:`PlanTarget`, :class:`PlanStep`, and :class:`Variant` rows.
Every type supports ``to_dict``/``from_dict`` round-trips so a whole
:class:`PlanGraph` can be persisted as JSON in ``settings_json``.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, fields
from enum import StrEnum
from typing import Any


class ProtocolMode(StrEnum):
    """The protocol variant (standard or colony-based)."""

    STANDARD = "standard"
    COLONY_BASED = "colony_based"


def _jsonable(value: Any) -> Any:
    """Recursively convert tuples and nested dataclasses to JSON-friendly values."""
    if isinstance(value, tuple):
        return [_jsonable(item) for item in value]
    if isinstance(value, list):
        return [_jsonable(item) for item in value]
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if hasattr(value, "__dataclass_fields__"):
        return {f.name: _jsonable(getattr(value, f.name)) for f in fields(value)}
    return value


@dataclass(frozen=True)
class PlasmidRef:
    """Reference to a base plasmid (the planning-layer view of a ``Plasmid`` row)."""

    key: str
    name: str
    sequence: str
    topology: str = "circular"
    plasmid_id: int | None = None
    sequence_hash: str = ""


@dataclass(frozen=True)
class CDSRef:
    """Reference to the target coding sequence on the base plasmid."""

    name: str
    start: int
    end: int
    strand: int = 1
    cds_id: int | None = None


@dataclass(frozen=True)
class VariantRef:
    """A construct in the planning graph."""

    key: str
    label: str
    mutations: tuple[str, ...]
    status: str = "planned"
    source: str = "planned"

    @property
    def canonical(self) -> str:
        """Return the canonical comma-joined mutation string."""
        return ",".join(self.mutations)

    @property
    def mutation_set(self) -> frozenset[str]:
        """Return the mutation set as a frozenset."""
        return frozenset(self.mutations)

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return {
            "key": self.key,
            "label": self.label,
            "mutations": list(self.mutations),
            "status": self.status,
            "source": self.source,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> VariantRef:
        """Rebuild a variant from :meth:`to_dict` output."""
        return cls(
            key=str(data["key"]),
            label=str(data["label"]),
            mutations=tuple(str(m) for m in data.get("mutations", [])),
            status=str(data.get("status", "planned")),
            source=str(data.get("source", "planned")),
        )


@dataclass(frozen=True)
class AvailableConstruct:
    """A construct that already exists and may be reused (databank or another plan)."""

    variant: VariantRef
    origin: str = "databank"
    projects: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return {"variant": self.variant.to_dict(), "origin": self.origin, "projects": list(self.projects)}

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> AvailableConstruct:
        """Rebuild an available construct from :meth:`to_dict` output."""
        return cls(
            variant=VariantRef.from_dict(data["variant"]),
            origin=str(data.get("origin", "databank")),
            projects=tuple(str(p) for p in data.get("projects", [])),
        )


@dataclass(frozen=True)
class TargetVariant:
    """One target variant the plan should produce."""

    label: str
    mutations: tuple[str, ...]
    codon_overrides: dict[int, str] | None = None
    note: str = ""

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return {
            "label": self.label,
            "mutations": list(self.mutations),
            "codon_overrides": {str(k): v for k, v in (self.codon_overrides or {}).items()},
            "note": self.note,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> TargetVariant:
        """Rebuild a target variant from :meth:`to_dict` output."""
        overrides = data.get("codon_overrides") or {}
        return cls(
            label=str(data.get("label", "")),
            mutations=tuple(str(m) for m in data.get("mutations", [])),
            codon_overrides={int(k): str(v) for k, v in overrides.items()} if overrides else None,
            note=str(data.get("note", "")),
        )


@dataclass(frozen=True)
class PrimerSettings:
    """Primer-design parameters with the spec §9.1 defaults."""

    min_length: int = 30
    min_extension: int = 15
    max_length: int = 45
    target_tm: float = 68.0
    min_tm: float = 55.0
    max_tm_diff: float = 3.0
    merge_distance_nt: int = 21
    max_nt_changes: int = 6
    gc_optimal: tuple[float, float] = (40.0, 60.0)
    gc_acceptable: tuple[float, float] = (60.0, 70.0)
    primer_pairs_per_reaction: int = 1
    codon_table: str = "standard"

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return _jsonable(asdict(self))

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> PrimerSettings:
        """Rebuild primer settings from :meth:`to_dict` output."""
        values = dict(data)
        for key in ("gc_optimal", "gc_acceptable"):
            if key in values and values[key] is not None:
                values[key] = tuple(values[key])
        return cls(**values)


@dataclass(frozen=True)
class GraphNode:
    """One node of the plan graph (root, reuse, intermediate, or target)."""

    node_id: str
    kind: str
    label: str
    mutations: tuple[str, ...]
    round_number: int = 0
    status: str = "planned"

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return _jsonable(asdict(self))

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> GraphNode:
        """Rebuild a graph node from :meth:`to_dict` output."""
        return cls(
            node_id=str(data.get("node_id", "")),
            kind=str(data.get("kind", "intermediate")),
            label=str(data.get("label", "")),
            mutations=tuple(str(m) for m in data.get("mutations", [])),
            round_number=int(data.get("round_number", 0)),
            status=str(data.get("status", "planned")),
        )


@dataclass(frozen=True)
class PrimerPair:
    """One designed SDM primer pair covering one or more mutations."""

    forward: str
    reverse: str
    forward_tm: float
    reverse_tm: float
    forward_gc: float
    reverse_gc: float
    mutations: tuple[str, ...]
    binding_start: int
    binding_end: int
    overlap_start: int
    overlap_end: int
    warnings: tuple[str, ...] = ()
    manual: bool = False
    overlap_tm: float = 0.0
    forward_mutations: tuple[str, ...] = ()
    reverse_mutations: tuple[str, ...] = ()

    def covered_mutations(self, side: str) -> tuple[str, ...]:
        """
        Return the mutations lying inside the forward (``"fwd"``) or reverse primer.

        Pairs stored before per-primer coverage was tracked fall back to all the pair's mutations.
        """
        own = self.forward_mutations if side == "fwd" else self.reverse_mutations
        return own or self.mutations

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return _jsonable(asdict(self))

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> PrimerPair:
        """Rebuild a primer pair from :meth:`to_dict` output."""
        return cls(
            forward=str(data.get("forward", "")),
            reverse=str(data.get("reverse", "")),
            forward_tm=float(data.get("forward_tm", 0.0)),
            reverse_tm=float(data.get("reverse_tm", 0.0)),
            forward_gc=float(data.get("forward_gc", 0.0)),
            reverse_gc=float(data.get("reverse_gc", 0.0)),
            mutations=tuple(str(m) for m in data.get("mutations", [])),
            binding_start=int(data.get("binding_start", 0)),
            binding_end=int(data.get("binding_end", 0)),
            overlap_start=int(data.get("overlap_start", 0)),
            overlap_end=int(data.get("overlap_end", 0)),
            warnings=tuple(str(w) for w in data.get("warnings", [])),
            manual=bool(data.get("manual", False)),
            overlap_tm=float(data.get("overlap_tm", 0.0)),
            forward_mutations=tuple(str(m) for m in data.get("forward_mutations", [])),
            reverse_mutations=tuple(str(m) for m in data.get("reverse_mutations", [])),
        )


@dataclass(frozen=True)
class GraphStep:
    """One SDM reaction in the plan graph (parent -> child)."""

    round_number: int
    order_in_round: int
    parent_key: str | None
    child_key: str
    mutations_added: tuple[str, ...]
    primers: tuple[PrimerPair, ...] = ()
    mode: str = "standard"
    status: str = "planned"
    needs_manual_design: bool = False
    notes: str = ""
    warnings: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return {
            "round_number": self.round_number,
            "order_in_round": self.order_in_round,
            "parent_key": self.parent_key,
            "child_key": self.child_key,
            "mutations_added": list(self.mutations_added),
            "primers": [p.to_dict() for p in self.primers],
            "mode": self.mode,
            "status": self.status,
            "needs_manual_design": self.needs_manual_design,
            "notes": self.notes,
            "warnings": list(self.warnings),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> GraphStep:
        """Rebuild a graph step from :meth:`to_dict` output."""
        return cls(
            round_number=int(data["round_number"]),
            order_in_round=int(data.get("order_in_round", 0)),
            parent_key=data.get("parent_key"),
            child_key=str(data["child_key"]),
            mutations_added=tuple(str(m) for m in data.get("mutations_added", [])),
            primers=tuple(PrimerPair.from_dict(p) for p in data.get("primers", [])),
            mode=str(data.get("mode", "standard")),
            status=str(data.get("status", "planned")),
            needs_manual_design=bool(data.get("needs_manual_design", False)),
            notes=str(data.get("notes", "")),
            warnings=tuple(str(w) for w in data.get("warnings", [])),
        )


@dataclass(frozen=True)
class GraphRound:
    """One topological level of the plan graph."""

    round_number: int
    step_keys: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return {"round_number": self.round_number, "step_keys": list(self.step_keys)}

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> GraphRound:
        """Rebuild a graph round from :meth:`to_dict` output."""
        return cls(
            round_number=int(data["round_number"]),
            step_keys=tuple(str(k) for k in data.get("step_keys", [])),
        )


@dataclass(frozen=True)
class ReuseRecord:
    """A reused construct and the targets it helps build."""

    construct_key: str
    source: str
    reused_by: tuple[str, ...] = ()
    reactions_saved: int = 0
    projects: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return {
            "construct_key": self.construct_key,
            "source": self.source,
            "reused_by": list(self.reused_by),
            "reactions_saved": self.reactions_saved,
            "projects": list(self.projects),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> ReuseRecord:
        """Rebuild a reuse record from :meth:`to_dict` output."""
        return cls(
            construct_key=str(data.get("construct_key", "")),
            source=str(data.get("source", "databank")),
            reused_by=tuple(str(k) for k in data.get("reused_by", [])),
            reactions_saved=int(data.get("reactions_saved", 0)),
            projects=tuple(str(p) for p in data.get("projects", [])),
        )


@dataclass(frozen=True)
class PlanWarning:
    """A non-blocking warning attached to the plan graph."""

    code: str
    message: str
    subject: str = ""

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary."""
        return {"code": self.code, "message": self.message, "subject": self.subject}

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> PlanWarning:
        """Rebuild a warning from :meth:`to_dict` output."""
        return cls(
            code=str(data.get("code", "")),
            message=str(data.get("message", "")),
            subject=str(data.get("subject", "")),
        )


@dataclass(frozen=True)
class PlanGraph:
    """The complete planned graph for a plan version."""

    root: VariantRef
    nodes: tuple[GraphNode, ...] = ()
    steps: tuple[GraphStep, ...] = ()
    rounds: tuple[GraphRound, ...] = ()
    targets: tuple[VariantRef, ...] = ()
    reuse: tuple[ReuseRecord, ...] = ()
    warnings: tuple[PlanWarning, ...] = ()
    estimated_reactions: int = 0
    estimated_rounds: int = 0
    label_prefix: str = ""
    settings: PrimerSettings = field(default_factory=PrimerSettings)
    excluded_reuse: tuple[str, ...] = ()
    base_plasmid_name: str = ""
    target_cds_name: str = ""

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-compatible dictionary (the persistence payload)."""
        return {
            "root": self.root.to_dict(),
            "nodes": [n.to_dict() for n in self.nodes],
            "steps": [s.to_dict() for s in self.steps],
            "rounds": [r.to_dict() for r in self.rounds],
            "targets": [t.to_dict() for t in self.targets],
            "reuse": [r.to_dict() for r in self.reuse],
            "warnings": [w.to_dict() for w in self.warnings],
            "estimated_reactions": self.estimated_reactions,
            "estimated_rounds": self.estimated_rounds,
            "label_prefix": self.label_prefix,
            "settings": self.settings.to_dict(),
            "excluded_reuse": list(self.excluded_reuse),
            "base_plasmid_name": self.base_plasmid_name,
            "target_cds_name": self.target_cds_name,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> PlanGraph:
        """Rebuild a plan graph from :meth:`to_dict` output."""
        return cls(
            root=VariantRef.from_dict(data["root"]),
            nodes=tuple(GraphNode.from_dict(n) for n in data.get("nodes", [])),
            steps=tuple(GraphStep.from_dict(s) for s in data.get("steps", [])),
            rounds=tuple(GraphRound.from_dict(r) for r in data.get("rounds", [])),
            targets=tuple(VariantRef.from_dict(t) for t in data.get("targets", [])),
            reuse=tuple(ReuseRecord.from_dict(r) for r in data.get("reuse", [])),
            warnings=tuple(PlanWarning.from_dict(w) for w in data.get("warnings", [])),
            estimated_reactions=int(data.get("estimated_reactions", 0)),
            estimated_rounds=int(data.get("estimated_rounds", 0)),
            label_prefix=str(data.get("label_prefix", "")),
            settings=PrimerSettings.from_dict(data.get("settings", {})),
            excluded_reuse=tuple(str(x) for x in data.get("excluded_reuse", [])),
            base_plasmid_name=str(data.get("base_plasmid_name", "")),
            target_cds_name=str(data.get("target_cds_name", "")),
        )


@dataclass(frozen=True)
class PlannerInput:
    """Everything the pure planner needs to produce a :class:`PlanGraph`."""

    base_plasmid: PlasmidRef
    target_cds: CDSRef
    targets: tuple[TargetVariant, ...]
    available_constructs: tuple[AvailableConstruct, ...] = ()
    primer_settings: PrimerSettings = field(default_factory=PrimerSettings)
    max_primer_groups_per_step: int = 1
    mode: ProtocolMode = ProtocolMode.STANDARD
    reuse: bool = True
    label_prefix: str = ""
    excluded_reuse: tuple[str, ...] = ()
    root: VariantRef | None = None
    document_history: bool = False
    """List the steps that built every reused (achieved) construct, from WT, with status ``achieved``."""
