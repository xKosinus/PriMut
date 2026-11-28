"""
v2 SQLModel tables for the plan-first PriMut workflow.

All persistence tables live here and are re-exported from :mod:`primut.io.db`
for backwards compatibility. The legacy :class:`WildtypeSequence` v1 table is
kept until the GUI migrates to :class:`Plasmid`.
"""

from __future__ import annotations

from datetime import datetime

from sqlalchemy import UniqueConstraint
from sqlmodel import Field, SQLModel


class _RecordBase(SQLModel):
    """Common audit fields shared by all persisted records."""

    id: int | None = Field(default=None, primary_key=True)
    created_at: datetime = Field(default_factory=datetime.now)
    modified_at: datetime | None = None


class Plasmid(_RecordBase, table=True):
    """A plasmid construct: sequence, topology, annotations and provenance."""

    name: str = Field(index=True)
    sequence: str
    topology: str = "circular"
    annotations_json: str = "[]"
    description: str = ""
    source: str = ""
    sequence_hash: str = Field(index=True)
    revision: int = 1
    parent_plasmid_id: int | None = Field(default=None, foreign_key="plasmid.id")
    is_reference: bool = False


class CodingSequence(_RecordBase, table=True):
    """
    A CDS region within a plasmid.

    ``start`` and ``end`` are 0-based half-open coordinates on the plasmid's
    plus strand (``start`` inclusive, ``end`` exclusive), matching the rest of
    the database and editor model. GenBank coordinates (1-based, inclusive)
    are converted only at the GenBank import/export boundary of the editor,
    never here.
    """

    plasmid_id: int = Field(foreign_key="plasmid.id", index=True)
    name: str
    start: int
    end: int
    strand: int = 1
    frame: int = 0
    protein: str | None = None
    is_target: bool = False
    is_active: bool = True


class Variant(_RecordBase, table=True):
    """
    A saved variant in the persistent databank.

    ``sequence_hash`` is the hash of the variant's ``dna`` (see
    :func:`primut.io.plasmid_io.sequence_hash`) when DNA was supplied. It is
    ``""`` when no DNA is known, which means "unknown" rather than the hash of
    an empty sequence.
    """

    label: str = Field(unique=True, index=True)
    plasmid_id: int | None = Field(default=None, foreign_key="plasmid.id", index=True)
    cds_id: int | None = Field(default=None, foreign_key="codingsequence.id")
    mutations: str = Field(default="", index=True)
    dna: str | None = None
    sequence_hash: str = Field(default="", index=True)  # "" = unknown/no DNA; else hash of `dna`
    status: str = Field(default="planned", index=True)
    verification: str = "none"
    origin: str = "databank"
    notes: str = ""
    wt_label: str | None = None  # legacy compatibility


class Primer(_RecordBase, table=True):
    """A designed or imported primer."""

    name: str = Field(index=True)
    sequence: str = Field(index=True)
    tm: float | None = None
    gc: float | None = None
    source: str = "manual"
    notes: str = ""


class MutagenesisPlan(_RecordBase, table=True):
    """A plan-first mutagenesis plan for one target CDS on a base plasmid."""

    name: str = Field(index=True)
    base_plasmid_id: int = Field(foreign_key="plasmid.id")
    target_cds_id: int = Field(foreign_key="codingsequence.id")
    base_sequence_hash: str = ""
    parent_plan_id: int | None = Field(default=None, foreign_key="mutagenesisplan.id")
    fork_variant_id: int | None = Field(default=None, foreign_key="variant.id")
    status: str = Field(default="draft", index=True)
    description: str = ""
    settings_json: str = "{}"
    current_version: int = 1


class PlanVersion(_RecordBase, table=True):
    """An immutable version of a mutagenesis plan."""

    __table_args__ = (UniqueConstraint("plan_id", "version", name="uq_plan_version"),)

    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    version: int
    parent_version_id: int | None = Field(default=None, foreign_key="planversion.id")
    reason: str = "initial"
    note: str = ""


class PlanTarget(_RecordBase, table=True):
    """A variant targeted by a plan, with its ordering index."""

    __table_args__ = (UniqueConstraint("plan_id", "variant_id", name="uq_plan_target"),)

    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    variant_id: int = Field(foreign_key="variant.id")
    target_index: int = 0


class PlanStep(_RecordBase, table=True):
    """One mutagenesis step (parent variant -> child variant) within a plan version."""

    plan_version_id: int = Field(foreign_key="planversion.id", index=True)
    round_number: int = 1
    order_in_round: int = 0
    parent_variant_id: int | None = Field(default=None, foreign_key="variant.id")
    child_variant_id: int = Field(foreign_key="variant.id")
    mutations_added: str = ""
    primer_set_json: str = "{}"
    mode: str = "standard"
    status: str = Field(default="planned", index=True)
    notes: str = ""


class StepOutcome(_RecordBase, table=True):
    """The recorded outcome of an executed plan step."""

    step_id: int = Field(foreign_key="planstep.id", index=True)
    outcome: str = "achieved"
    observed_mutations: str = ""
    unexpected_mutations: str = ""
    sequence_verified: bool = False
    clone_label: str = ""
    recorded_by: str = ""
    note_id: int | None = Field(default=None, foreign_key="note.id")


class Amendment(_RecordBase, table=True):
    """A plan amendment: a new version branched from a base version."""

    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    base_version_id: int = Field(foreign_key="planversion.id")
    new_version_id: int = Field(foreign_key="planversion.id")
    failed_step_id: int | None = Field(default=None, foreign_key="planstep.id")
    restart_variant_id: int | None = Field(default=None, foreign_key="variant.id")
    retained_mutations: str = ""
    abandoned_mutations: str = ""
    reason: str = ""


class Note(_RecordBase, table=True):
    """A free-form note attached to any record or annotation."""

    subject_type: str = Field(index=True)
    subject_id: str = Field(index=True)
    body: str
    author: str = ""
    tags: str = ""
    pinned: bool = False
    archived: bool = False


class WildtypeSequence(_RecordBase, table=True):
    """Legacy v1 table, kept until the GUI migrates to Plasmid."""

    name: str = Field(index=True, unique=True)
    dna: str | None = None
    protein: str | None = None
