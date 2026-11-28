# PriMut Workflow v2 — Phase 0 Persistence Foundation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the v2 persistence model — plasmids, CDS projections, variants, primers, plans, plan versions, targets, steps, outcomes, amendments, and notes — with a safe v1→v2 migration, without changing GUI or planner behaviour.

**Architecture:** Split SQLModel table definitions into `io/models.py`, keep `io/db.py` as the engine/session facade, and add focused repositories (`plasmid_io`, `variant_io`, `plan_io`, `note_io`, `primer_db`). `variant_io` replaces the databank internals while `databank_io` remains a compatibility wrapper, so the current GUI and tests keep working. A versioned migration runner in `io/migrations.py` boots new databases at schema version 2 and migrates v1 databases after taking a backup.

**Tech Stack:** Python 3.13, SQLModel over SQLite, pydantic v2, pytest, ruff, zuban.

**Spec:** `docs/development/PriMut_software_specification.md` (v2.0; especially §4.5, §7.2, §7.7, §8.4, §10).

## Global Constraints

- Python **3.13**; type hints on every function; Google-style docstrings on public APIs; ruff line length **120**.
- Internal coordinates are **0-based, half-open** `[start, end)`; GenBank conversion happens only at the editor boundary.
- Mutation sets are canonical strings sorted by numeric position: `K2N,L58A,N123G`; compare sets, never raw strings.
- `Variant` rows are **global**; a variant achieved in one plan is achieved everywhere. Phase 0 keeps `Variant.plasmid_id` nullable for legacy/direct row construction; `variant_io` always sets it, and a later migration can tighten the column.
- A plan version's **graph** (steps/targets/primers) is immutable once a newer version exists; variant status and notes remain global and mutable.
- `PlanTarget` is plan-level. Amendments preserve the target set; changing targets requires a branch or a new plan.
- Referenced plasmid revisions are immutable; editing one creates a new `Plasmid` row with `revision + 1` and `parent_plasmid_id`.
- Notes are polymorphic: `subject_type` plus a **string** `subject_id` (decimal row id or annotation UUID); soft-delete via `archived`.
- Every write is transactional; migration copies the database to `*.bak-YYYYMMDD-HHMMSS` before changing it.
- This phase adds **no GUI, planner, editor, or export code**. Keep all existing imports and CLI behaviour working.
- **Transitional compatibility:** keep `WildtypeSequence` and `Variant.wt_label` until the GUI migrates; `databank_io` delegates to `variant_io` so old call sites keep working.

## Review Focus

These are the failure modes most likely to bite a user of the persistence layer. Each gets a test in the owning task.

1. A v1 database containing variants with a missing or unknown `wt_label` must migrate without losing rows.
2. A plasmid or variant referenced by a plan, target, step, or amendment must not be hard-deleted.
3. Re-running the migration after a partial failure must not duplicate plasmids or variants.
4. Notes attached to an annotation UUID and notes attached to an integer row id must both work in the same table.
5. A failed plan/version write must leave no partial plan row behind (transaction rollback).

---

## Program sequence

The spec covers several independently shippable subsystems. This is the first of seven plans:

| Plan | Deliverable |
|---|---|
| **0 (this plan)** | Persistence foundation: schema, migration, repositories |
| 1 | `primut-plasmid-editor` foundation: model, GenBank/FASTA/SnapGene I/O, circular/linear/sequence views |
| 2 | Editor completion: annotation dialogs, inspector, find, enzymes, ORFs, overlays, autosave |
| 3 | Startup dashboard, New Plan wizard, plasmid/CDS selection |
| 4 | Planner, build-order optimisation, plan review, branching |
| 5 | Execution, per-mutation outcomes, amendment/salvage, notes UI |
| 6 | Protocol/CSV/SVG/label exports, CLI, packaging, accessibility QA |

Each plan produces working, testable software on its own. Plan 0 changes no visible behaviour; it is complete when the full existing test suite still passes and the new persistence tests pass.

---

### Task 1: Split and extend the SQLModel schema

**Files:**
- Create: `src/primut/io/models.py`
- Modify: `src/primut/io/db.py:1-80`
- Test: `tests/test_models_v2.py`

**Interfaces:**
- Produces: `models._RecordBase`, `Plasmid`, `CodingSequence`, `Variant`, `Primer`, `MutagenesisPlan`, `PlanVersion`, `PlanTarget`, `PlanStep`, `StepOutcome`, `Amendment`, `Note`, and the legacy `WildtypeSequence`.
- Produces: `db.get_engine(db_path: Path | str | None = None) -> Engine`, `db.get_session(engine: Engine) -> Iterator[Session]`, and re-exports of every model so `from primut.io.db import Variant` keeps working.
- Consumes: nothing beyond SQLModel.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_models_v2.py`:

```python
"""Tests for the v2 SQLModel tables."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine
from sqlalchemy.exc import IntegrityError
from sqlmodel import select

from primut.io.db import (
    Amendment,
    CodingSequence,
    MutagenesisPlan,
    Note,
    PlanStep,
    PlanTarget,
    PlanVersion,
    Plasmid,
    Primer,
    StepOutcome,
    Variant,
    WildtypeSequence,
    get_session,
)


def test_v2_models_can_be_persisted(engine: Engine) -> None:
    with get_session(engine) as session:
        plasmid = Plasmid(
            name="pET-3FCR",
            sequence="ATGAAATAG",
            topology="circular",
            annotations_json="[]",
            source="test",
            sequence_hash="abc123",
        )
        session.add(plasmid)
        session.flush()

        cds = CodingSequence(
            plasmid_id=plasmid.id or 0,
            name="3FCR",
            start=0,
            end=9,
            strand=1,
            frame=0,
            protein="MK*",
            is_target=True,
        )
        session.add(cds)
        session.flush()

        variant = Variant(
            label="V1",
            plasmid_id=plasmid.id or 0,
            cds_id=cds.id,
            mutations="K2N",
            dna="ATGAAATAG",
            status="planned",
        )
        session.add(variant)
        session.flush()

        primer = Primer(name="fwd", sequence="ATGAAATAG", tm=60.0)
        note = Note(subject_type="variant", subject_id=str(variant.id), body="clone 1")
        session.add(primer)
        session.add(note)
        session.flush()

        plan = MutagenesisPlan(
            name="3FCR round 1",
            base_plasmid_id=plasmid.id or 0,
            target_cds_id=cds.id or 0,
        )
        session.add(plan)
        session.flush()

        version = PlanVersion(plan_id=plan.id or 0, version=1, reason="initial")
        session.add(version)
        session.flush()

        target = PlanTarget(plan_id=plan.id or 0, variant_id=variant.id or 0)
        step = PlanStep(
            plan_version_id=version.id or 0,
            round_number=1,
            parent_variant_id=None,
            child_variant_id=variant.id or 0,
            mutations_added="K2N",
        )
        session.add(target)
        session.add(step)
        session.flush()

        outcome = StepOutcome(step_id=step.id or 0, outcome="achieved")
        amendment = Amendment(
            plan_id=plan.id or 0,
            base_version_id=version.id or 0,
            new_version_id=version.id or 0,
            reason="test",
        )
        session.add(outcome)
        session.add(amendment)

    with get_session(engine) as session:
        assert session.exec(select(Plasmid)).one().name == "pET-3FCR"
        assert session.exec(select(CodingSequence)).one().is_target is True
        assert session.exec(select(Variant)).one().status == "planned"
        assert session.exec(select(PlanVersion)).one().version == 1
        assert session.exec(select(PlanStep)).one().mutations_added == "K2N"
        assert session.exec(select(StepOutcome)).one().outcome == "achieved"
        assert session.exec(select(Note)).one().subject_id == "V1"


def test_note_subject_id_accepts_annotation_uuid(engine: Engine) -> None:
    with get_session(engine) as session:
        session.add(Note(subject_type="annotation", subject_id="ann-123e4567", body="primer note"))
    with get_session(engine) as session:
        note = session.exec(select(Note).where(Note.subject_type == "annotation")).one()
        assert note.subject_id == "ann-123e4567"


def test_variant_label_is_unique(engine: Engine) -> None:
    with get_session(engine) as session:
        plasmid = Plasmid(name="p", sequence="ATG", sequence_hash="h")
        session.add(plasmid)
        session.flush()
        session.add(Variant(label="dup", plasmid_id=plasmid.id or 0, mutations="K2N"))
        session.add(Variant(label="dup", plasmid_id=plasmid.id or 0, mutations="L58A"))
        with pytest.raises(IntegrityError):
            session.flush()


def test_legacy_models_are_still_importable_and_persisted(engine: Engine) -> None:
    with get_session(engine) as session:
        session.add(WildtypeSequence(name="legacy_wt", dna="ATGAAATAG", protein="MK*"))
    with get_session(engine) as session:
        assert session.exec(select(WildtypeSequence)).one().name == "legacy_wt"
```

Update `tests/test_db.py` only if a direct `Variant(...)` construction needs a `plasmid_id`; Phase 0 keeps `Variant.plasmid_id` nullable for legacy rows, so the existing tests should continue to pass unchanged. New variants created through `variant_io` always set it.

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_models_v2.py tests/test_db.py -q`
Expected: FAIL with `ImportError: cannot import name 'Plasmid'` (or the new models are absent).

- [ ] **Step 3: Implement `io/models.py` and re-export from `io/db.py`**

Create `io/models.py` with the exact schema from spec §10.2–§10.4. Use these names and fields:

```python
from datetime import datetime
from sqlalchemy import Column, UniqueConstraint
from sqlmodel import Field, SQLModel


class _RecordBase(SQLModel):
    id: int | None = Field(default=None, primary_key=True)
    created_at: datetime = Field(default_factory=datetime.now)
    modified_at: datetime | None = None


class Plasmid(_RecordBase, table=True):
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
    label: str = Field(unique=True, index=True)
    plasmid_id: int | None = Field(default=None, foreign_key="plasmid.id", index=True)
    cds_id: int | None = Field(default=None, foreign_key="codingsequence.id")
    mutations: str = Field(default="", index=True)
    dna: str | None = None
    sequence_hash: str = Field(default="", index=True)
    status: str = Field(default="planned", index=True)
    verification: str = "none"
    origin: str = "databank"
    notes: str = ""
    wt_label: str | None = None  # legacy compatibility


class Primer(_RecordBase, table=True):
    name: str = Field(index=True)
    sequence: str = Field(index=True)
    tm: float | None = None
    gc: float | None = None
    source: str = "manual"
    notes: str = ""


class MutagenesisPlan(_RecordBase, table=True):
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
    __table_args__ = (UniqueConstraint("plan_id", "version", name="uq_plan_version"),)
    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    version: int
    parent_version_id: int | None = Field(default=None, foreign_key="planversion.id")
    reason: str = "initial"
    note: str = ""


class PlanTarget(_RecordBase, table=True):
    __table_args__ = (UniqueConstraint("plan_id", "variant_id", name="uq_plan_target"),)
    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    variant_id: int = Field(foreign_key="variant.id")
    target_index: int = 0


class PlanStep(_RecordBase, table=True):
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
    step_id: int = Field(foreign_key="planstep.id", index=True)
    outcome: str = "achieved"
    observed_mutations: str = ""
    unexpected_mutations: str = ""
    sequence_verified: bool = False
    clone_label: str = ""
    recorded_by: str = ""
    note_id: int | None = Field(default=None, foreign_key="note.id")


class Amendment(_RecordBase, table=True):
    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    base_version_id: int = Field(foreign_key="planversion.id")
    new_version_id: int = Field(foreign_key="planversion.id")
    failed_step_id: int | None = Field(default=None, foreign_key="planstep.id")
    restart_variant_id: int | None = Field(default=None, foreign_key="variant.id")
    retained_mutations: str = ""
    abandoned_mutations: str = ""
    reason: str = ""


class Note(_RecordBase, table=True):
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
```

In `io/db.py`, replace the local model definitions with imports/re-exports:

```python
from primut.io.models import (
    Amendment,
    CodingSequence,
    MutagenesisPlan,
    Note,
    PlanStep,
    PlanTarget,
    PlanVersion,
    Plasmid,
    Primer,
    StepOutcome,
    Variant,
    WildtypeSequence,
    _RecordBase,
)
```

Keep `get_engine` and `get_session` unchanged for this task (the migration runner arrives in Task 2). Ensure `SQLModel.metadata.create_all(engine)` still runs after all models are imported.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_models_v2.py tests/test_db.py -q`
Expected: PASS.

- [ ] **Step 5: Run the existing persistence tests**

Run: `uv run pytest tests/test_databank_io.py tests/test_wt_io.py -q`
Expected: PASS. If `test_wt_io` needs a model change, report it before editing.

- [ ] **Step 6: Commit**

```bash
git add src/primut/io/models.py src/primut/io/db.py tests/test_models_v2.py tests/test_db.py
git commit -m "feat(db): add v2 persistence models"
```

---

### Task 2: Add schema versioning and new-database bootstrap

**Files:**
- Create: `src/primut/io/migrations.py`
- Modify: `src/primut/io/db.py:50-80` (`get_engine` calls `ensure_schema`)
- Test: `tests/test_migrations.py`

**Interfaces:**
- Produces: `migrations.CURRENT_SCHEMA_VERSION: int = 2`
- Produces: `migrations.SchemaVersionError(Exception)`
- Produces: `migrations.ensure_schema(engine: Engine, db_path: Path | None = None) -> None`
- Produces: `migrations.get_schema_version(engine: Engine) -> int`
- Produces: `migrations.set_schema_version(engine: Engine, version: int) -> None`
- Consumes: `SQLModel.metadata`, `engine`, `inspect`, `PRAGMA user_version`.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_migrations.py`:

```python
"""Tests for schema versioning and migration."""

from __future__ import annotations

from pathlib import Path

import pytest
from sqlalchemy import inspect
from sqlalchemy.engine import Engine

from primut.io import migrations
from primut.io.db import get_engine


def test_new_database_is_schema_version_2(tmp_path: Path) -> None:
    path = tmp_path / "new.db"
    engine = get_engine(path)
    assert migrations.get_schema_version(engine) == 2
    assert "plasmid" in inspect(engine).get_table_names()
    assert "mutagenesisplan" in inspect(engine).get_table_names()


def test_ensure_schema_is_idempotent(tmp_path: Path) -> None:
    path = tmp_path / "idempotent.db"
    engine = get_engine(path)
    migrations.ensure_schema(engine, path)
    migrations.ensure_schema(engine, path)
    assert migrations.get_schema_version(engine) == 2


def test_future_schema_version_raises(tmp_path: Path) -> None:
    path = tmp_path / "future.db"
    engine = get_engine(path)
    migrations.set_schema_version(engine, 99)
    with pytest.raises(migrations.SchemaVersionError, match="99"):
        migrations.ensure_schema(engine, path)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_migrations.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'primut.io.migrations'`.

- [ ] **Step 3: Implement the version primitives and bootstrap**

Create `io/migrations.py`:

```python
CURRENT_SCHEMA_VERSION = 2


class SchemaVersionError(RuntimeError):
    """Raised when a database has an unsupported schema version."""


def get_schema_version(engine: Engine) -> int:
    with engine.connect() as conn:
        return int(conn.exec_driver_sql("PRAGMA user_version").scalar_one())


def set_schema_version(engine: Engine, version: int) -> None:
    with engine.begin() as conn:
        conn.exec_driver_sql(f"PRAGMA user_version = {int(version)}")


def ensure_schema(engine: Engine, db_path: Path | None = None) -> None:
    version = get_schema_version(engine)
    if version > CURRENT_SCHEMA_VERSION:
        raise SchemaVersionError(f"database schema version {version} is newer than supported {CURRENT_SCHEMA_VERSION}")
    if version == 0:
        # v1 migration is added in Task 3; for now this is a new/empty database.
        SQLModel.metadata.create_all(engine)
        set_schema_version(engine, CURRENT_SCHEMA_VERSION)
        return
    SQLModel.metadata.create_all(engine)
    if version < CURRENT_SCHEMA_VERSION:
        raise SchemaVersionError(f"database schema version {version} needs migration (Task 3)")
```

Modify `get_engine`:

```python
path = Path(db_path) if db_path else _default_db_path()
path.parent.mkdir(parents=True, exist_ok=True)
engine = create_engine(f"sqlite:///{path}")
ensure_schema(engine, path)
return engine
```

Import `ensure_schema` from `primut.io.migrations`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_migrations.py tests/test_db.py tests/test_databank_io.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/migrations.py src/primut/io/db.py tests/test_migrations.py
git commit -m "feat(db): add schema versioning"
```

---

### Task 3: Migrate v1 databases with a backup

**Files:**
- Modify: `src/primut/io/migrations.py`
- Test: `tests/test_migrations.py`
- Create fixture helper: `tests/_v1_fixture.py`

**Interfaces:**
- Produces: `migrations.migrate_v1_to_v2(engine: Engine, db_path: Path) -> None`
- Produces: `migrations.backup_database(db_path: Path) -> Path`
- Consumes: v1 tables `wildtypesequence` and `variant`.

- [ ] **Step 1: Write the failing tests**

Create `tests/_v1_fixture.py`:

```python
"""Build a minimal v1 SQLite database for migration tests."""

from __future__ import annotations

import sqlite3
from pathlib import Path


def build_v1_database(path: Path) -> None:
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE wildtypesequence (
            id INTEGER PRIMARY KEY,
            created_at DATETIME,
            modified_at DATETIME,
            name VARCHAR,
            dna VARCHAR,
            protein VARCHAR
        );
        CREATE TABLE variant (
            id INTEGER PRIMARY KEY,
            created_at DATETIME,
            modified_at DATETIME,
            label VARCHAR,
            mutations VARCHAR,
            dna VARCHAR,
            wt_label VARCHAR
        );
        INSERT INTO wildtypesequence (name, dna, protein)
        VALUES ('3FCR_WT', 'ATGAAATAG', 'MK*');
        INSERT INTO wildtypesequence (name, dna, protein)
        VALUES ('protein_only', NULL, 'MK*');
        INSERT INTO variant (label, mutations, dna, wt_label)
        VALUES ('v1', 'K2N', 'ATGAAATAG', '3FCR_WT');
        INSERT INTO variant (label, mutations, dna, wt_label)
        VALUES ('v2', 'K2N,L58A', NULL, NULL);
        """
    )
    conn.commit()
    conn.close()
```

Add tests to `tests/test_migrations.py`:

```python
from sqlmodel import select

from primut.io.db import Plasmid, Variant, get_session
from tests._v1_fixture import build_v1_database


def test_v1_database_migrates(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    engine = get_engine(path)

    assert migrations.get_schema_version(engine) == 2
    with get_session(engine) as session:
        plasmids = session.exec(select(Plasmid)).all()
        assert {p.name for p in plasmids} >= {"3FCR_WT", "protein_only"}
        v1 = session.exec(select(Variant).where(Variant.label == "v1")).one()
        assert v1.plasmid_id is not None
        assert v1.status == "achieved"
        v2 = session.exec(select(Variant).where(Variant.label == "v2")).one()
        assert v2.plasmid_id is not None


def test_v1_migration_creates_backup(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    get_engine(path)
    assert list(tmp_path.glob("v1.db.bak-*"))


def test_v1_migration_is_idempotent(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    get_engine(path)
    engine = get_engine(path)
    with get_session(engine) as session:
        # 2 legacy WTs + 1 "Imported constructs" placeholder for the NULL wt_label.
        assert len(session.exec(select(Plasmid)).all()) == 3
        assert len(session.exec(select(Variant)).all()) == 2


def test_partial_migration_resumes(tmp_path: Path) -> None:
    """If a previous run renamed variant -> variant_v1, the next run resumes."""
    import sqlite3

    path = tmp_path / "partial.db"
    build_v1_database(path)
    conn = sqlite3.connect(path)
    conn.execute("ALTER TABLE variant RENAME TO variant_v1")
    conn.commit()
    conn.close()

    engine = get_engine(path)
    assert migrations.get_schema_version(engine) == 2
    with get_session(engine) as session:
        assert len(session.exec(select(Variant)).all()) == 2


def test_variant_without_wt_label_gets_imported_plasmid(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    engine = get_engine(path)
    with get_session(engine) as session:
        v2 = session.exec(select(Variant).where(Variant.label == "v2")).one()
        plasmid = session.get(Plasmid, v2.plasmid_id)
        assert plasmid is not None
        assert plasmid.name == "Imported constructs"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_migrations.py -q`
Expected: FAIL because `migrate_v1_to_v2` is missing and the v1 tables are not detected.

- [ ] **Step 3: Implement backup and v1 migration**

In `ensure_schema`, detect a v1 database **before** `create_all`. A partial migration may have already renamed `variant` to `variant_v1`, so detect that too:

```python
existing = set(inspect(engine).get_table_names())
is_v1 = version == 0 and ("variant_v1" in existing or ("variant" in existing and "plasmid" not in existing))
if is_v1:
    if db_path is None:
        raise SchemaVersionError("v1 database migration requires a file path")
    backup_database(db_path)
    migrate_v1_to_v2(engine, db_path)
    set_schema_version(engine, CURRENT_SCHEMA_VERSION)
    return
```

`backup_database` copies to `db_path.with_name(db_path.name + ".bak-" + timestamp)` with `shutil.copy2`.

`migrate_v1_to_v2` must handle the **schema shape change**, not just row copies. The old `variant` table lacks the new columns, so renaming it and letting SQLModel create the new table is safer than `ALTER TABLE`:

1. If `variant_v1` does not exist, rename `variant` to `variant_v1` with raw SQL. If `variant` and `variant_v1` both exist (partial run), delete the rows from the new `variant` table and recopy from `variant_v1`; do not drop `variant_v1` until the copy succeeds.
2. Call `SQLModel.metadata.create_all(engine)` to create `plasmid`, the new `variant`, and all other v2 tables.
3. Read `wildtypesequence` rows with the stdlib `sqlite3` module; for each, create a `Plasmid` with `name`, `sequence=dna or ""`, `topology="linear"`, `source="legacy"`, `is_reference=True`, `sequence_hash=sha256((dna or "").upper())`, `revision=1`.
4. Build `{wt_name: plasmid_id}`.
5. Read `variant_v1` rows; for each, resolve `wt_label` to a plasmid id. If missing/unknown, use/create a single `"Imported constructs"` plasmid (`source="legacy-import"`, `is_reference=False`, sequence `""`; the variant keeps its own `dna`).
6. Create the new `Variant` rows with `label`, `mutations`, `dna`, `wt_label`, `plasmid_id`, `status="achieved"`, `verification="none"`, `origin="databank"`, and `sequence_hash` from `dna`.
7. Drop `variant_v1` after the copy succeeds. Keep `wildtypesequence` for legacy imports.
8. Commit once. On exception, roll back and leave the backup in place; the next run resumes from `variant_v1`.

Use `datetime.fromisoformat` when the old timestamp is a string; otherwise use `datetime.now()`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_migrations.py tests/test_db.py -q`
Expected: PASS, including the new v1 fixture tests.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/migrations.py tests/test_migrations.py tests/_v1_fixture.py
git commit -m "feat(db): migrate v1 databases to schema v2"
```

---

### Task 4: Implement the plasmid and CDS repository

**Files:**
- Create: `src/primut/io/plasmid_io.py`
- Test: `tests/test_plasmid_io.py`

**Interfaces:**
- Produces: `sequence_hash(sequence: str) -> str`
- Produces: `create_plasmid(engine, *, name, sequence, topology="circular", annotations_json="[]", description="", source="", parent_plasmid_id=None, is_reference=False) -> Plasmid`
- Produces: `get_plasmid(engine, plasmid_id) -> Plasmid | None`
- Produces: `get_plasmid_by_hash(engine, hash_value) -> Plasmid | None`
- Produces: `list_plasmids(engine, query="") -> list[Plasmid]`
- Produces: `create_revision(engine, plasmid_id, *, sequence=None, annotations_json=None, topology=None) -> Plasmid`
- Produces: `update_plasmid_metadata(engine, plasmid_id, *, name=None, description=None) -> Plasmid | None`
- Produces: `is_referenced(engine, plasmid_id) -> bool`
- Produces: `delete_plasmid(engine, plasmid_id) -> bool`
- Produces: `add_cds(engine, plasmid_id, *, name, start, end, strand=1, frame=0, protein=None, is_target=False) -> CodingSequence`
- Produces: `list_cds(engine, plasmid_id) -> list[CodingSequence]`
- Produces: `get_target_cds(engine, plasmid_id) -> CodingSequence | None`
- Produces: `set_target_cds(engine, plasmid_id, cds_id) -> CodingSequence | None`
- Produces: `deactivate_cds(engine, cds_id) -> CodingSequence | None`

- [ ] **Step 1: Write the failing tests**

Create `tests/test_plasmid_io.py`:

```python
"""Tests for the plasmid/CDS repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plasmid_io, variant_io


def test_create_and_get_plasmid(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG", topology="circular", source="test")
    assert plasmid.id is not None
    assert plasmid.sequence_hash == plasmid_io.sequence_hash("ATGAAATAG")
    assert plasmid_io.get_plasmid(engine, plasmid.id or 0) == plasmid
    assert plasmid_io.get_plasmid_by_hash(engine, plasmid.sequence_hash) == plasmid


def test_sequence_hash_is_case_insensitive(engine: Engine) -> None:
    assert plasmid_io.sequence_hash("atgaaa") == plasmid_io.sequence_hash("ATGAAA")


def test_create_revision_copies_and_links(engine: Engine) -> None:
    original = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA", annotations_json="[]")
    revision = plasmid_io.create_revision(engine, original.id or 0, sequence="ATGAAATAG")
    assert revision.id != original.id
    assert revision.revision == original.revision + 1
    assert revision.parent_plasmid_id == original.id
    assert revision.sequence == "ATGAAATAG"
    assert plasmid_io.get_plasmid(engine, original.id or 0).sequence == "ATGAAA"


def test_referenced_plasmid_cannot_be_deleted(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    assert plasmid_io.is_referenced(engine, plasmid.id or 0) is True
    with pytest.raises(ValueError, match="referenced"):
        plasmid_io.delete_plasmid(engine, plasmid.id or 0)


def test_unreferenced_plasmid_can_be_deleted(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    assert plasmid_io.delete_plasmid(engine, plasmid.id or 0) is True
    assert plasmid_io.get_plasmid(engine, plasmid.id or 0) is None


def test_cds_target_and_deactivation(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG")
    first = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds1", start=0, end=9, is_target=True)
    second = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds2", start=0, end=6)
    assert plasmid_io.get_target_cds(engine, plasmid.id or 0) == first  # type: ignore[comparison-overlap]
    assert plasmid_io.set_target_cds(engine, plasmid.id or 0, second.id or 0) == second
    assert plasmid_io.get_target_cds(engine, plasmid.id or 0) == second  # type: ignore[comparison-overlap]
    assert plasmid_io.deactivate_cds(engine, first.id or 0).is_active is False


def test_cds_coordinates_are_validated(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    with pytest.raises(ValueError, match="coordinates"):
        plasmid_io.add_cds(engine, plasmid.id or 0, name="bad", start=4, end=99)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_plasmid_io.py -q`
Expected: FAIL with `ModuleNotFoundError: No module named 'primut.io.plasmid_io'`.

- [ ] **Step 3: Implement `plasmid_io.py`**

Key rules:

- `sequence_hash` = `hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()`.
- `create_plasmid` rejects empty names and invalid topology (`circular`/`linear`), and computes `sequence_hash`.
- `create_revision` copies `name`, `description`, `source`, `is_reference`, and the omitted fields from the parent; sets `revision = parent.revision + 1`, `parent_plasmid_id = parent.id`, and a new hash if the sequence changed.
- `is_referenced` queries `Variant.plasmid_id`, `MutagenesisPlan.base_plasmid_id`, and `CodingSequence.plasmid_id`.
- `create_plasmid` rejects empty names and topology outside `circular`/`linear`, but **allows an empty sequence** for legacy/imported placeholders; do not add an empty-sequence rejection.
- `update_plasmid_metadata` edits only `name`/`description` on any row. Referenced revisions remain immutable for `sequence`, `annotations_json`, and `topology`; those go through `create_revision`. Add/keep a test for metadata edits if useful.
- `delete_plasmid` raises `ValueError("plasmid is referenced ...")` if `is_referenced` or any CDS exists; otherwise deletes the row.
- `add_cds` validates `0 <= start < end <= len(plasmid.sequence)`; for circular plasmids it still requires `end <= len(sequence)` (origin-spanning CDS is represented by segments in the editor, not here).
- `set_target_cds` clears `is_target` on all CDS rows of the plasmid, then sets it on the chosen row; returns `None` if the CDS does not belong to the plasmid.
- `deactivate_cds` sets `is_active=False` and returns the row.
- All functions use `get_session(engine)`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_plasmid_io.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/plasmid_io.py tests/test_plasmid_io.py
git commit -m "feat(db): add plasmid and CDS repository"
```

---

### Task 5: Implement the v2 variant repository and keep `databank_io` compatible

**Files:**
- Create: `src/primut/io/variant_io.py`
- Modify: `src/primut/io/databank_io.py`
- Modify: `tests/test_plasmid_io.py` (replace the direct `Variant` insert in `test_referenced_plasmid_cannot_be_deleted` with `variant_io.add_variant`)
- Test: `tests/test_variant_io.py`
- Keep passing: `tests/test_databank_io.py`

**Interfaces:**
- Produces: `canonical_mutations(mutations: str | list[str]) -> str`
- Produces: `add_variant(engine, label, mutations, *, plasmid_id=None, cds_id=None, dna=None, status="planned", verification="none", origin="databank", wt_label=None) -> Variant`
- Produces: `get_variant(engine, label) -> Variant | None`
- Produces: `get_variant_by_id(engine, variant_id) -> Variant | None`
- Produces: `search_variants(engine, query="", mutation_count=None, status=None, plasmid_id=None) -> list[Variant]`
- Produces: `update_variant(engine, label, *, mutations=None, dna=None, status=None, verification=None, notes=None, plasmid_id=None, cds_id=None) -> Variant | None`
- Produces: `archive_variants(engine, labels) -> int`
- Produces: `delete_variants(engine, labels) -> int`
- Produces: `load_databank(engine) -> dict[str, str]`
- Produces: `push_undo(engine, state) -> None`, `apply_undo(engine) -> dict[str, str] | None`
- Compatibility: `databank_io` re-exports the same names and keeps the old signatures.

- [ ] **Step 1: Write the failing tests**

Create `tests/test_variant_io.py`:

```python
"""Tests for the v2 variant repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plasmid_io, variant_io
from primut.io.db import Plasmid


def test_canonical_mutations_sorts_by_position() -> None:
    assert variant_io.canonical_mutations("N123G,L58A,K2N") == "K2N,L58A,N123G"
    assert variant_io.canonical_mutations(["N123G", "K2N"]) == "K2N,N123G"
    assert variant_io.canonical_mutations("") == ""


def test_add_variant_without_plasmid_uses_imported_placeholder(engine: Engine) -> None:
    variant = variant_io.add_variant(engine, "V1", "K2N")
    assert variant.plasmid_id is not None
    from primut.io.db import get_session

    with get_session(engine) as session:
        imported = session.get(Plasmid, variant.plasmid_id)
        assert imported is not None
        assert imported.name == "Imported constructs"


def test_add_variant_with_explicit_plasmid(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id, status="achieved")
    assert variant.plasmid_id == plasmid.id
    assert variant.status == "achieved"


def test_search_filters(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant_io.add_variant(engine, "3FCR-01", "K2N", plasmid_id=plasmid.id, status="achieved")
    variant_io.add_variant(engine, "3FCR-02", "K2N,L58A", plasmid_id=plasmid.id, status="planned")
    variant_io.add_variant(engine, "other-01", "K2N", plasmid_id=plasmid.id, status="achieved")
    assert [v.label for v in variant_io.search_variants(engine, "3FCR", status="achieved")] == ["3FCR-01"]
    assert [v.label for v in variant_io.search_variants(engine, "", mutation_count=2)] == ["3FCR-02"]


def test_delete_referenced_variant_is_blocked(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    from primut.io.db import CodingSequence, MutagenesisPlan, PlanTarget, get_session

    with get_session(engine) as session:
        cds = CodingSequence(plasmid_id=plasmid.id or 0, name="cds", start=0, end=6)
        session.add(cds)
        session.flush()
        plan = MutagenesisPlan(name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
        session.add(plan)
        session.flush()
        session.add(PlanTarget(plan_id=plan.id or 0, variant_id=variant.id or 0))
    with pytest.raises(ValueError, match="referenced"):
        variant_io.delete_variants(engine, ["V1"])


def test_archive_variant(engine: Engine) -> None:
    variant_io.add_variant(engine, "V1", "K2N")
    assert variant_io.archive_variants(engine, ["V1"]) == 1
    assert variant_io.get_variant(engine, "V1").status == "abandoned"  # type: ignore[union-attr]


def test_databank_wrapper_still_works(engine: Engine) -> None:
    from primut.io import databank_io

    databank_io.add_variant(engine, "legacy", "K2N")
    assert databank_io.load_databank(engine)["legacy"] == "K2N"
    assert databank_io.get_variant(engine, "legacy") is not None
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_variant_io.py tests/test_databank_io.py -q`
Expected: FAIL with `ModuleNotFoundError` or `TypeError` from the new signature.

- [ ] **Step 3: Implement `variant_io.py` and rewrite `databank_io.py` as a wrapper**

Rules:

- `canonical_mutations` splits on commas/whitespace, strips, drops empty and `"(none)"`, sorts with `core.mutation.mutation_position`, and joins with commas.
- `add_variant` without `plasmid_id` calls a private `_get_or_create_imported_plasmid(engine)`: find a plasmid named `"Imported constructs"`; create one with `source="legacy-import"`, `is_reference=False`, sequence `""`, `sequence_hash` from `plasmid_io.sequence_hash("")`.
- `add_variant` sets `sequence_hash` from `dna` when provided.
- `search_variants` keeps the existing label-substring and mutation-count behaviour, plus status/plasmid filters.
- `delete_variants` raises `ValueError("variant is referenced ...")` if any label is referenced by `PlanStep.parent_variant_id`, `PlanStep.child_variant_id`, `PlanTarget.variant_id`, `MutagenesisPlan.fork_variant_id`, or `Amendment.restart_variant_id`; otherwise deletes.
- `archive_variants` sets `status="abandoned"` and returns the count.
- `apply_undo` keeps the existing whole-databank restore behaviour; it must preserve `plasmid_id` by resolving the label to its existing row. If a label no longer exists, use the imported placeholder.
- `databank_io.py` imports and re-exports all public functions from `variant_io`; keep the module docstring and `_undo_stack` behaviour in `variant_io`.
- Update `tests/test_plasmid_io.py::test_referenced_plasmid_cannot_be_deleted` to use `variant_io.add_variant` instead of its temporary direct `Variant` insert; this removes the Task 4 bridge now that the real repository exists.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_variant_io.py tests/test_databank_io.py tests/test_db.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/variant_io.py src/primut/io/databank_io.py tests/test_variant_io.py
git commit -m "feat(db): add v2 variant repository"
```

---

### Task 6: Implement the plan, version, and target repository

**Files:**
- Create: `src/primut/io/plan_io.py`
- Test: `tests/test_plan_io.py`

**Interfaces:**
- Produces: `create_plan(engine, *, name, base_plasmid_id, target_cds_id, settings_json="{}", description="", parent_plan_id=None, fork_variant_id=None, status="draft") -> MutagenesisPlan`
- Produces: `get_plan(engine, plan_id) -> MutagenesisPlan | None`
- Produces: `list_plans(engine, *, status=None, limit=None) -> list[MutagenesisPlan]`
- Produces: `recent_plans(engine, limit=10) -> list[MutagenesisPlan]`
- Produces: `update_plan_status(engine, plan_id, status) -> MutagenesisPlan | None`
- Produces: `create_version(engine, plan_id, *, reason="amend", note="", parent_version_id=None) -> PlanVersion`
- Produces: `get_version(engine, plan_id, version) -> PlanVersion | None`
- Produces: `list_versions(engine, plan_id) -> list[PlanVersion]`
- Produces: `set_current_version(engine, plan_id, version) -> MutagenesisPlan | None`
- Produces: `add_target(engine, plan_id, variant_id, target_index=0) -> PlanTarget`
- Produces: `list_targets(engine, plan_id) -> list[PlanTarget]`
- Produces: `remove_target(engine, plan_id, variant_id) -> bool`

- [ ] **Step 1: Write the failing tests**

Create `tests/test_plan_io.py`:

```python
"""Tests for plan, version, and target persistence."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plasmid_io, plan_io, variant_io


def _setup(engine: Engine):
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds", start=0, end=9, is_target=True)
    return plasmid, cds


def test_create_plan_creates_version_one(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="round 1", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    assert plan.id is not None
    assert plan.current_version == 1
    version = plan_io.get_version(engine, plan.id or 0, 1)
    assert version is not None
    assert version.reason == "initial"


def test_create_version_increments_and_sets_current(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.create_version(engine, plan.id or 0, reason="amend", note="failed step")
    assert version.version == 2
    assert version.parent_version_id is not None
    assert plan_io.get_plan(engine, plan.id or 0).current_version == 2  # type: ignore[union-attr]


def test_create_version_twice_increments(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    first = plan_io.create_version(engine, plan.id or 0, reason="amend")
    second = plan_io.create_version(engine, plan.id or 0, reason="amend")
    assert (first.version, second.version) == (2, 3)
    assert second.parent_version_id == first.id


def test_recent_plans_are_sorted_by_update(engine: Engine) -> None:
    import time

    plasmid, cds = _setup(engine)
    first = plan_io.create_plan(engine, name="first", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    time.sleep(0.01)
    plan_io.create_plan(engine, name="second", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    time.sleep(0.01)
    plan_io.update_plan_status(engine, first.id or 0, "active")
    assert [p.name for p in plan_io.recent_plans(engine, limit=1)] == ["first"]


def test_adding_the_same_target_is_idempotent(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    first = plan_io.add_target(engine, plan.id or 0, variant.id or 0)
    second = plan_io.add_target(engine, plan.id or 0, variant.id or 0)
    assert first.id == second.id
    assert len(plan_io.list_targets(engine, plan.id or 0)) == 1


def test_invalid_plan_reference_rolls_back(engine: Engine) -> None:
    with pytest.raises(ValueError, match="plasmid"):
        plan_io.create_plan(engine, name="bad", base_plasmid_id=9999, target_cds_id=9999)
    assert plan_io.list_plans(engine) == []
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_plan_io.py -q`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `plan_io.py`**

Rules:

- `create_plan` validates the plasmid and CDS exist and the CDS belongs to the plasmid; create the plan and version 1 in **one transaction**; set `current_version=1`; on any error roll back.
- `create_version` computes `next_version = max(existing) + 1`, uses `parent_version_id = plan.current_version` resolved to a row, writes the new version, updates `plan.current_version` and `modified_at`, all in one transaction.
- `get_version` filters by `plan_id` and `version`.
- `list_plans` orders by `modified_at desc, created_at desc`; `recent_plans` applies the limit.
- `update_plan_status` validates the status against the spec's plan statuses and sets `modified_at`.
- `add_target` validates the plan and variant exist; returns the existing row if the pair already exists (idempotent), and raises `ValueError("target ...")` only for a bad plan/variant.
- `remove_target` deletes the row and returns `True`, or `False` if absent.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_plan_io.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/plan_io.py tests/test_plan_io.py
git commit -m "feat(db): add plan and version repository"
```

---

### Task 7: Add steps and outcomes

**Files:**
- Modify: `src/primut/io/plan_io.py`
- Test: `tests/test_plan_io.py`

**Interfaces:**
- Produces: `add_step(engine, plan_version_id, *, round_number, order_in_round=0, parent_variant_id, child_variant_id, mutations_added, primer_set_json="{}", mode="standard", status="planned") -> PlanStep`
- Produces: `get_step(engine, step_id) -> PlanStep | None`
- Produces: `list_steps(engine, plan_version_id) -> list[PlanStep]`
- Produces: `update_step_status(engine, step_id, status) -> PlanStep | None`
- Produces: `record_outcome(engine, step_id, *, outcome, observed_mutations="", unexpected_mutations="", sequence_verified=False, clone_label="", recorded_by="", note_id=None) -> StepOutcome`
- Produces: `get_outcome(engine, step_id) -> StepOutcome | None`

- [ ] **Step 1: Write the failing tests**

Append to `tests/test_plan_io.py`:

```python
def test_add_and_list_steps(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.get_version(engine, plan.id or 0, 1)
    child = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    step = plan_io.add_step(
        engine,
        version.id or 0,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id or 0,
        mutations_added="K2N",
    )
    assert step.mutations_added == "K2N"
    assert len(plan_io.list_steps(engine, version.id or 0)) == 1


def test_duplicate_child_in_one_version_is_rejected(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.get_version(engine, plan.id or 0, 1)
    child = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    plan_io.add_step(
        engine,
        version.id or 0,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id or 0,
        mutations_added="K2N",
    )
    with pytest.raises(ValueError, match="child"):
        plan_io.add_step(
            engine,
            version.id or 0,
            round_number=1,
            parent_variant_id=None,
            child_variant_id=child.id or 0,
            mutations_added="K2N",
        )


def test_record_partial_outcome_updates_step(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.get_version(engine, plan.id or 0, 1)
    child = variant_io.add_variant(engine, "V1", "K2N,L58A", plasmid_id=plasmid.id)
    step = plan_io.add_step(
        engine,
        version.id or 0,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id or 0,
        mutations_added="K2N,L58A",
    )
    outcome = plan_io.record_outcome(
        engine,
        step.id or 0,
        outcome="partial",
        observed_mutations="K2N",
        sequence_verified=True,
        clone_label="clone-5",
    )
    assert outcome.outcome == "partial"
    assert outcome.observed_mutations == "K2N"
    assert plan_io.get_step(engine, step.id or 0).status == "partial"  # type: ignore[union-attr]
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_plan_io.py -q`
Expected: FAIL with `AttributeError: module ... has no attribute 'add_step'`.

- [ ] **Step 3: Implement step and outcome functions**

Rules:

- `add_step` validates the version exists, parent/child variants exist, `round_number >= 1`, `mutations_added` is non-empty, and no other step in the same version has the same `child_variant_id`; canonicalises `mutations_added`.
- `list_steps` orders by `round_number, order_in_round, id`.
- `update_step_status` validates against the step statuses from the spec.
- `record_outcome` validates the step and outcome (`achieved`, `partial`, `failed`, `skipped`), canonicalises observed/unexpected mutations, writes the outcome, and updates the step status in the same transaction. Do **not** change the child variant's status here; the execution UI/planner owns that decision.
- `get_outcome` returns the latest outcome for a step (highest id) if more than one exists.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_plan_io.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/plan_io.py tests/test_plan_io.py
git commit -m "feat(db): add plan steps and outcomes"
```

---

### Task 8: Add amendments

**Files:**
- Modify: `src/primut/io/plan_io.py`
- Test: `tests/test_plan_io.py`

**Interfaces:**
- Produces: `create_amendment(engine, *, plan_id, base_version_id, new_version_id, failed_step_id=None, restart_variant_id=None, retained_mutations="", abandoned_mutations="", reason="") -> Amendment`
- Produces: `list_amendments(engine, plan_id) -> list[Amendment]`

- [ ] **Step 1: Write the failing tests**

Append to `tests/test_plan_io.py`:

```python
def test_create_amendment_links_versions(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    base = plan_io.get_version(engine, plan.id or 0, 1)
    new = plan_io.create_version(engine, plan.id or 0, reason="amend")
    amendment = plan_io.create_amendment(
        engine,
        plan_id=plan.id or 0,
        base_version_id=base.id or 0,
        new_version_id=new.id or 0,
        retained_mutations="K2N",
        abandoned_mutations="L58A",
        reason="L58A not present",
    )
    assert amendment.new_version_id == new.id
    assert plan_io.list_amendments(engine, plan.id or 0) == [amendment]


def test_amendment_rejects_version_from_other_plan(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    first = plan_io.create_plan(engine, name="a", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    second = plan_io.create_plan(engine, name="b", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    other_version = plan_io.get_version(engine, second.id or 0, 1)
    with pytest.raises(ValueError, match="plan"):
        plan_io.create_amendment(
            engine,
            plan_id=first.id or 0,
            base_version_id=other_version.id or 0,
            new_version_id=other_version.id or 0,
        )
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_plan_io.py -q`
Expected: FAIL with `AttributeError: ... create_amendment`.

- [ ] **Step 3: Implement amendment functions**

Rules:

- `create_amendment` validates both versions belong to `plan_id`, they are different, the failed step (if given) belongs to the base version, and the restart variant (if given) exists.
- Canonicalise retained/abandoned mutations.
- Return the row; do not create a version here (the caller creates it first).
- `list_amendments` orders by `created_at`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_plan_io.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/plan_io.py tests/test_plan_io.py
git commit -m "feat(db): record plan amendments"
```

---

### Task 9: Add the note repository

**Files:**
- Create: `src/primut/io/note_io.py`
- Test: `tests/test_note_io.py`

**Interfaces:**
- Produces: `SUBJECT_TYPES: frozenset[str] = frozenset({"plan", "variant", "step", "plasmid", "annotation"})`
- Produces: `add_note(engine, *, subject_type, subject_id, body, author="", tags="", pinned=False) -> Note`
- Produces: `list_notes(engine, subject_type, subject_id, include_archived=False) -> list[Note]`
- Produces: `update_note(engine, note_id, *, body=None, tags=None, pinned=None) -> Note | None`
- Produces: `archive_note(engine, note_id) -> Note | None`
- Produces: `search_notes(engine, query, *, subject_type=None) -> list[Note]`

- [ ] **Step 1: Write the failing tests**

Create `tests/test_note_io.py`:

```python
"""Tests for the note repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import note_io


def test_add_and_list_notes_for_integer_and_uuid_subjects(engine: Engine) -> None:
    note_io.add_note(engine, subject_type="variant", subject_id="42", body="clone 5")
    note_io.add_note(engine, subject_type="annotation", subject_id="ann-123e4567", body="primer note")
    assert [n.body for n in note_io.list_notes(engine, "variant", "42")] == ["clone 5"]
    assert [n.body for n in note_io.list_notes(engine, "annotation", "ann-123e4567")] == ["primer note"]


def test_unknown_subject_type_is_rejected(engine: Engine) -> None:
    with pytest.raises(ValueError, match="subject"):
        note_io.add_note(engine, subject_type="unknown", subject_id="1", body="x")


def test_pinned_notes_come_first(engine: Engine) -> None:
    note_io.add_note(engine, subject_type="variant", subject_id="1", body="normal")
    note_io.add_note(engine, subject_type="variant", subject_id="1", body="pinned", pinned=True)
    assert [n.body for n in note_io.list_notes(engine, "variant", "1")] == ["pinned", "normal"]


def test_archive_hides_note(engine: Engine) -> None:
    note = note_io.add_note(engine, subject_type="variant", subject_id="1", body="x")
    note_io.archive_note(engine, note.id or 0)
    assert note_io.list_notes(engine, "variant", "1") == []
    archived = note_io.list_notes(engine, "variant", "1", include_archived=True)
    assert [n.body for n in archived] == ["x"]
    assert archived[0].archived is True


def test_search_in_body_and_tags(engine: Engine) -> None:
    note_io.add_note(engine, subject_type="variant", subject_id="1", body="sequencing failed", tags="failed,sequencing")
    note_io.add_note(engine, subject_type="variant", subject_id="2", body="expression ok", tags="expression")
    assert [n.subject_id for n in note_io.search_notes(engine, "sequencing")] == ["1"]
    assert [n.subject_id for n in note_io.search_notes(engine, "expression", subject_type="variant")] == ["2"]
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_note_io.py -q`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `note_io.py`**

Rules:

- Validate `subject_type in SUBJECT_TYPES`; store `subject_id` as `str`.
- `list_notes` orders by `pinned desc, created_at asc, id asc`; excludes `archived` unless requested.
- `update_note` sets `modified_at` and only the supplied fields.
- `archive_note` sets `archived=True` and `modified_at`.
- `search_notes` uses `LIKE` on body and tags (case-insensitive), excludes archived, orders by `pinned desc, created_at desc`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_note_io.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/note_io.py tests/test_note_io.py
git commit -m "feat(db): add note repository"
```

---

### Task 10: Add the primer library repository

**Files:**
- Create: `src/primut/io/primer_db.py`
- Test: `tests/test_primer_db.py`

**Interfaces:**
- Produces: `add_primer(engine, *, name, sequence, tm=None, gc=None, source="manual", notes="") -> Primer`
- Produces: `get_primer(engine, primer_id) -> Primer | None`
- Produces: `list_primers(engine, query="") -> list[Primer]`
- Produces: `update_primer(engine, primer_id, *, name=None, sequence=None, tm=None, gc=None, notes=None) -> Primer | None`
- Produces: `delete_primer(engine, primer_id) -> bool`

- [ ] **Step 1: Write the failing tests**

Create `tests/test_primer_db.py`:

```python
"""Tests for the primer library repository."""

from __future__ import annotations

from sqlalchemy.engine import Engine

from primut.io import primer_db


def test_add_get_list_update_delete(engine: Engine) -> None:
    primer = primer_db.add_primer(engine, name="fwd", sequence="ATGAAATAG", tm=60.0, gc=33.3)
    assert primer.id is not None
    assert primer_db.get_primer(engine, primer.id or 0) == primer
    assert [p.name for p in primer_db.list_primers(engine, "fwd")] == ["fwd"]
    updated = primer_db.update_primer(engine, primer.id or 0, name="fwd2", tm=61.0)
    assert updated is not None and updated.name == "fwd2" and updated.tm == 61.0
    assert primer_db.delete_primer(engine, primer.id or 0) is True
    assert primer_db.get_primer(engine, primer.id or 0) is None
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_primer_db.py -q`
Expected: FAIL with `ModuleNotFoundError`.

- [ ] **Step 3: Implement `primer_db.py`**

Rules:

- `add_primer` validates a non-empty name and sequence; uppercase the sequence; strip whitespace.
- `list_primers` filters by name or sequence substring (case-insensitive), orders by name.
- `update_primer` uppercases a new sequence and sets `modified_at`.
- `delete_primer` returns `True`/`False`.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `uv run pytest tests/test_primer_db.py -q`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/primut/io/primer_db.py tests/test_primer_db.py
git commit -m "feat(db): add primer library repository"
```

---

### Task 11: Add an end-to-end persistence acceptance test

**Files:**
- Test: `tests/test_persistence_workflow.py`

**Interfaces:**
- Consumes: every repository from Tasks 4–10.
- Produces: no new production code unless the test exposes a gap.

- [ ] **Step 1: Write the failing acceptance test**

Create `tests/test_persistence_workflow.py`:

```python
"""End-to-end persistence for a plan, outcome, salvage, amendment, and note."""

from __future__ import annotations

from sqlalchemy.engine import Engine

from primut.io import note_io, plan_io, plasmid_io, variant_io


def test_plan_workflow_persists(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET-3FCR", sequence="ATGAAATAG" * 6)
    cds = plasmid_io.add_cds(engine, plasmid.id or 0, name="3FCR", start=0, end=54, is_target=True)
    base = variant_io.add_variant(engine, "WT", "", plasmid_id=plasmid.id, status="verified")
    target = variant_io.add_variant(engine, "V3", "N123G,L58A,K2N", plasmid_id=plasmid.id)
    salvage = variant_io.add_variant(engine, "V3s", "N123G,K2N", plasmid_id=plasmid.id, status="salvage")

    plan = plan_io.create_plan(engine, name="round 1", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    plan_io.add_target(engine, plan.id or 0, target.id or 0)
    version1 = plan_io.get_version(engine, plan.id or 0, 1)
    step = plan_io.add_step(
        engine,
        version1.id or 0,
        round_number=3,
        parent_variant_id=base.id,
        child_variant_id=target.id or 0,
        mutations_added="N123G,L58A,K2N",
    )
    outcome = plan_io.record_outcome(
        engine,
        step.id or 0,
        outcome="partial",
        observed_mutations="N123G,K2N",
        sequence_verified=True,
        clone_label="clone-5",
    )
    assert outcome.outcome == "partial"
    assert plan_io.get_step(engine, step.id or 0).status == "partial"  # type: ignore[union-attr]

    version2 = plan_io.create_version(engine, plan.id or 0, reason="amend", note="L58A failed")
    plan_io.create_amendment(
        engine,
        plan_id=plan.id or 0,
        base_version_id=version1.id or 0,
        new_version_id=version2.id or 0,
        failed_step_id=step.id,
        restart_variant_id=salvage.id,
        retained_mutations="N123G,K2N",
        abandoned_mutations="L58A",
        reason="L58A not present",
    )
    plan_io.add_step(
        engine,
        version2.id or 0,
        round_number=1,
        parent_variant_id=salvage.id,
        child_variant_id=target.id or 0,
        mutations_added="L58A",
    )
    note = note_io.add_note(
        engine,
        subject_type="variant",
        subject_id=str(salvage.id),
        body="Clone 5; N123G and K2N confirmed.",
        tags="sequencing",
    )

    loaded = plan_io.get_plan(engine, plan.id or 0)
    assert loaded is not None and loaded.current_version == 2
    assert len(plan_io.list_targets(engine, plan.id or 0)) == 1
    assert len(plan_io.list_amendments(engine, plan.id or 0)) == 1
    assert [n.id for n in note_io.list_notes(engine, "variant", str(salvage.id))] == [note.id]
    assert plan_io.list_steps(engine, version2.id or 0)[0].mutations_added == "L58A"
```

- [ ] **Step 2: Run the acceptance test**

Run: `uv run pytest tests/test_persistence_workflow.py -q`
Expected: PASS if Tasks 4–10 are correct. If it fails, fix the repository that owns the failed assertion; do not weaken the test.

- [ ] **Step 3: Commit**

```bash
git add tests/test_persistence_workflow.py
git commit -m "test(db): cover persistence workflow end to end"
```

---

### Task 12: Run the full quality gate

**Files:** none (fix any files the gate flags).

- [ ] **Step 1: Run ruff**

Run: `uv run ruff check --fix .`
Expected: no remaining errors.

- [ ] **Step 2: Run the formatter**

Run: `uv run ruff format .`
Expected: files formatted.

- [ ] **Step 3: Run zuban**

Run: `uv run zuban check src/primut tests`
Expected: no errors. Fix `# type: ignore` comments only where SQLModel's generated types genuinely require them.

- [ ] **Step 4: Run the full test suite**

Run: `uv run pytest -q`
Expected: all tests pass. If GUI tests fail because the environment lacks `libGL.so.1`, run the non-GUI suite and report the GUI limitation separately:

```bash
uv run pytest -q --ignore=tests/test_dialogs.py --ignore=tests/test_gui_app.py \
  --ignore=tests/test_selection_page.py --ignore=tests/test_gui_smoke.py \
  --ignore=tests/test_theme.py
```

- [ ] **Step 5: Commit any fixes**

```bash
git add -A
git commit -m "chore(db): satisfy persistence quality gates"
```

---

## Self-review notes (completed)

- **Spec coverage for Phase 0:** §4.5 plasmid storage/revisions (Task 4), §7.2 plan graph tables (Tasks 1/6/7), §7.7 versions/staleness inputs (Tasks 6/8), §8.4 amendments/salvage persistence (Tasks 5/8/11), §10 schema/migrations/notes (Tasks 1–10). GUI, editor, planner, and export are explicitly out of scope for this plan.
- **Type consistency:** `subject_id` is `str` everywhere; `current_version` is an `int` version number; `PlanStep`/`PlanVersion` are ORM rows; planning dataclasses arrive in Plan 4.
- **Review focus tests:** missing `wt_label` (Task 3), referenced deletion (Tasks 4/5), migration idempotency (Task 3), note UUID (Task 1/9), transaction rollback (Task 6).
- **Transitional compatibility:** `WildtypeSequence` and `Variant.wt_label` remain; `databank_io` delegates; existing tests remain unchanged because `Variant.plasmid_id` is nullable in Phase 0, while `variant_io` always sets it for new variants.
