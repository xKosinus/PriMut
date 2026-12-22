"""
Headless CLI commands for plans and the plasmid editor.

Subcommands (after ``primut --cli``):
- ``plan create --plasmid <gb> --variants <csv> --out <plan.json> [--db <path>] [--name <name>]``
- ``plan amend --plan-id <id> --restart <label|key> --observed <muts> --out <plan.json> [--db <path>]``
- ``plan export --plan-id <id> --out <dir> [--format html ...] [--db <path>]``
- ``editor check <path>``
- ``version``

Every command returns 0 on success and 1 on a handled error (message on stderr).
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Any

import primut

__all__ = [
    "cmd_editor_check",
    "cmd_plan_amend",
    "cmd_plan_create",
    "cmd_plan_export",
    "cmd_version",
]


def _engine(db_path: str | None) -> Any:
    """Return a database engine for ``db_path`` (or the default database)."""
    from primut.io.db import get_engine

    return get_engine(Path(db_path)) if db_path else get_engine()


def _fail(message: str) -> int:
    """Print an error to stderr and return 1."""
    print(f"error: {message}", file=sys.stderr)
    return 1


def cmd_version(_args: argparse.Namespace) -> int:
    """Print the PriMut version."""
    print(primut.__version__)
    return 0


def cmd_editor_check(args: argparse.Namespace) -> int:
    """Load a GenBank file with the editor package and report its summary."""
    from primut_plasmid_editor.io.genbank import read_genbank

    path = Path(args.path)
    if not path.exists():
        return _fail(f"file not found: {path}")
    try:
        document = read_genbank(path)
    except Exception as error:
        return _fail(f"could not read {path}: {error}")
    print(
        f"{document.name}: {len(document.sequence)} bp ({document.topology}), {len(document.annotations)} annotation(s)"
    )
    return 0


def _read_variants_csv(path: Path) -> list[tuple[str, list[str], str]]:
    """Parse a variants CSV (``label,mutations[,notes]``, header optional)."""
    from primut.core.mutation import parse_mutation

    text = path.read_text(encoding="utf-8")
    rows = list(csv.reader(text.splitlines()))
    if not rows:
        msg = "variants file is empty"
        raise ValueError(msg)
    start = 0
    first = [c.strip().lower() for c in rows[0]]
    if first and first[0] in ("label", "name", "variant") and len(first) >= 2:
        start = 1
    result: list[tuple[str, list[str], str]] = []
    for row in rows[start:]:
        if not row or not any(cell.strip() for cell in row):
            continue
        label = row[0].strip() if len(row) >= 2 else ""
        mutations_cell = row[1] if len(row) >= 2 else row[0]
        notes = row[2].strip() if len(row) >= 3 else ""
        tokens = [t.strip() for t in mutations_cell.replace(" ", ",").split(",") if t.strip()]
        if not tokens:
            msg = f"variant row has no mutations: {row!r}"
            raise ValueError(msg)
        for token in tokens:
            parse_mutation(token)  # validate format early
        result.append((label, tokens, notes))
    if not result:
        msg = "variants file has no variant rows"
        raise ValueError(msg)
    return result


def cmd_plan_create(args: argparse.Namespace) -> int:
    """Create a planned draft from a GenBank plasmid and a variants CSV."""
    import json

    from primut_plasmid_editor.io.genbank import read_genbank

    from primut.io import plan_io
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, PrimerSettings, TargetVariant
    from primut.planning.mutations import validate_targets
    from primut.planning.planner import plan
    from primut.protocol_model import ProtocolMode

    try:
        gb_path = Path(args.plasmid)
        if not gb_path.exists():
            return _fail(f"file not found: {gb_path}")
        document = read_genbank(gb_path)
        cds_annotation = next((a for a in document.annotations if a.kind == "cds"), None)
        if cds_annotation is None:
            return _fail(f"no CDS annotation in {gb_path}")
        cds_start = cds_annotation.segments[0].start
        cds_end = cds_annotation.segments[-1].end
        variants = _read_variants_csv(Path(args.variants))
    except (OSError, ValueError) as error:
        return _fail(str(error))
    plasmid = PlasmidRef(
        key="",
        name=document.name,
        sequence=document.sequence,
        topology=document.topology,
        plasmid_id=None,
        sequence_hash=sequence_hash(document.sequence),
    )
    cds = CDSRef(name=cds_annotation.name, start=cds_start, end=cds_end, strand=cds_annotation.strand, cds_id=None)
    raw_targets = [TargetVariant(label=label, mutations=tuple(muts), note=note) for label, muts, note in variants]
    prefix = (args.prefix or "").strip()
    try:
        validated, _mutations, _warnings = validate_targets(raw_targets, plasmid, cds)
        graph = plan(
            PlannerInput(
                base_plasmid=plasmid,
                target_cds=cds,
                targets=tuple(validated),
                label_prefix=prefix,
            )
        )
    except ValueError as error:
        return _fail(str(error))
    engine = _engine(args.db)
    settings = {
        "max_primer_groups_per_step": 1,
        "mode": ProtocolMode.STANDARD.value,
        "label_prefix": prefix,
        "primer_settings": PrimerSettings().to_dict(),
        "excluded_reuse": [],
    }
    plan_row = plan_io.create_planned_draft(
        engine,
        name=args.name or f"{document.name} plan",
        plasmid_name=document.name,
        sequence=document.sequence,
        topology=document.topology,
        cds_name=cds.name,
        cds_start=cds_start,
        cds_end=cds_end,
        graph=graph,
        settings_json=json.dumps(settings),
    )
    from primut.plan_export import build_protocol

    protocol = build_protocol(engine, plan_row.id or 0)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(protocol.to_json(), encoding="utf-8")
    print(f"Created plan {plan_row.id} ({len(graph.steps)} step(s)) → {out_path}")
    return 0


def cmd_plan_amend(args: argparse.Namespace) -> int:
    """Amend a plan from a named restart candidate (records partial/failed state first if needed)."""
    import json

    from primut.io import plan_io, plasmid_io, variant_io
    from primut.planning.amend import AmendInput, amend
    from primut.planning.model import CDSRef, PlasmidRef, PrimerSettings, TargetVariant, VariantRef
    from primut.protocol_model import ProtocolMode

    engine = _engine(args.db)
    plan_row = plan_io.get_plan(engine, args.plan_id)
    if plan_row is None:
        return _fail(f"plan {args.plan_id} not found")
    version = plan_io.get_version(engine, plan_row.id or 0, plan_row.current_version or 1)
    if version is None or version.id is None:
        return _fail(f"plan {plan_row.id} has no version {plan_row.current_version}")
    if plan_row.status == "draft":
        return _fail("draft plans cannot be amended; activate the plan first")
    steps = plan_io.current_version_steps(engine, plan_row.id or 0)
    outcomes = plan_io.list_step_outcomes(engine, version.id)
    failed_step = next((s for s in steps if s.status in ("failed", "partial")), None)
    if failed_step is None:
        latest_partial = next(
            (
                s
                for s in steps
                if outcomes.get(s.id or 0) is not None and outcomes[s.id or 0].outcome in ("failed", "partial")
            ),
            None,
        )
        failed_step = latest_partial
    if failed_step is None or failed_step.id is None:
        return _fail("no failed or partial step on the current version")
    candidates = plan_io.restart_candidates(engine, plan_row.id or 0, failed_step.id)
    wanted = args.restart.strip()
    candidate = next(
        (c for c in candidates if c.label == wanted or c.key == wanted or c.label.lower() == wanted.lower()), None
    )
    if candidate is None:
        return _fail(f"restart candidate {args.restart!r} not found")
    graph = plan_io.load_plan_graph(engine, plan_row.id or 0)
    child_variant = variant_io.get_variant_by_id(engine, failed_step.child_variant_id)
    if child_variant is None:
        return _fail(f"failed step {failed_step.id} has no child variant")
    child_mutations = tuple(m.strip() for m in child_variant.mutations.split(",") if m.strip())
    from primut.core.mutation import variant_key

    failed_child_key = variant_key(list(child_mutations))
    parent_variant = (
        variant_io.get_variant_by_id(engine, failed_step.parent_variant_id)
        if failed_step.parent_variant_id is not None
        else None
    )
    parent_key: str | None = None
    if parent_variant is not None:
        parent_muts = tuple(m.strip() for m in parent_variant.mutations.split(",") if m.strip())
        parent_key = variant_key(list(parent_muts))
    descendants: tuple[str, ...] = ()
    if graph is not None:
        descendants = tuple(sorted(_descendants(graph, failed_child_key)))
    plasmid_row = plasmid_io.get_plasmid(engine, plan_row.base_plasmid_id)
    cds_rows = plasmid_io.list_cds(engine, plan_row.base_plasmid_id)
    cds_row = next((r for r in cds_rows if r.id == plan_row.target_cds_id), None)
    if plasmid_row is None or cds_row is None:
        return _fail("plan plasmid or CDS not found")
    plasmid_ref = PlasmidRef(
        key="",
        name=plasmid_row.name,
        sequence=plasmid_row.sequence,
        topology=plasmid_row.topology,
        plasmid_id=plasmid_row.id,
        sequence_hash=plasmid_row.sequence_hash,
    )
    cds_ref = CDSRef(name=cds_row.name, start=cds_row.start, end=cds_row.end, strand=cds_row.strand, cds_id=cds_row.id)
    targets: list[TargetVariant] = []
    for row in plan_io.list_targets(engine, plan_row.id or 0):
        variant = variant_io.get_variant_by_id(engine, row.variant_id)
        if variant is None:
            continue
        muts = tuple(m.strip() for m in variant.mutations.split(",") if m.strip())
        targets.append(TargetVariant(label=variant.label, mutations=muts))
    stored = json.loads(plan_row.settings_json or "{}")
    settings = PrimerSettings.from_dict(stored.get("primer_settings", {}))
    mode_value = stored.get("mode", "standard")
    try:
        mode = ProtocolMode(mode_value)
    except ValueError:
        mode = ProtocolMode.STANDARD
    available = tuple(
        plan_io.list_available_constructs(
            engine, base_plasmid_id=plan_row.base_plasmid_id, cds_id=plan_row.target_cds_id
        )
    )
    restart_ref = VariantRef(
        key=candidate.key,
        label=candidate.label,
        mutations=candidate.mutations,
        status=candidate.status,
        source=candidate.origin,
    )
    amend_input = AmendInput(
        plan_ref=str(plan_row.id),
        plasmid=plasmid_ref,
        cds=cds_ref,
        targets=tuple(targets),
        base_version_id=version.id,
        failed_step_key=failed_child_key,
        failed_step_parent_key=parent_key,
        failed_step_mutations=tuple(m.strip() for m in failed_step.mutations_added.split(",") if m.strip()),
        restart=restart_ref,
        available=available,
        known_descendant_keys=descendants,
        settings=settings,
        max_primer_groups_per_step=int(stored.get("max_primer_groups_per_step", 1)),
        mode=mode,
        label_prefix=str(stored.get("label_prefix", "")),
        excluded_reuse=tuple(str(x) for x in stored.get("excluded_reuse", [])),
        external=candidate.external,
    )
    try:
        result = amend(amend_input)
    except ValueError as error:
        return _fail(str(error))
    salvage_kwargs: dict[str, Any] = {}
    if candidate.from_observed:
        salvage_kwargs = {"salvage_mutations": list(candidate.mutations)}
    try:
        new_version, _amendment = plan_io.apply_amendment(
            engine,
            plan_id=plan_row.id or 0,
            base_version_id=version.id,
            failed_step_id=failed_step.id,
            restart_variant_id=candidate.variant_id,
            result=result,
            reason=args.reason or "amended via CLI",
            **salvage_kwargs,
        )
    except ValueError as error:
        return _fail(str(error))
    from primut.plan_export import build_protocol

    protocol = build_protocol(engine, plan_row.id or 0)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(protocol.to_json(), encoding="utf-8")
    print(f"Amended plan {plan_row.id} to v{new_version.version} → {out_path}")
    return 0


def cmd_plan_export(args: argparse.Namespace) -> int:
    """Export the plan's protocol in the requested formats."""
    from primut.export import export_all

    formats = tuple(args.format) if args.format else ("html", "pdf", "json", "csv", "svg")
    try:
        results = export_all(_engine(args.db), args.plan_id, args.out, formats=formats)
    except (OSError, ValueError) as error:
        return _fail(str(error))
    for result in results:
        print(result.path)
    return 0


def _descendants(graph: Any, child_key: str) -> set[str]:
    """Return the descendant keys produced below ``child_key`` (excluding it)."""
    result: set[str] = set()
    frontier = {child_key}
    while frontier:
        next_frontier: set[str] = set()
        for step in graph.steps:
            if step.parent_key in frontier and step.child_key not in result and step.child_key != child_key:
                result.add(step.child_key)
                next_frontier.add(step.child_key)
        frontier = next_frontier
    return result
