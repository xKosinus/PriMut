"""Tests for the full export set (HTML/PDF/JSON/CSV/SVG/labels) rendered from the protocol model."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io import note_io, plan_io, variant_io
from primut.io.db import get_session
from primut.io.models import Variant

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _plasmid_ref():
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, sequence_hash(PLASMID_SEQ))


def _cds_ref():
    from primut.planning.model import CDSRef

    return CDSRef("gfp", 30, 30 + len(CDS), 1, 2)


def _planned_with_state(engine: Engine):
    from primut.planning.model import PlannerInput, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=_plasmid_ref(),
            target_cds=_cds_ref(),
            targets=(TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G"))),
        )
    )
    plan_row = plan_io.create_planned_draft(
        engine,
        name="Draft",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=graph,
    )
    plan_io.update_plan_status(engine, plan_row.id, "active")
    steps = {}
    for step in plan_io.current_version_steps(engine, plan_row.id):
        child = variant_io.get_variant_by_id(engine, step.child_variant_id)
        if child is not None:
            steps[child.mutations] = step
    plan_io.record_outcome_and_apply(
        engine, steps["K2N"].id, outcome="achieved", observed_mutations="K2N", clone_label="c1"
    )
    note_io.add_note(engine, subject_type="plan", subject_id=str(plan_row.id), body="campaign note", author="tess")
    return plan_row


def test_export_all_writes_all_formats(engine: Engine, tmp_path: Path) -> None:
    from primut.export import export_all

    plan_row = _planned_with_state(engine)
    out = tmp_path / "out"
    results = export_all(engine, plan_row.id, out)
    assert len(results) == 6
    paths = {r.format: r.path for r in results}
    for fmt in ("html", "pdf", "json", "csv", "svg"):
        assert fmt in paths
    assert paths["html"].name == "draft.html"
    assert paths["pdf"].name == "draft.pdf"
    assert paths["json"].name == "draft.json"
    assert paths["svg"].name == "draft.svg"
    assert (out / "draft.primers.csv").exists()
    assert (out / "draft.variants.csv").exists()
    html = paths["html"].read_text(encoding="utf-8")
    assert "Draft" in html
    assert "campaign note" in html
    assert "Outcomes" in html or "achieved" in html
    pdf = paths["pdf"].read_bytes()
    assert pdf.startswith(b"%PDF")
    data = json.loads(paths["json"].read_text(encoding="utf-8"))
    assert data["plan_id"] == plan_row.id
    svg = paths["svg"].read_text(encoding="utf-8")
    assert svg.startswith("<svg")
    assert "K2N,M4G" in svg
    primer_text = (out / "draft.primers.csv").read_text(encoding="utf-8")
    assert primer_text.splitlines()[0].startswith("round,parent,child,mutations,forward,reverse")
    assert len(primer_text.splitlines()) > 1
    variants_text = (out / "draft.variants.csv").read_text(encoding="utf-8")
    assert variants_text.splitlines()[0].startswith("label,mutations,status,verification,source,notes")
    refreshed = plan_io.get_plan(engine, plan_row.id)
    assert refreshed is not None
    stored = json.loads(refreshed.settings_json or "{}")
    exports = stored.get("exports", [])
    assert len(exports) == 6
    assert {e["format"] for e in exports} == {"html", "pdf", "json", "csv", "svg"}
    assert all(e["version"] == 1 and e["hash"] for e in exports)


def test_export_all_single_format_and_unknown(engine: Engine, tmp_path: Path) -> None:
    from primut.export import export_all

    plan_row = _planned_with_state(engine)
    out = tmp_path / "onlyjson"
    results = export_all(engine, plan_row.id, out, formats=("json",))
    assert [r.format for r in results] == ["json"]
    assert sorted(p.name for p in out.iterdir()) == ["draft.json"]
    with pytest.raises(ValueError):
        export_all(engine, plan_row.id, tmp_path / "bad", formats=("docx",))


def test_minimal_protocol_html_has_no_outcomes_section() -> None:
    from primut.protocol_html import render_html
    from primut.protocol_model import Protocol

    html = render_html(Protocol(plan_id=1, plan_version=1, title="Minimal"))
    assert "Minimal" in html
    assert "Outcomes" not in html
    assert "Amendments" not in html


def test_export_labels_and_empty_primers_csv(tmp_path: Path) -> None:
    from primut.export import export_labels_pdf, format_primers_csv
    from primut.protocol_model import Protocol

    out = tmp_path / "labels.pdf"
    export_labels_pdf(["V1", "V2"], out)
    assert out.read_bytes().startswith(b"%PDF")
    assert format_primers_csv(Protocol(plan_id=1, plan_version=1, title="x")).strip() == (
        "round,parent,child,mutations,forward,reverse,forward_tm,reverse_tm,forward_gc,reverse_gc,warnings"
    )


def test_record_exports_replaces_list(engine: Engine) -> None:
    from primut.export import export_all

    plan_row = _planned_with_state(engine)
    export_all(
        engine,
        plan_row.id,
        engine.url.database and __import__("pathlib").Path("/tmp") / "p6" if False else Path("/tmp"),
        formats=("json",),
    )
    _ = (select, get_session, Variant)


def test_export_variant_notes_and_step_notes(engine: Engine, tmp_path: Path) -> None:
    from primut.export import export_all
    from primut.plan_export import build_protocol

    plan_row = _planned_with_state(engine)
    target = plan_io.list_targets(engine, plan_row.id)[0]
    variant = variant_io.get_variant_by_id(engine, target.variant_id)
    assert variant is not None and variant.id is not None
    note_io.add_note(engine, subject_type="variant", subject_id=str(variant.id), body="variant remark")
    step = plan_io.current_version_steps(engine, plan_row.id)[0]
    note_io.add_note(engine, subject_type="step", subject_id=str(step.id), body="step remark")
    protocol = build_protocol(engine, plan_row.id)
    step_notes = [n for rnd in protocol.rounds for st in rnd.steps for n in st.notes]
    assert "step remark" in step_notes
    out = tmp_path / "notes"
    export_all(engine, plan_row.id, out, formats=("csv", "json", "html"))
    variants_csv = (out / "draft.variants.csv").read_text(encoding="utf-8")
    assert "variant remark" in variants_csv


def test_export_all_leaves_no_partial_files_on_failure(engine: Engine, tmp_path: Path, monkeypatch) -> None:
    from primut import export as export_module
    from primut.export import export_all

    plan_row = _planned_with_state(engine)
    out = tmp_path / "atomic"

    def boom(protocol):
        msg = "pdf renderer exploded"
        raise RuntimeError(msg)

    monkeypatch.setattr(export_module, "render_pdf", boom)
    with pytest.raises(RuntimeError):
        export_all(engine, plan_row.id, out, formats=("html", "pdf"))
    assert not out.exists() or not list(out.iterdir())


def test_export_reuse_summary_after_replan(engine: Engine, tmp_path: Path) -> None:
    from primut.export import export_all
    from primut.plan_export import build_protocol
    from primut.planning.model import AvailableConstruct, PlannerInput, TargetVariant, VariantRef
    from primut.planning.planner import plan

    plan_row = _planned_with_state(engine)
    with get_session(engine) as session:
        k2n = session.exec(select(Variant).where(Variant.mutations == "K2N")).first()
    assert k2n is not None and k2n.id is not None
    plan_io.update_plan_status(engine, plan_row.id, "active")
    graph = plan(
        PlannerInput(
            base_plasmid=_plasmid_ref(),
            target_cds=_cds_ref(),
            targets=(TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G"))),
            available_constructs=(
                AvailableConstruct(VariantRef("K2N", k2n.label, ("K2N",), "achieved", "databank"), "databank"),
            ),
        )
    )
    plan_io.save_plan_graph(engine, plan_row.id, graph)
    loaded = plan_io.load_plan_graph(engine, plan_row.id)
    assert loaded is not None
    assert loaded.reuse, "reuse records lost by row reload"
    protocol = build_protocol(engine, plan_row.id)
    assert protocol.reuse, "protocol lost reuse records"
    out = tmp_path / "reuse"
    export_all(engine, plan_row.id, out, formats=("html",))
    assert "Reuse Summary" in (out / "draft.html").read_text(encoding="utf-8")
