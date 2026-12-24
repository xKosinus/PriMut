"""Variants built in other projects are recognised, reused and reported."""

from __future__ import annotations

from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io import plan_io, plasmid_io, variant_io
from primut.io.db import get_session
from primut.io.models import Plasmid
from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, TargetVariant
from primut.planning.planner import plan

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
SEQ = FLANK + CDS + FLANK
CDS_END = 30 + len(CDS)


def _digest() -> str:
    return plasmid_io.sequence_hash(SEQ)


def _graph(targets, available=()):
    inp = PlannerInput(
        base_plasmid=PlasmidRef("p", "pET", SEQ, "linear", 1, _digest()),
        target_cds=CDSRef("gfp", 30, CDS_END, 1, 2),
        targets=tuple(TargetVariant("", t) for t in targets),
        available_constructs=tuple(available),
    )
    return plan(inp)


def _create(engine: Engine, name: str, graph, sequence: str = SEQ):
    return plan_io.create_planned_draft(
        engine,
        name=name,
        plasmid_name="pET",
        sequence=sequence,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=CDS_END,
        graph=graph,
    )


def _available(engine: Engine, exclude: int | None = None):
    return plan_io.list_available_constructs_for_sequence(
        engine, sequence_digest=_digest(), cds_start=30, cds_end=CDS_END, exclude_plan_id=exclude
    )


def test_second_plan_shares_plasmid_and_cds_rows(engine: Engine) -> None:
    first = _create(engine, "Project A", _graph([("K2N",)]))
    second = _create(engine, "Project B", _graph([("M4G",)]))
    assert first.base_plasmid_id == second.base_plasmid_id
    assert first.target_cds_id == second.target_cds_id
    with get_session(engine) as session:
        assert len(session.exec(select(Plasmid)).all()) == 1


def test_achieved_variant_of_other_project_is_available_with_project_name(engine: Engine) -> None:
    first = _create(engine, "Project A", _graph([("K2N",), ("K2N", "M4G")]))
    assert _available(engine) == []  # nothing achieved yet
    variant_io.update_variant(engine, "K2N", status="achieved")
    found = {c.variant.label: c for c in _available(engine)}
    assert set(found) == {"K2N"}
    assert found["K2N"].projects == ("Project A",)
    # The plan's own variants do not count as "another project".
    assert _available(engine, exclude=first.id)[0].projects == ()


def test_variant_on_different_plasmid_is_not_available(engine: Engine) -> None:
    _create(engine, "Project A", _graph([("K2N",)]))
    variant_io.update_variant(engine, "K2N", status="achieved")
    other = plasmid_io.sequence_hash(SEQ.replace("AGCT", "TGCA", 1))
    assert (
        plan_io.list_available_constructs_for_sequence(engine, sequence_digest=other, cds_start=30, cds_end=CDS_END)
        == []
    )


def test_reuse_skips_step_and_reports_project_in_graph_html_and_svg(engine: Engine) -> None:
    from primut.gui.theme import ColorScheme, get_palette
    from primut.plan_export import build_protocol
    from primut.planning.graph_svg import graph_svg
    from primut.protocol_html import render_html

    _create(engine, "Project A", _graph([("K2N",)]))
    variant_io.update_variant(engine, "K2N", status="achieved")

    graph = _graph([("K2N", "M4G")], available=_available(engine))
    assert [step.parent_key for step in graph.steps] == ["K2N"]  # only the M4G step is built
    assert graph.reuse[0].projects == ("Project A",)

    second = _create(engine, "Project B", graph)
    loaded = plan_io.load_plan_graph(engine, second.id)
    assert loaded is not None
    assert loaded.reuse[0].projects == ("Project A",)

    svg = graph_svg(loaded, get_palette(ColorScheme.LIGHT))
    assert "existing" in svg
    assert "Project A" in svg

    html = render_html(build_protocol(engine, second.id))
    assert "already exists" in html
    assert "Project A" in html


def _two_projects(engine: Engine):
    first = _create(engine, "Project A", _graph([("K2N",)]))
    variant_io.update_variant(engine, "K2N", status="achieved")
    second = _create(engine, "Project B", _graph([("K2N",), ("K2N", "M4G")], available=_available(engine)))
    return first, second


def test_existing_variant_notes_name_the_other_project(engine: Engine) -> None:
    first, second = _two_projects(engine)
    k2n = variant_io.get_variant(engine, "K2N")
    assert k2n is not None
    assert plan_io.existing_variant_notes(engine, second.id) == {k2n.id: "existing, project: Project A"}
    # The project that built it does not call its own variant "existing".
    assert plan_io.existing_variant_notes(engine, first.id) == {}


def test_variants_tab_notes_mention_existing_project(app_instance, qapp) -> None:
    _first, second = _two_projects(app_instance.engine)
    app_instance.open_plan(second.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Variants")
    notes = {page._variants_table.item(r, 0).text(): page._variants_table.item(r, 5).text() for r in range(2)}
    assert notes["K2N"] == "existing, project: Project A"
    assert "existing" not in notes["K2N,M4G"]


def _all_exist(engine: Engine):
    first = _create(engine, "Project A", _graph([("K2N",)]))
    variant_io.update_variant(engine, "K2N", status="achieved")
    second = _create(engine, "Project B", _graph([("K2N",)], available=_available(engine)))
    return first, second


def test_plan_without_steps_lists_existing_variant_once_with_project(engine: Engine) -> None:
    from primut.plan_export import build_protocol
    from primut.protocol_html import render_html

    _first, second = _all_exist(engine)
    protocol = build_protocol(engine, second.id)
    assert protocol.is_empty
    assert protocol.existing_projects == {"K2N": "Project A"}
    html = render_html(protocol)
    assert "No steps were planned" not in html
    assert "already exist" in html
    assert "Project A" in html
    assert html.count("already exists &middot; Project A") == 1  # listed exactly once, with its project


def test_plan_without_steps_pdf_lists_existing_variant(engine: Engine) -> None:
    from primut.plan_export import build_protocol
    from primut.protocol_pdf import _build_lines

    _first, second = _all_exist(engine)
    text = "\n".join(item.text for item in _build_lines(build_protocol(engine, second.id)))
    assert "No steps were planned" not in text
    assert "K2N" in text and "already exists, project: Project A" in text


def test_graph_highlights_existing_target_without_steps(engine: Engine) -> None:
    from primut.gui.theme import ColorScheme, get_palette
    from primut.planning.graph_svg import graph_svg

    _first, second = _all_exist(engine)
    loaded = plan_io.load_plan_graph(engine, second.id)
    assert loaded is not None and loaded.reuse[0].projects == ("Project A",)
    assert "existing · Project A" in graph_svg(loaded, get_palette(ColorScheme.LIGHT))
