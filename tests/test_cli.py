"""Tests for the headless CLI: version, editor check, plan create/amend/export."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from primut.main import build_parser, main

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _write_gb(path: Path) -> Path:
    record = SeqRecord(
        Seq(PLASMID_SEQ),
        id="pET",
        name="pET",
        description="test",
        features=[SeqFeature(FeatureLocation(30, 57), type="CDS", qualifiers={"label": "gfp"})],
        annotations={"molecule_type": "DNA", "topology": "linear"},
    )
    SeqIO.write(record, str(path), "genbank")
    return path


def _create_planned(engine):
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 57, 1, 2),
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
        cds_end=57,
        graph=graph,
    )
    plan_io.update_plan_status(engine, plan_row.id, "active")
    return plan_row


class TestParser:
    def test_build_parser(self) -> None:
        parser = build_parser()
        assert parser is not None

    def test_no_cli_command_returns_1(self) -> None:
        assert main(["--cli"]) == 1

    @pytest.mark.parametrize("legacy", ["primer", "protocol", "export"])
    def test_legacy_commands_rejected(self, legacy: str) -> None:
        with pytest.raises(SystemExit) as info:
            main(["--cli", legacy])
        assert info.value.code == 2


class TestVersionAndEditor:
    def test_version(self, capsys: object) -> None:
        assert main(["--cli", "version"]) == 0
        out = capsys.readouterr().out
        assert out.strip()

    def test_editor_check_ok_and_bad(self, tmp_path: Path, capsys: object) -> None:
        gb = _write_gb(tmp_path / "p.gb")
        assert main(["--cli", "editor", "check", str(gb)]) == 0
        out = capsys.readouterr().out
        assert "pET" in out
        assert main(["--cli", "editor", "check", str(tmp_path / "missing.gb")]) == 1
        assert capsys.readouterr().err


class TestPlanCommands:
    def test_plan_export(self, tmp_path: Path, capsys: object) -> None:
        from primut.io.db import get_engine

        db = tmp_path / "p.db"
        engine = get_engine(db)
        plan_row = _create_planned(engine)
        out = tmp_path / "out"
        code = main(["--cli", "plan", "export", "--plan-id", str(plan_row.id), "--out", str(out), "--db", str(db)])
        assert code == 0
        assert (out / "draft.html").exists() and (out / "draft.json").exists()
        assert "draft.html" in capsys.readouterr().out

    def test_plan_export_unknown_plan(self, tmp_path: Path, capsys: object) -> None:
        db = tmp_path / "p.db"
        from primut.io.db import get_engine

        get_engine(db)
        code = main(["--cli", "plan", "export", "--plan-id", "999", "--out", str(tmp_path / "o"), "--db", str(db)])
        assert code == 1
        assert "not found" in capsys.readouterr().err

    def test_plan_create(self, tmp_path: Path, capsys: object) -> None:
        from primut.io import plan_io
        from primut.io.db import get_engine

        db = tmp_path / "p.db"
        gb = _write_gb(tmp_path / "p.gb")
        variants = tmp_path / "variants.csv"
        variants.write_text('label,mutations\nV1,K2N\nV2,"K2N,M4G"\n', encoding="utf-8")
        out = tmp_path / "plan.json"
        code = main(
            [
                "--cli",
                "plan",
                "create",
                "--plasmid",
                str(gb),
                "--variants",
                str(variants),
                "--out",
                str(out),
                "--db",
                str(db),
            ]
        )
        assert code == 0
        engine = get_engine(db)
        plans = plan_io.list_plans(engine)
        assert len(plans) == 1
        assert out.exists()
        data = json.loads(out.read_text(encoding="utf-8"))
        assert data["plan_id"] == plans[0].id
        _ = capsys

    def test_plan_create_malformed_csv(self, tmp_path: Path, capsys: object) -> None:
        db = tmp_path / "p.db"
        gb = _write_gb(tmp_path / "p.gb")
        variants = tmp_path / "variants.csv"
        variants.write_text("label,mutations\nV1,K2\n", encoding="utf-8")
        out = tmp_path / "plan.json"
        code = main(
            [
                "--cli",
                "plan",
                "create",
                "--plasmid",
                str(gb),
                "--variants",
                str(variants),
                "--out",
                str(out),
                "--db",
                str(db),
            ]
        )
        assert code == 1
        assert not out.exists()
        assert capsys.readouterr().err

    def test_plan_amend(self, tmp_path: Path, capsys: object) -> None:
        from primut.io import plan_io, variant_io
        from primut.io.db import get_engine

        db = tmp_path / "p.db"
        engine = get_engine(db)
        plan_row = _create_planned(engine)
        steps = {}
        for step in plan_io.current_version_steps(engine, plan_row.id):
            child = variant_io.get_variant_by_id(engine, step.child_variant_id)
            assert child is not None
            steps[child.mutations] = step
        plan_io.record_outcome_and_apply(engine, steps["K2N"].id, outcome="achieved", observed_mutations="K2N")
        plan_io.record_outcome_and_apply(
            engine, steps["K2N,M4G"].id, outcome="partial", observed_mutations="K2N", sequence_verified=True
        )
        out = tmp_path / "amended.json"
        code = main(
            [
                "--cli",
                "plan",
                "amend",
                "--plan-id",
                str(plan_row.id),
                "--restart",
                "salvage-from-step-" + str(steps["K2N,M4G"].id),
                "--observed",
                "K2N",
                "--out",
                str(out),
                "--db",
                str(db),
            ]
        )
        assert code == 0
        refreshed = plan_io.get_plan(engine, plan_row.id)
        assert refreshed is not None and refreshed.current_version == 2
        assert out.exists() and json.loads(out.read_text(encoding="utf-8"))["plan_version"] == 2
        _ = capsys

    def test_plan_amend_without_failed_step(self, tmp_path: Path, capsys: object) -> None:
        from primut.io.db import get_engine

        db = tmp_path / "p.db"
        engine = get_engine(db)
        plan_row = _create_planned(engine)
        out = tmp_path / "amended.json"
        code = main(
            [
                "--cli",
                "plan",
                "amend",
                "--plan-id",
                str(plan_row.id),
                "--restart",
                "WT",
                "--observed",
                "K2N",
                "--out",
                str(out),
                "--db",
                str(db),
            ]
        )
        assert code == 1
        assert "failed or partial" in capsys.readouterr().err
        assert not out.exists()


def test_plan_create_stores_settings_and_prefix(tmp_path: Path) -> None:
    from primut.io import plan_io
    from primut.io.db import get_engine

    db = tmp_path / "p.db"
    gb = _write_gb(tmp_path / "p.gb")
    variants = tmp_path / "variants.csv"
    variants.write_text('label,mutations\nV1,K2N\nV2,"K2N,M4G"\n', encoding="utf-8")
    out = tmp_path / "plan.json"
    code = main(
        [
            "--cli",
            "plan",
            "create",
            "--plasmid",
            str(gb),
            "--variants",
            str(variants),
            "--out",
            str(out),
            "--db",
            str(db),
        ]
    )
    assert code == 0
    engine = get_engine(db)
    plan_row = plan_io.list_plans(engine)[0]
    stored = json.loads(plan_row.settings_json or "{}")
    assert stored.get("mode") == "standard"
    assert stored.get("max_primer_groups_per_step") == 1
    assert "primer_settings" in stored
    assert stored.get("label_prefix", "") == ""

    db2 = tmp_path / "p2.db"
    out2 = tmp_path / "plan2.json"
    code = main(
        [
            "--cli",
            "plan",
            "create",
            "--plasmid",
            str(gb),
            "--variants",
            str(variants),
            "--out",
            str(out2),
            "--db",
            str(db2),
            "--prefix",
            "P-",
        ]
    )
    assert code == 0
    data = json.loads(out2.read_text(encoding="utf-8"))
    step_labels = {s["new_variant"] for rnd in data["rounds"] for s in rnd["steps"]}
    assert all(label.startswith("P-") for label in step_labels), step_labels
