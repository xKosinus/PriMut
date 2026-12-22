"""Tests for the plan-protocol model: strict plan keys, round-trip, legacy removal."""

from __future__ import annotations

import pytest

from primut.protocol_model import (
    AmendmentInfo,
    NoteInfo,
    OutcomeInfo,
    PrimerInfo,
    Protocol,
    ProtocolRound,
    ProtocolStep,
    ProtocolVariant,
    ReuseInfo,
    from_dict,
)


def _populated() -> Protocol:
    return Protocol(
        plan_id=3,
        plan_version=2,
        title="Plan X",
        status="active",
        base_plasmid_name="pET",
        target_cds_name="gfp",
        parent_plan_name="Parent",
        variant_prefix="P-",
        final_variants=[
            ProtocolVariant("P-V1", ["K2N"], status="achieved", verification="sequenced", source="planned")
        ],
        all_variants=[ProtocolVariant("K1", ["K2N"], status="achieved", source="reuse")],
        rounds=[
            ProtocolRound(
                2,
                [
                    ProtocolStep(
                        2,
                        "K1",
                        "P-V1",
                        ["K2N"],
                        status="achieved",
                        outcome="achieved",
                        clone_label="c1",
                        notes=["n1"],
                        warnings=["w1"],
                        primers=[
                            PrimerInfo(
                                round_number=2,
                                parent="K1",
                                child="P-V1",
                                mutations=["K2N"],
                                forward="ATGC",
                                reverse="GCAT",
                                forward_tm=60.0,
                                reverse_tm=61.0,
                                forward_gc=50.0,
                                reverse_gc=50.0,
                                warnings=["p"],
                            )
                        ],
                    )
                ],
            )
        ],
        amendments=[
            AmendmentInfo(version=2, base_version=1, restart_label="K1", retained="K2N", abandoned="M4G", reason="r")
        ],
        notes=[NoteInfo(subject="plan", subject_id="3", body="note", author="tess", tags="a")],
        outcomes=[OutcomeInfo(step_label="P-V1", outcome="achieved", observed="K2N", clone_label="c1", verified=True)],
        reuse=[ReuseInfo(construct="K1", source="databank", reused_by=["P-V1"], reactions_saved=1)],
        warnings=["graph warning"],
        label_prefix="P-",
        generated_at="2026-12-22T00:00:00",
        mode="standard",
    )


def test_to_dict_has_plan_keys() -> None:
    data = Protocol(plan_id=1, plan_version=2, title="P").to_dict()
    for key in ("plan_id", "plan_version", "amendments", "notes", "outcomes", "reuse", "warnings", "parent_plan_name"):
        assert key in data
    assert data["plan_id"] == 1 and data["plan_version"] == 2


def test_round_trip_populated() -> None:
    protocol = _populated()
    assert from_dict(protocol.to_dict()) == protocol


def test_from_dict_requires_plan_keys() -> None:
    with pytest.raises((KeyError, ValueError)):
        from_dict({"title": "x"})


def test_protocol_mode_lives_in_planning_model() -> None:
    from primut import protocol_model
    from primut.planning import model as planning_model

    assert protocol_model.ProtocolMode is planning_model.ProtocolMode
    assert planning_model.ProtocolMode.STANDARD.value == "standard"


def test_build_order_module_removed() -> None:
    with pytest.raises(ModuleNotFoundError):
        import primut.core.build_order  # noqa: F401
