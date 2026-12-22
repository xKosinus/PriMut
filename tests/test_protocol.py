"""Tests for the plan protocol model, HTML, and PDF exporters."""

from __future__ import annotations

import pytest

from primut.planning.model import ProtocolMode
from primut.protocol_html import render_html
from primut.protocol_model import Protocol, ProtocolRound, ProtocolStep, ProtocolVariant, from_dict
from primut.protocol_pdf import render_pdf


def _sample_protocol(mode: str = "standard") -> Protocol:
    return Protocol(
        plan_id=1,
        plan_version=2,
        title="Test Protocol",
        status="active",
        base_plasmid_name="pET",
        target_cds_name="gfp",
        variant_prefix="P-",
        final_variants=[ProtocolVariant("P-V1", ["K2N", "M4G"], status="planned", source="planned")],
        all_variants=[ProtocolVariant("P-V1", ["K2N", "M4G"], status="planned", source="planned")],
        rounds=[
            ProtocolRound(
                1,
                [ProtocolStep(1, "WT", "P-V1", ["K2N", "M4G"], status="planned", warnings=["manual"])],
            )
        ],
        mode=mode,
    )


class TestModel:
    def test_reaction_count(self) -> None:
        assert _sample_protocol().reaction_count == 1

    def test_is_empty(self) -> None:
        assert not _sample_protocol().is_empty
        assert Protocol(plan_id=1, plan_version=1, title="t").is_empty

    def test_round_summary(self) -> None:
        assert _sample_protocol().round_summary() == {1: 1}

    def test_variant_methods(self) -> None:
        variant = ProtocolVariant("v1", ["N123G", "A1B"])
        assert variant.sorted_mutations() == ["A1B", "N123G"]
        assert "A1B" in variant.mutations_str()

    def test_to_dict_roundtrip(self) -> None:
        protocol = _sample_protocol()
        restored = from_dict(protocol.to_dict())
        assert restored == protocol

    def test_to_json(self) -> None:
        import json

        data = json.loads(_sample_protocol().to_json())
        assert data["plan_id"] == 1 and data["plan_version"] == 2


class TestHtml:
    def test_contains_title_and_steps(self) -> None:
        html = render_html(_sample_protocol())
        assert "Test Protocol" in html
        assert "P-V1" in html
        assert "K2N" in html
        assert "step(s)" in html
        assert "Status" in html

    def test_colony_mode_note(self) -> None:
        html = render_html(_sample_protocol(mode=ProtocolMode.COLONY_BASED.value))
        assert "Colony-based protocol" in html

    def test_empty_protocol_message(self) -> None:
        html = render_html(Protocol(plan_id=1, plan_version=1, title="Empty"))
        assert "No steps were planned" in html


class TestPdf:
    def test_pdf_bytes(self) -> None:
        pdf = render_pdf(_sample_protocol())
        assert pdf.startswith(b"%PDF")
        assert b"Test Protocol" in pdf

    def test_empty_protocol_pdf(self) -> None:
        pdf = render_pdf(Protocol(plan_id=1, plan_version=1, title="Empty"))
        assert pdf.startswith(b"%PDF")


@pytest.mark.parametrize("title", ["A", "Longer Title"])
def test_title_renders(title: str) -> None:
    html = render_html(Protocol(plan_id=1, plan_version=1, title=title))
    assert title in html
