"""Tests for the protocol model and exporters."""

from __future__ import annotations

from pathlib import Path

import pytest

from primut.protocol import export_protocol
from primut.protocol_html import render_html
from primut.protocol_model import (
    ExistingVariant,
    Protocol,
    ProtocolRound,
    ProtocolStep,
    Variant,
    format_timestamp,
    from_dict,
)
from primut.protocol_pdf import render_pdf


def _sample_protocol(mode: str = "standard") -> Protocol:
    return Protocol(
        title="Test Protocol",
        variant_prefix="3FCR-4M",
        existing_variants=[ExistingVariant("N123G", "3FCR-4M-001")],
        final_variants=[Variant("3FCR-4M-002", ["N123G", "L58A"])],
        rounds=[ProtocolRound(2, [ProtocolStep("3FCR-4M-002", "wildtype", ["N123G", "L58A"])])],
        all_variants=[Variant("3FCR-4M-002", ["N123G", "L58A"])],
        mode=mode,
    )


class TestModel:
    def test_reaction_count(self) -> None:
        assert _sample_protocol().reaction_count == 1

    def test_is_empty(self) -> None:
        assert not _sample_protocol().is_empty
        assert Protocol().is_empty

    def test_round_summary(self) -> None:
        assert _sample_protocol().round_summary() == {2: 1}

    def test_variant_methods(self) -> None:
        variant = Variant("v1", ["N123G", "A1B"])
        assert variant.sorted_mutations() == ["A1B", "N123G"]
        assert "A1B" in variant.mutations_str()

    def test_to_dict_roundtrip(self) -> None:
        protocol = _sample_protocol()
        data = protocol.to_dict()
        restored = from_dict(data)
        assert restored.reaction_count == protocol.reaction_count
        assert restored.mode == protocol.mode
        assert len(restored.final_variants) == len(protocol.final_variants)

    def test_to_json(self) -> None:
        import json

        data = json.loads(_sample_protocol().to_json())
        assert data["title"] == "Test Protocol"

    def test_format_timestamp(self) -> None:
        assert format_timestamp(None) == "not recorded"
        assert format_timestamp("2024-01-01T00:00:00") != "not recorded"


class TestHtml:
    def test_contains_title(self) -> None:
        html = render_html(_sample_protocol())
        assert "Test Protocol" in html

    def test_no_external_resources(self) -> None:
        html = render_html(_sample_protocol())
        assert "<script" not in html
        assert "<link" not in html

    def test_escapes_content(self) -> None:
        # The title is always rendered and must be HTML-escaped.
        protocol = Protocol(title="<b>Test</b>", rounds=[ProtocolRound(1, [ProtocolStep("v1", "wt", ["A1B"])])])
        html = render_html(protocol)
        assert "<b>Test</b>" not in html
        assert "&lt;b&gt;Test&lt;/b&gt;" in html

    def test_colony_mode_note(self) -> None:
        html = render_html(_sample_protocol(mode="colony_based"))
        assert "Colony-based" in html

    def test_standard_mode_note(self) -> None:
        html = render_html(_sample_protocol(mode="standard"))
        assert "Standard protocol" in html


class TestPdf:
    def test_valid_pdf_header(self) -> None:
        pdf = render_pdf(_sample_protocol())
        assert pdf.startswith(b"%PDF-1.4")
        assert pdf.rstrip().endswith(b"%%EOF")

    def test_contains_content(self) -> None:
        pdf = render_pdf(_sample_protocol())
        assert b"Test Protocol" in pdf

    def test_multi_page(self) -> None:
        # Force many pages with many steps.
        steps = [ProtocolStep(f"v{i}", "wt", [f"M{i}"]) for i in range(200)]
        protocol = Protocol(rounds=[ProtocolRound(1, steps)])
        pdf = render_pdf(protocol)
        assert pdf.startswith(b"%PDF-1.4")


class TestExport:
    def test_export_all(self, tmp_path: Path) -> None:
        result = export_protocol(_sample_protocol(), tmp_path)
        assert result.html_path.exists()
        assert result.pdf_path is not None and result.pdf_path.exists()
        assert result.json_path is not None and result.json_path.exists()

    def test_export_html_only(self, tmp_path: Path) -> None:
        result = export_protocol(_sample_protocol(), tmp_path, html=True, pdf=False, json=False)
        assert result.html_path.exists()
        assert result.pdf_path is None
        assert result.json_path is None

    def test_no_formats_raises(self, tmp_path: Path) -> None:
        with pytest.raises(ValueError):
            export_protocol(_sample_protocol(), tmp_path, html=False, pdf=False, json=False)

    def test_creates_directory(self, tmp_path: Path) -> None:
        target = tmp_path / "nested" / "dir"
        export_protocol(_sample_protocol(), target)
        assert target.exists()
