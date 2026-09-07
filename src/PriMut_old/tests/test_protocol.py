"""Tests for the multi-purpose protocol model and exporters.

Covers the protocol data model, the self-contained HTML exporter, the
pure-standard-library PDF writer, and the public :func:`export_protocol`
facade.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from primut.protocol import (
    HTML_FILENAME,
    JSON_FILENAME,
    PDF_FILENAME,
    ExportResult,
    export_protocol,
)
from primut.protocol_html import render_html
from primut.protocol_model import (
    ExistingVariant,
    Protocol,
    ProtocolRound,
    ProtocolStep,
    Variant,
    format_timestamp,
    mutation_position,
    natural_sort_key,
    normalize_mutations,
    variant_key,
)
from primut.protocol_pdf import render_pdf


@pytest.fixture
def sample_protocol() -> Protocol:
    """Build a small, realistic protocol for the exporter tests."""
    return Protocol(
        title="3FCR Mutagenesis Protocol",
        variant_prefix="3FCR-4M",
        existing_variants=[
            ExistingVariant(target_mutations="N123G, P18A", existing_label="3FCR-4M-001"),
        ],
        final_variants=[
            Variant("3FCR-4M-002", ["N123G", "P18A", "L58A"]),
            Variant("3FCR-4M-003", ["A10T", "K200R"]),
        ],
        rounds=[
            ProtocolRound(
                round_number=3,
                steps=[
                    ProtocolStep("3FCR-4M-002", "wildtype", ["N123G", "P18A", "L58A"]),
                ],
            ),
            ProtocolRound(
                round_number=2,
                steps=[
                    ProtocolStep("3FCR-4M-003", "wildtype", ["A10T", "K200R"]),
                ],
            ),
        ],
        all_variants=[
            Variant("3FCR-4M-002", ["N123G", "P18A", "L58A"]),
            Variant("3FCR-4M-003", ["A10T", "K200R"]),
        ],
        generated_at="2026-09-07T15:00:00",
    )


# ---------------------------------------------------------------------------
# Model helpers
# ---------------------------------------------------------------------------
def test_mutation_position():
    """The numeric position is extracted from a mutation string."""
    assert mutation_position("N123G") == 123
    assert mutation_position("P18A") == 18
    assert mutation_position("no-digits") == 0


def test_natural_sort_key_orders_labels():
    """Numeric labels sort naturally (A2 before A10)."""
    labels = ["3FCR-4M-10", "3FCR-4M-2", "3FCR-4M-1"]
    assert sorted(labels, key=natural_sort_key) == ["3FCR-4M-1", "3FCR-4M-2", "3FCR-4M-10"]


def test_normalize_mutations_sorts_by_position():
    """Mutations are sorted by their numeric position."""
    assert normalize_mutations(["K200R", "A10T", "N123G"]) == ["A10T", "N123G", "K200R"]


def test_variant_key_is_order_insensitive():
    """The variant key is stable regardless of mutation order."""
    assert variant_key(["N123G", "A10T"]) == variant_key(["A10T", "N123G"])


def test_format_timestamp_handles_none_and_iso():
    """Timestamps are formatted, and None yields 'not recorded'."""
    assert format_timestamp(None) == "not recorded"
    assert format_timestamp("2026-09-07T15:00:00") == "2026-09-07 15:00:00"
    # Invalid ISO strings are returned unchanged.
    assert format_timestamp("not-a-date") == "not-a-date"


def test_protocol_serialisation(sample_protocol: Protocol):
    """The protocol round-trips through a JSON-compatible dict."""
    data = sample_protocol.to_dict()
    assert data["title"] == "3FCR Mutagenesis Protocol"
    assert len(data["final_variants"]) == 2
    # Mutations are stored as comma-joined strings in the dict form.
    assert data["final_variants"][0]["mutations"] == "L58A, N123G, P18A"
    # The JSON string is parseable.
    import json

    json.loads(sample_protocol.to_json())


def test_protocol_is_empty():
    """An empty protocol reports itself as empty."""
    assert Protocol().is_empty
    assert not sample_protocol_empty_guard()


def sample_protocol_empty_guard() -> bool:
    """Return whether a protocol with steps is non-empty (helper for the test)."""
    p = Protocol(
        rounds=[ProtocolRound(1, [ProtocolStep("A", "B", ["X1Y"])])],
    )
    return not p.is_empty


# ---------------------------------------------------------------------------
# HTML exporter
# ---------------------------------------------------------------------------
def test_html_is_self_contained(sample_protocol: Protocol):
    """The HTML document has no external CSS/JS/font references."""
    html_doc = render_html(sample_protocol)
    assert html_doc.startswith("<!DOCTYPE html>")
    assert "<style>" in html_doc
    # No external stylesheet links or scripts.
    assert 'href=' not in html_doc
    assert "<script" not in html_doc
    assert "<link" not in html_doc
    # Inline style tag is present and non-empty.
    assert "<style>:root" in html_doc


def test_html_contains_protocol_content(sample_protocol: Protocol):
    """Key protocol data appears in the rendered HTML."""
    html_doc = render_html(sample_protocol)
    assert "3FCR Mutagenesis Protocol" in html_doc
    assert "3FCR-4M-002" in html_doc
    assert "N123G" in html_doc
    assert "Pre-existing Variants in Databank" in html_doc
    assert "Step-by-Step Mutagenesis Protocol" in html_doc
    assert "All Produced Variants" in html_doc


def test_html_escapes_user_content():
    """User-supplied labels containing HTML are escaped."""
    p = Protocol(
        title="<script>alert(1)</script>",
        final_variants=[Variant("<b>x</b>", ["A1T"])],
    )
    html_doc = render_html(p)
    assert "<script>" not in html_doc
    assert "<script>" in html_doc
    assert "<b>x</b>" in html_doc


def test_html_empty_protocol_renders_message():
    """An empty protocol renders a clear informational note."""
    p = Protocol(title="Empty")
    html_doc = render_html(p)
    assert "No variants were generated" in html_doc


def test_html_empty_with_existing_variants():
    """An empty protocol with reused variants gives the right message."""
    p = Protocol(
        title="Empty",
        existing_variants=[ExistingVariant("A1T", "X-01")],
    )
    html_doc = render_html(p)
    assert "already exist in the databank" in html_doc


# ---------------------------------------------------------------------------
# PDF exporter
# ---------------------------------------------------------------------------
def _parse_xref_offsets(pdf_bytes: bytes) -> list[int]:
    """Extract the object offsets listed in the PDF cross-reference table."""
    text = pdf_bytes.decode("latin-1")
    xref_section = text[text.index("xref\n"):]
    return [int(off) for off in re.findall(r"(\d{10}) 00000 n", xref_section)]


def test_pdf_is_valid_structure(sample_protocol: Protocol):
    """The produced PDF has a correct header, trailer, and xref table."""
    pdf_bytes = render_pdf(sample_protocol)
    assert pdf_bytes.startswith(b"%PDF-1.4")
    assert pdf_bytes.rstrip().endswith(b"%%EOF")

    text = pdf_bytes.decode("latin-1")
    # Every xref offset must point at the matching "N 0 obj" header.
    offsets = _parse_xref_offsets(pdf_bytes)
    assert len(offsets) > 0
    for obj_num, off in enumerate(offsets, start=1):
        header = text[off : off + 10]
        assert header.startswith(f"{obj_num} 0 obj"), f"object {obj_num} offset mismatch: {header!r}"

    # The trailer must reference the catalog and carry a startxref.
    assert "/Root 1 0 R" in text
    assert "startxref" in text


def test_pdf_streams_have_correct_lengths(sample_protocol: Protocol):
    """Each content stream's declared /Length matches its actual byte length."""
    pdf_bytes = render_pdf(sample_protocol)
    text = pdf_bytes.decode("latin-1")
    streams = re.findall(r"<< /Length (\d+) >>\nstream\n(.*?)\nendstream", text, re.DOTALL)
    assert streams, "no content streams found"
    for declared, body in streams:
        assert int(declared) == len(body.encode("latin-1")), "stream length mismatch"


def test_pdf_contains_protocol_text(sample_protocol: Protocol):
    """The protocol content is present in the PDF content streams."""
    pdf_bytes = render_pdf(sample_protocol)
    text = pdf_bytes.decode("latin-1")
    # The title and a variant label appear as text-show operators.
    assert "3FCR Mutagenesis Protocol" in text
    assert "3FCR-4M-002" in text
    # Content streams use the text object operators.
    assert "BT" in text
    assert "ET" in text
    assert "Tj" in text


def test_pdf_special_characters_are_escaped():
    """Parentheses and backslashes are escaped in PDF string literals."""
    p = Protocol(
        title="Test (with parens) and backslash",
        final_variants=[Variant("X-01 (A)", ["A1T"])],
    )
    pdf_bytes = render_pdf(p)
    text = pdf_bytes.decode("latin-1")
    # Raw unescaped parentheses must not appear inside a Tj literal.
    assert "(with parens)" not in text
    assert "\\(with parens\\)" in text or "(" not in _extract_tj_strings(text)


def _extract_tj_strings(text: str) -> list[str]:
    """Return the string arguments of every Tj operator in the text."""
    return re.findall(r"\((.*?)\) Tj", text)


def test_pdf_non_ascii_is_sanitised():
    """Characters outside Latin-1 are replaced so the PDF stays valid."""
    p = Protocol(
        title="Protokoll — Müller",
        final_variants=[Variant("X-01", ["A1T"])],
    )
    pdf_bytes = render_pdf(p)
    # The em-dash (U+2014) is outside Latin-1 and must be replaced.
    assert "\u2014".encode("utf-8") not in pdf_bytes


# ---------------------------------------------------------------------------
# Facade: export_protocol
# ---------------------------------------------------------------------------
def test_export_protocol_writes_all_formats(tmp_path: Path, sample_protocol: Protocol):
    """export_protocol writes HTML, PDF, and JSON by default."""
    result: ExportResult = export_protocol(sample_protocol, tmp_path)
    assert result.html_path.name == HTML_FILENAME
    assert result.html_path.exists()
    assert result.pdf_path is not None and result.pdf_path.name == PDF_FILENAME
    assert result.pdf_path.exists()
    assert result.json_path is not None and result.json_path.name == JSON_FILENAME
    assert result.json_path.exists()

    # The HTML is self-contained.
    assert result.html_path.read_text(encoding="utf-8").startswith("<!DOCTYPE html>")
    # The PDF has a valid header.
    assert result.pdf_path.read_bytes().startswith(b"%PDF-1.4")
    # The JSON is parseable.
    import json

    json.loads(result.json_path.read_text(encoding="utf-8"))


def test_export_protocol_creates_missing_dirs(tmp_path: Path, sample_protocol: Protocol):
    """export_protocol creates the output directory if it does not exist."""
    target = tmp_path / "nested" / "protocols"
    result = export_protocol(sample_protocol, target)
    assert result.html_path.parent == target
    assert result.html_path.exists()


def test_export_protocol_html_only(tmp_path: Path, sample_protocol: Protocol):
    """Disabling PDF/JSON writes only the HTML file."""
    result = export_protocol(sample_protocol, tmp_path, pdf=False, json=False)
    assert result.html_path.exists()
    assert result.pdf_path is None
    assert result.json_path is None
    assert not (tmp_path / PDF_FILENAME).exists()
    assert not (tmp_path / JSON_FILENAME).exists()


def test_export_protocol_pdf_only_uses_pdf_as_primary(tmp_path: Path, sample_protocol: Protocol):
    """When HTML is disabled, the PDF path is reported as the primary output."""
    result = export_protocol(sample_protocol, tmp_path, html=False, json=False)
    assert result.html_path.name == PDF_FILENAME
    assert result.pdf_path is not None and result.pdf_path.exists()


def test_export_protocol_all_disabled_raises(tmp_path: Path, sample_protocol: Protocol):
    """Requesting no formats at all raises a ValueError."""
    with pytest.raises(ValueError):
        export_protocol(sample_protocol, tmp_path, html=False, pdf=False, json=False)
