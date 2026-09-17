"""
Public facade for exporting the mutagenesis protocol.

The single entry-point for producing protocol output files. HTML is the primary,
self-contained deliverable; PDF is produced by the pure-standard-library writer;
JSON is machine-readable. All outputs are rendered from the same ``Protocol``
model.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from primut.protocol_html import render_html
from primut.protocol_model import Protocol
from primut.protocol_pdf import render_pdf

#: Default file name for the primary HTML protocol.
HTML_FILENAME = "mutagenesis_protocol.html"
#: Default file name for the PDF export.
PDF_FILENAME = "mutagenesis_protocol.pdf"
#: Default file name for the machine-readable JSON export.
JSON_FILENAME = "protocol_data.json"


@dataclass(slots=True)
class ExportResult:
    """The outcome of a protocol export."""

    html_path: Path
    pdf_path: Path | None = None
    json_path: Path | None = None


def export_protocol(
    protocol: Protocol,
    output_dir: Path | str,
    *,
    html: bool = True,
    pdf: bool = True,
    json: bool = True,
) -> ExportResult:
    """
    Render a protocol to one or more output files in ``output_dir``.

    :param protocol: the protocol to export.
    :param output_dir: the directory to write the files into (created if missing).
    :param html: whether to write the primary HTML file (default ``True``).
    :param pdf: whether to write the PDF export (default ``True``).
    :param json: whether to write the machine-readable JSON (default ``True``).
    :return: an :class:`ExportResult` describing the written files.
    :raises ValueError: if none of the requested formats are enabled.
    """
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if not (html or pdf or json):
        raise ValueError("At least one output format must be enabled")

    pdf_path: Path | None = None
    json_path: Path | None = None
    primary_path: Path | None = None

    if html:
        html_path = out_dir / HTML_FILENAME
        html_path.write_text(render_html(protocol), encoding="utf-8")
        primary_path = html_path
    elif pdf or json:
        primary_path = out_dir / (PDF_FILENAME if pdf else JSON_FILENAME)

    if pdf:
        pdf_path = out_dir / PDF_FILENAME
        pdf_path.write_bytes(render_pdf(protocol))

    if json:
        json_path = out_dir / JSON_FILENAME
        json_path.write_text(protocol.to_json(), encoding="utf-8")

    return ExportResult(
        html_path=primary_path if primary_path is not None else out_dir / HTML_FILENAME,
        pdf_path=pdf_path,
        json_path=json_path,
    )
