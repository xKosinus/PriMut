"""
Public facade for exporting the mutagenesis protocol.

This module is the single entry-point for producing protocol output files.  It
replaces the legacy ``reportlab``-based PDF generator with a **multi-purpose**
approach:

* **HTML is the primary, self-contained deliverable** — it opens in any
  browser, is easy to edit/diff, and can be printed to PDF directly from the
  browser without any external tool.
* **PDF is produced by a pure-standard-library writer** bundled in this
  package (see :mod:`primut.protocol_pdf`), so no external dependencies or
  browser are required.

Both outputs are rendered from the same :class:`~primut.protocol_model.Protocol`
model, so they always agree.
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
    """
    The outcome of a protocol export.

    :param html_path: the path the HTML file was written to.
    :param pdf_path: the path the PDF file was written to, or ``None``.
    :param json_path: the path the JSON file was written to, or ``None``.
    """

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

    HTML is always the primary output.  PDF and JSON are optional and
    produced from the same :class:`~primut.protocol_model.Protocol` model, so
    no external tools are required.

    :param protocol: the protocol to export.
    :param output_dir: the directory to write the files into (created if
        missing).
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
        # HTML disabled: the first enabled non-HTML output becomes the primary.
        primary_path = out_dir / (PDF_FILENAME if pdf else JSON_FILENAME)

    if pdf:
        pdf_path = out_dir / PDF_FILENAME
        pdf_path.write_bytes(render_pdf(protocol))

    if json:
        json_path = out_dir / JSON_FILENAME
        json_path.write_text(protocol.to_json(), encoding="utf-8")

    # The guard above guarantees at least one format is enabled, so a primary
    # path has always been assigned by this point.
    return ExportResult(
        html_path=primary_path if primary_path is not None else out_dir / HTML_FILENAME,
        pdf_path=pdf_path,
        json_path=json_path,
    )
