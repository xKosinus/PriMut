"""
The full plan export set, rendered from one :class:`~primut.protocol_model.Protocol`.

:func:`export_all` builds the protocol from the plan's relational rows and
writes the enabled formats (HTML, PDF, JSON, primer CSV, variant CSV, SVG) into
an output directory, recording the exported paths/timestamps/hash in the
plan's ``settings_json["exports"]``. HTML, PDF, JSON, CSV, and SVG all come
from the same protocol model; the SVG reuses :mod:`primut.planning.graph_svg`.
"""

from __future__ import annotations

import csv
import hashlib
import io
from collections.abc import Iterable
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from sqlalchemy.engine import Engine

from primut.io import plan_io
from primut.labels import LabelPrintingSystem
from primut.plan_export import build_protocol, protocol_slug
from primut.planning.graph_svg import graph_svg
from primut.planning.model import PlanGraph, VariantRef
from primut.protocol_html import render_html
from primut.protocol_model import Protocol
from primut.protocol_pdf import render_pdf

__all__ = [
    "EXPORT_FORMATS",
    "ExportResult",
    "SimplePalette",
    "default_palette",
    "export_all",
    "export_labels_pdf",
    "format_primers_csv",
    "format_variants_csv",
]

#: The export formats accepted by :func:`export_all`.
EXPORT_FORMATS: tuple[str, ...] = ("html", "pdf", "json", "csv", "svg")

#: CSV column headers for the primer list.
PRIMER_CSV_HEADER: tuple[str, ...] = (
    "round",
    "parent",
    "child",
    "mutations",
    "forward",
    "reverse",
    "forward_tm",
    "reverse_tm",
    "forward_gc",
    "reverse_gc",
    "warnings",
)

#: CSV column headers for the variant list.
VARIANT_CSV_HEADER: tuple[str, ...] = ("label", "mutations", "status", "verification", "source", "notes")


@dataclass(frozen=True)
class ExportResult:
    """One written export file."""

    format: str
    path: Path


@dataclass
class SimplePalette:
    """A Qt-free colour palette matching ``planning.graph_svg.PaletteProtocol``."""

    bg: str = "#111827"
    bg_secondary: str = "#1f2937"
    fg: str = "#f1f5f9"
    fg_secondary: str = "#cbd5e1"
    accent: str = "#3b82f6"
    border: str = "#475569"
    success: str = "#22c55e"
    warning: str = "#eab308"
    error: str = "#ef4444"
    modified: str = "#f97316"


def default_palette() -> SimplePalette:
    """Return the default dark export palette."""
    return SimplePalette()


def format_primers_csv(protocol: Protocol) -> str:
    """
    Format the protocol's primer pairs as CSV text.

    :param protocol: the protocol.
    :return: the CSV text (header only when there are no primers).
    """
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(PRIMER_CSV_HEADER)
    for rnd in sorted(protocol.rounds, key=lambda r: r.round_number):
        for step in rnd.steps:
            for primer in step.primers:
                writer.writerow(
                    [
                        primer.round_number,
                        primer.parent,
                        primer.child,
                        ", ".join(primer.mutations),
                        primer.forward,
                        primer.reverse,
                        f"{primer.forward_tm:.1f}",
                        f"{primer.reverse_tm:.1f}",
                        f"{primer.forward_gc:.1f}",
                        f"{primer.reverse_gc:.1f}",
                        "; ".join(primer.warnings),
                    ]
                )
    return buffer.getvalue()


def format_variants_csv(protocol: Protocol) -> str:
    """
    Format the protocol's final variants as CSV text.

    :param protocol: the protocol.
    :return: the CSV text (header only when there are no variants).
    """
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(VARIANT_CSV_HEADER)
    notes_by_label: dict[str, list[str]] = {}
    for note in protocol.notes:
        if note.subject == "variant":
            notes_by_label.setdefault(note.subject_id, []).append(note.body)
    for variant in sorted(protocol.final_variants, key=lambda v: v.label):
        writer.writerow(
            [
                variant.label,
                variant.mutations_str(),
                variant.status,
                variant.verification,
                variant.source,
                "; ".join(notes_by_label.get(variant.label, [])) or "",
            ]
        )
    return buffer.getvalue()


def export_labels_pdf(labels: list[str], out_path: Path | str) -> Path:
    """
    Write a Herma 10900 label sheet PDF for ``labels``.

    :param labels: the variant labels to print.
    :param out_path: the output PDF path.
    :return: the written path.
    """
    path = Path(out_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    LabelPrintingSystem().generate_labels_pdf(labels, 1, 1, path)
    return path


def _empty_graph() -> PlanGraph:
    """Return an empty plan graph (root only) for protocols without steps."""
    return PlanGraph(root=VariantRef("", "WT", (), "achieved", "root"))


def export_all(
    engine: Engine,
    plan_id: int,
    out_dir: str | Path,
    *,
    formats: Iterable[str] = ("html", "pdf", "json", "csv", "svg"),
    version: int | None = None,
) -> list[ExportResult]:
    """
    Build the protocol for a plan and write the enabled export formats.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param out_dir: the output directory (created if missing).
    :param formats: the formats to write (subset of :data:`EXPORT_FORMATS`).
    :param version: version number (defaults to the plan's current version).
    :return: the written :class:`ExportResult` list.
    :raises ValueError: for an unknown format, plan, or version.
    """
    wanted = list(dict.fromkeys(formats))
    unknown = [fmt for fmt in wanted if fmt not in EXPORT_FORMATS]
    if unknown:
        msg = f"unknown export format(s): {', '.join(unknown)}; expected one of {EXPORT_FORMATS}"
        raise ValueError(msg)
    protocol = build_protocol(engine, plan_id, version)
    slug = protocol_slug(protocol.title)
    directory = Path(out_dir)
    directory.mkdir(parents=True, exist_ok=True)
    json_payload = protocol.to_json()
    digest = hashlib.sha256(json_payload.encode("utf-8")).hexdigest()

    results: list[ExportResult] = []

    def add(fmt: str, path: Path) -> None:
        results.append(ExportResult(format=fmt, path=path))

    if "html" in wanted:
        path = directory / f"{slug}.html"
        path.write_text(render_html(protocol), encoding="utf-8")
        add("html", path)
    if "pdf" in wanted:
        path = directory / f"{slug}.pdf"
        path.write_bytes(render_pdf(protocol))
        add("pdf", path)
    if "json" in wanted:
        path = directory / f"{slug}.json"
        path.write_text(json_payload, encoding="utf-8")
        add("json", path)
    if "csv" in wanted:
        primers_path = directory / f"{slug}.primers.csv"
        primers_path.write_text(format_primers_csv(protocol), encoding="utf-8")
        add("csv", primers_path)
        variants_path = directory / f"{slug}.variants.csv"
        variants_path.write_text(format_variants_csv(protocol), encoding="utf-8")
        add("csv", variants_path)
    if "svg" in wanted:
        graph = plan_io.load_plan_graph(engine, plan_id, protocol.plan_version) or _empty_graph()
        path = directory / f"{slug}.svg"
        path.write_text(graph_svg(graph, default_palette()), encoding="utf-8")
        add("svg", path)

    timestamp = datetime.now().isoformat(timespec="seconds")
    records = [
        {
            "format": result.format,
            "path": str(result.path),
            "timestamp": timestamp,
            "version": protocol.plan_version,
            "hash": digest,
        }
        for result in results
    ]
    plan_io.record_exports(engine, plan_id, records)
    return results
