"""
Pure-standard-library minimal PDF writer for the mutagenesis protocol.

Produces a valid PDF 1.4 file with **no third-party dependencies** (no
reportlab, no fpdf, no browser). It renders the same ``Protocol`` model that
the HTML exporter consumes, so both outputs always agree.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from primut.planning.model import ProtocolMode
from primut.protocol_model import Protocol, format_timestamp

_PAGE_WIDTH = 595.28
_PAGE_HEIGHT = 841.89
_MARGIN = 48
_TEXT_MAX_WIDTH = _PAGE_WIDTH - 2 * _MARGIN
_BASE_FONT_SIZE = 10
_LINE_SPACING = 1.35
_HEADING_SIZE = 13
_SUBHEADING_SIZE = 11.5
_TITLE_SIZE = 17
_MONO_SIZE = 9


def _pdf_escape(text: str) -> str:
    """Escape a string for inclusion in a PDF literal string."""
    out: list[str] = []
    for ch in text:
        code = ord(ch)
        if ch == "\\":
            out.append("\\\\")
        elif ch == "(":
            out.append("\\(")
        elif ch == ")":
            out.append("\\)")
        elif code > 0xFF:
            out.append("?")
        else:
            out.append(ch)
    return "".join(out)


@dataclass(slots=True)
class _TextItem:
    """A single line of text to be placed on a page."""

    text: str
    font: str = "F1"
    size: float = _BASE_FONT_SIZE
    gap_after: float = 0.0


@dataclass(slots=True)
class _Page:
    """A single PDF page accumulating text lines and a vertical cursor."""

    lines: list[_TextItem] = field(default_factory=list)
    y: float = _PAGE_HEIGHT - _MARGIN

    def remaining(self) -> float:
        """Return the remaining usable vertical space on this page."""
        return self.y - _MARGIN


def _wrap(text: str, max_chars: int) -> list[str]:
    """Wrap a line of text to fit within ``max_chars`` characters."""
    if not text:
        return [""]
    words = text.split(" ")
    lines: list[str] = []
    current = ""
    for word in words:
        candidate = f"{current} {word}".strip()
        if len(candidate) <= max_chars:
            current = candidate
        else:
            if current:
                lines.append(current)
            while len(word) > max_chars:
                lines.append(word[:max_chars])
                word = word[max_chars:]
            current = word
    if current:
        lines.append(current)
    return lines or [""]


def _estimate_chars_per_line(size: float) -> int:
    """Estimate the number of characters that fit on one line."""
    avg_char_width = 0.5 * size
    return max(8, int(_TEXT_MAX_WIDTH / avg_char_width))


def _final_variant_items(protocol: Protocol, existing: dict[str, str]) -> list[_TextItem]:
    """The final-variants list; variants that already exist are marked with the project that built them."""
    items = [_TextItem("Final Variants Overview", font="F2", size=_HEADING_SIZE, gap_after=4)]
    label_width = max(24, max(len(v.label) for v in protocol.final_variants) + 2)
    for v in sorted(protocol.final_variants, key=lambda v: v.label):
        mark = f"   (already exists, project: {existing[v.label]})" if v.label in existing else ""
        items.append(
            _TextItem(f"{v.label:<{label_width}s}{v.mutations_str()}{mark}", font="F3", size=_MONO_SIZE, gap_after=1)
        )
    items.append(_TextItem("", gap_after=4))
    return items


def _build_lines(protocol: Protocol) -> list[_TextItem]:
    """Flatten a protocol into an ordered list of text items."""
    items: list[_TextItem] = []
    items.append(_TextItem(protocol.title, font="F2", size=_TITLE_SIZE, gap_after=4))

    meta = f"Generated: {format_timestamp(protocol.generated_at)}"
    if protocol.variant_prefix:
        meta += f"   |   Prefix: {protocol.variant_prefix}"
    meta += f"   |   {len(protocol.final_variants)} final variant(s)"
    items.append(_TextItem(meta, font="F1", size=8, gap_after=4))

    if protocol.mode == ProtocolMode.COLONY_BASED.value:
        colony_note = "Colony-based protocol: use colonies directly as PCR template (Q5)."
        items.append(_TextItem(colony_note, font="F1", size=8, gap_after=4))

    existing = protocol.existing_projects
    if protocol.is_empty:
        if existing and protocol.final_variants:
            items.append(
                _TextItem(
                    "No new reactions are planned: the variants below already exist.",
                    font="F1",
                    size=_BASE_FONT_SIZE,
                    gap_after=8,
                )
            )
            items.extend(_final_variant_items(protocol, existing))
        else:
            items.append(
                _TextItem("No steps were planned for this plan version.", font="F1", size=_BASE_FONT_SIZE, gap_after=8)
            )
        return items

    if protocol.final_variants:
        items.extend(_final_variant_items(protocol, existing))

    items.append(_TextItem("Step-by-Step Mutagenesis Protocol", font="F2", size=_HEADING_SIZE, gap_after=4))
    for index, rnd in enumerate(sorted(protocol.rounds, key=lambda r: r.round_number), start=1):
        items.append(
            _TextItem(f"Round {index}  ({rnd.round_number} mutation(s))", font="F2", size=_SUBHEADING_SIZE, gap_after=3)
        )
        for step in rnd.steps:
            items.append(
                _TextItem(f"  {step.new_variant}  <-  {step.parent_variant}", font="F3", size=_MONO_SIZE, gap_after=0)
            )
            muts = ", ".join(step.mutations_added)
            for line in _wrap(muts, _estimate_chars_per_line(_MONO_SIZE) - 6):
                items.append(_TextItem(f"      {line}", font="F3", size=_MONO_SIZE, gap_after=0))
            items.append(_TextItem("", gap_after=2))
    items.append(_TextItem("", gap_after=4))

    items.append(_TextItem("All Produced Variants", font="F2", size=_HEADING_SIZE, gap_after=4))
    label_width = max(24, max((len(v.label) for v in protocol.all_variants), default=24) + 2)
    for v in sorted(protocol.all_variants, key=lambda v: v.label):
        items.append(
            _TextItem(
                f"{v.label:<{label_width}s}{v.mutations_str() or '(none)'}", font="F3", size=_MONO_SIZE, gap_after=1
            )
        )
    if protocol.reuse:
        items.append(_TextItem("Reuse Summary", font="F2", size=_HEADING_SIZE, gap_after=4))
        for r in protocol.reuse:
            items.append(
                _TextItem(
                    f"  {r.construct:<20s} {r.source:10s} saved {r.reactions_saved} reaction(s)"
                    f"; project: {', '.join(r.projects) or '-'}",
                    font="F1",
                    size=_BASE_FONT_SIZE,
                    gap_after=1,
                )
            )
    if protocol.outcomes:
        items.append(_TextItem("Outcomes", font="F2", size=_HEADING_SIZE, gap_after=4))
        for o in protocol.outcomes:
            items.append(
                _TextItem(
                    f"  {o.step_label}: {o.outcome} (observed {o.observed or '—'}, clone {o.clone_label or '—'})",
                    font="F1",
                    size=_BASE_FONT_SIZE,
                    gap_after=1,
                )
            )
    if protocol.amendments:
        items.append(_TextItem("Amendments", font="F2", size=_HEADING_SIZE, gap_after=4))
        for a in protocol.amendments:
            items.append(
                _TextItem(
                    f"  v{a.base_version} -> v{a.version}: restart {a.restart_label}, "
                    f"retained {a.retained or '—'}, abandoned {a.abandoned or '—'}"
                    + (f": {a.reason}" if a.reason else ""),
                    font="F1",
                    size=_BASE_FONT_SIZE,
                    gap_after=1,
                )
            )
    if protocol.notes:
        items.append(_TextItem("Notes", font="F2", size=_HEADING_SIZE, gap_after=4))
        for n in protocol.notes:
            prefix = f"  [{n.subject} #{n.subject_id}] " if n.subject else "  "
            for line in _wrap(prefix + n.body, _estimate_chars_per_line(_BASE_FONT_SIZE)):
                items.append(_TextItem(line, font="F1", size=_BASE_FONT_SIZE, gap_after=1))
    if protocol.warnings:
        items.append(_TextItem("Warnings", font="F2", size=_HEADING_SIZE, gap_after=4))
        for w in protocol.warnings:
            items.append(_TextItem(f"  - {w}", font="F1", size=_BASE_FONT_SIZE, gap_after=1))

    return items


def _paginate(items: list[_TextItem]) -> list[_Page]:
    """Split an ordered list of text items into pages."""
    pages: list[_Page] = [_Page()]
    for item in items:
        line_height = item.size * _LINE_SPACING
        if pages[-1].remaining() < line_height and pages[-1].lines:
            pages.append(_Page())
        pages[-1].lines.append(item)
        pages[-1].y -= line_height + item.gap_after
    return pages


def _render_page_content(page: _Page) -> bytes:
    """Render a single page's content stream."""
    ops: list[str] = ["BT"]
    cursor = _PAGE_HEIGHT - _MARGIN
    for item in page.lines:
        cursor -= item.size * _LINE_SPACING
        if item.text:
            escaped = _pdf_escape(item.text)
            ops.append(f"/{item.font} {item.size:.1f} Tf")
            ops.append(f"1 0 0 1 {_MARGIN:.2f} {cursor:.2f} Tm")
            ops.append(f"({escaped}) Tj")
        cursor -= item.gap_after
    ops.append("ET")
    return "\n".join(ops).encode("latin-1", "replace")


def render_pdf(protocol: Protocol) -> bytes:
    """
    Render a protocol to a complete PDF file (bytes).

    :param protocol: the protocol to render.
    :return: the PDF document as a ``bytes`` object.
    """
    items = _build_lines(protocol)
    pages = _paginate(items)
    n_pages = len(pages)

    page_entries: list[tuple[int, int]] = [(6 + 2 * i, 7 + 2 * i) for i in range(n_pages)]
    total_objects = 5 + 2 * n_pages
    bodies: list[bytes | None] = [None] * total_objects

    bodies[0] = b"<< /Type /Catalog /Pages 2 0 R >>"
    kids = " ".join(f"{pid} 0 R" for pid, _ in page_entries)
    bodies[1] = f"<< /Type /Pages /Kids [{kids}] /Count {n_pages} >>".encode("latin-1")
    bodies[2] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"
    bodies[3] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
    bodies[4] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >>"

    for i, (page_obj_id, content_obj_id) in enumerate(page_entries):
        content = _render_page_content(pages[i])
        bodies[page_obj_id - 1] = (
            f"<< /Type /Page /Parent 2 0 R "
            f"/MediaBox [0 0 {_PAGE_WIDTH:.2f} {_PAGE_HEIGHT:.2f}] "
            f"/Resources << /Font << /F1 3 0 R /F2 4 0 R /F3 5 0 R >> >> "
            f"/Contents {content_obj_id} 0 R >>"
        ).encode("latin-1")
        bodies[content_obj_id - 1] = (
            f"<< /Length {len(content)} >>\nstream\n".encode("latin-1") + content + b"\nendstream"
        )

    out = bytearray()
    out += b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n"
    offsets: list[int] = []
    for i, body in enumerate(bodies, start=1):
        if body is None:
            raise RuntimeError(f"PDF object {i} was not filled")
        offsets.append(len(out))
        out += f"{i} 0 obj\n".encode("latin-1") + body + b"\nendobj\n"

    xref_offset = len(out)
    out += f"xref\n0 {len(bodies) + 1}\n".encode("latin-1")
    out += b"0000000000 65535 f \n"
    for off in offsets:
        out += f"{off:010d} 00000 n \n".encode("latin-1")
    out += (f"trailer\n<< /Size {len(bodies) + 1} /Root 1 0 R >>\nstartxref\n{xref_offset}\n%%EOF\n").encode("latin-1")
    return bytes(out)
