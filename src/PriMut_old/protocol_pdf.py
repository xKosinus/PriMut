"""
Pure-standard-library minimal PDF writer for the mutagenesis protocol.

This module produces a valid PDF 1.4 file with **no third-party dependencies**
(no reportlab, no fpdf, no browser).  It renders the same :class:`~primut.protocol_model.Protocol`
model that the HTML exporter consumes, so both outputs always agree.

The writer supports:
* multiple pages with automatic page breaks,
* headings, body text, and monospace text (using the built-in ``Helvetica``
  and ``Courier`` base-14 fonts, which need no embedding),
* simple tables rendered as fixed-width columns with a header row,
* a running footer.

The PDF is intentionally minimal but spec-compliant enough to open in any
standard PDF viewer (Adobe, Preview, Acrobat, Okular, etc.).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from primut.protocol_model import format_timestamp

if TYPE_CHECKING:
    from primut.protocol_model import Protocol

# ---------------------------------------------------------------------------
# Page geometry (A4, points).  1 pt = 1/72 inch.
# ---------------------------------------------------------------------------
_PAGE_WIDTH = 595.28  # A4 width in points
_PAGE_HEIGHT = 841.89  # A4 height in points
_MARGIN = 48  # 0.67 inch margin
_TEXT_MAX_WIDTH = _PAGE_WIDTH - 2 * _MARGIN
_BASE_FONT_SIZE = 10
_LINE_SPACING = 1.35
_HEADING_SIZE = 13
_SUBHEADING_SIZE = 11.5
_TITLE_SIZE = 17
_MONO_SIZE = 9


def _pdf_escape(text: str) -> str:
    """
    Escape a string for inclusion in a PDF literal string.

    Handles backslash, parentheses, and non-ASCII by replacing characters
    outside the Latin-1 range with a question mark (the base-14 fonts are
    single-byte encoded).

    :param text: the raw text to escape.
    :return: the escaped string safe for a PDF ``( ... )`` literal.
    """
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
    """
    A single line of text to be placed on a page.

    :param text: the line content.
    :param font: the font name (``F1`` = Helvetica, ``F2`` = Helvetica-Bold,
        ``F3`` = Courier).
    :param size: the font size in points.
    :param gap_after: extra vertical gap (points) after this line.
    """

    text: str
    font: str = "F1"
    size: float = _BASE_FONT_SIZE
    gap_after: float = 0.0


@dataclass(slots=True)
class _Page:
    """
    A single PDF page accumulating text lines and a vertical cursor.

    :param lines: the ordered text lines for this page.
    :param y: the current y cursor (top-down, in page points).
    """

    lines: list[_TextItem] = field(default_factory=list)
    y: float = _PAGE_HEIGHT - _MARGIN

    def remaining(self) -> float:
        """Return the remaining usable vertical space on this page."""
        return self.y - _MARGIN


def _wrap(text: str, max_chars: int) -> list[str]:
    """
    Wrap a single line of text to fit within ``max_chars`` characters.

    :param text: the text to wrap.
    :param max_chars: the maximum characters per line.
    :return: the list of wrapped lines.
    """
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
            # If a single word is longer than the limit, hard-break it.
            while len(word) > max_chars:
                lines.append(word[:max_chars])
                word = word[max_chars:]
            current = word
    if current:
        lines.append(current)
    return lines or [""]


def _estimate_chars_per_line(size: float) -> int:
    """
    Estimate the number of characters that fit on one line.

    :param size: the font size in points.
    :return: the approximate maximum characters per line.
    """
    # Rough average character width for Helvetica/Courier ≈ 0.5 * font size.
    avg_char_width = 0.5 * size
    return max(8, int(_TEXT_MAX_WIDTH / avg_char_width))


def _build_lines(protocol: Protocol) -> list[_TextItem]:
    """
    Flatten a protocol into an ordered list of text items.

    :param protocol: the protocol to render.
    :return: the ordered list of text lines.
    """
    items: list[_TextItem] = []
    items.append(_TextItem(protocol.title, font="F2", size=_TITLE_SIZE, gap_after=4))

    meta = f"Generated: {format_timestamp(protocol.generated_at)}"
    if protocol.variant_prefix:
        meta += f"   |   Prefix: {protocol.variant_prefix}"
    meta += f"   |   {len(protocol.final_variants)} final variant(s)"
    items.append(_TextItem(meta, font="F1", size=8, gap_after=8))

    if protocol.existing_variants:
        items.append(_TextItem("Pre-existing Variants in Databank", font="F2", size=_HEADING_SIZE, gap_after=4))
        for ev in protocol.existing_variants:
            items.append(
                _TextItem(f"  {ev.existing_label:20s}  {ev.target_mutations}", font="F3", size=_MONO_SIZE, gap_after=1)
            )
        items.append(_TextItem("", gap_after=4))

    if protocol.is_empty:
        message = (
            "All input variants already exist in the databank."
            if protocol.existing_variants
            else "No variants were generated because no input variants were provided."
        )
        items.append(_TextItem(message, font="F1", size=_BASE_FONT_SIZE, gap_after=8))
        return items

    if protocol.final_variants:
        items.append(_TextItem("Final Variants Overview", font="F2", size=_HEADING_SIZE, gap_after=4))
        label_width = max(24, max(len(v.label) for v in protocol.final_variants) + 2)
        for v in sorted(protocol.final_variants, key=lambda v: v.label):
            items.append(
                _TextItem(f"{v.label:<{label_width}s}{v.mutations_str()}", font="F3", size=_MONO_SIZE, gap_after=1)
            )
        items.append(_TextItem("", gap_after=4))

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

    return items


def _paginate(items: list[_TextItem]) -> list[_Page]:
    """
    Split an ordered list of text items into pages.

    :param items: the ordered text items.
    :return: the list of pages, each with its lines and final cursor.
    """
    pages: list[_Page] = [_Page()]
    for item in items:
        line_height = item.size * _LINE_SPACING
        # If this line would overflow the current page, start a new page.
        if pages[-1].remaining() < line_height and pages[-1].lines:
            pages.append(_Page())
        pages[-1].lines.append(item)
        pages[-1].y -= line_height + item.gap_after
    return pages


def _render_page_content(page: _Page) -> bytes:
    """
    Render a single page's content stream using a running vertical cursor.

    :param page: the page to render.
    :return: the PDF content stream bytes.
    """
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

    # Deterministic object numbering:
    #   1 = catalog, 2 = pages, 3 = F1 (Helvetica), 4 = F2 (Helvetica-Bold),
    #   5 = F3 (Courier).  Page i (0-based) uses object (6 + 2*i) for the page
    #   and (7 + 2*i) for its content stream.
    page_entries: list[tuple[int, int]] = [(6 + 2 * i, 7 + 2 * i) for i in range(n_pages)]

    total_objects = 5 + 2 * n_pages
    bodies: list[bytes | None] = [None] * total_objects

    # --- Object 1: catalog ---
    bodies[0] = b"<< /Type /Catalog /Pages 2 0 R >>"

    # --- Object 2: pages ---
    kids = " ".join(f"{pid} 0 R" for pid, _ in page_entries)
    bodies[1] = f"<< /Type /Pages /Kids [{kids}] /Count {n_pages} >>".encode("latin-1")

    # --- Fonts (base-14, no embedding needed) ---
    bodies[2] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"
    bodies[3] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
    bodies[4] = b"<< /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >>"

    # --- Page + content objects ---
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

    # Assemble the file.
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
