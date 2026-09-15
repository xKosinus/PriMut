"""
Herma 10900 barcode-label PDF generation for PriMut (pure standard library).

Generates a PDF of barcode labels arranged in a grid (Herma 10900 label
sheets), using the same pure-stdlib PDF approach as the protocol PDF writer —
no third-party PDF dependencies.
"""

from __future__ import annotations

from pathlib import Path

#: Label sheet page size (A4).
_PAGE_WIDTH = 595.28
_PAGE_HEIGHT = 841.89
_MARGIN = 48

#: Herma 10900 label grid: label cell size in points.
_LABEL_WIDTH = 90.0
_LABEL_HEIGHT = 50.0
_LABEL_GAP = 10.0


def _pdf_escape(text: str) -> str:
    """
    Escape a string for inclusion in a PDF literal string.

    :param text: the text to escape.
    :return: the escaped text.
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


class LabelPrintingSystem:
    """Herma 10900 barcode label PDF generator (pure stdlib)."""

    def generate_labels_pdf(self, variants: list[str], start_row: int, start_col: int, output_path: Path | str) -> None:
        """
        Generate a PDF of barcode labels.

        :param variants: the variant labels to print.
        :param start_row: the starting row (1-based) on the label sheet.
        :param start_col: the starting column (1-based) on the label sheet.
        :param output_path: the path to write the PDF file.
        """
        ops: list[str] = ["BT"]
        y_cursor = _PAGE_HEIGHT - _MARGIN
        for i, variant in enumerate(variants):
            row = start_row + (i // 6)
            col = start_col + (i % 6)
            x = _MARGIN + col * (_LABEL_WIDTH + _LABEL_GAP)
            y = y_cursor - row * (_LABEL_HEIGHT + _LABEL_GAP)
            if x + _LABEL_WIDTH > _PAGE_WIDTH - _MARGIN or y < _MARGIN:
                break
            escaped = _pdf_escape(variant)
            ops.append("/F3 8 Tf")
            ops.append(f"1 0 0 1 {x + 4:.2f} {y - 12:.2f} Tm")
            ops.append(f"({escaped}) Tj")
        ops.append("ET")
        content = "\n".join(ops).encode("latin-1", "replace")

        bodies: list[bytes] = [
            b"<< /Type /Catalog /Pages 2 0 R >>",
            b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
            b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 595.28 841.89] "
            b"/Resources << /Font << /F3 4 0 R >> >> /Contents 5 0 R >>",
            b"<< /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >>",
            f"<< /Length {len(content)} >>\nstream\n".encode("latin-1") + content + b"\nendstream",
        ]

        out = bytearray()
        out += b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n"
        offsets: list[int] = []
        for i, body in enumerate(bodies, start=1):
            offsets.append(len(out))
            out += f"{i} 0 obj\n".encode("latin-1") + body + b"\nendobj\n"
        xref_offset = len(out)
        out += f"xref\n0 {len(bodies) + 1}\n".encode("latin-1")
        out += b"0000000000 65535 f \n"
        for off in offsets:
            out += f"{off:010d} 00000 n \n".encode("latin-1")
        out += (f"trailer\n<< /Size {len(bodies) + 1} /Root 1 0 R >>\nstartxref\n{xref_offset}\n%%EOF\n").encode(
            "latin-1"
        )

        Path(output_path).write_bytes(bytes(out))
