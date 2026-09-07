"""
Self-contained HTML exporter for the mutagenesis protocol.

The HTML document is the **primary multi-purpose output** of PriMut.  It is a
single, self-contained file with all styling inlined (no external CSS, no
JavaScript, no web fonts), so it:

* opens in any browser without a network connection,
* can be printed to PDF directly via the browser's native print dialog,
* is easy to edit, diff, and version-control,
* is the source of truth from which the bundled PDF writer also renders.

No third-party dependencies are required.
"""

from __future__ import annotations

import html
from typing import TYPE_CHECKING

from primut.protocol_model import format_timestamp

if TYPE_CHECKING:
    from primut.protocol_model import Protocol

# ---------------------------------------------------------------------------
# Embedded, self-contained stylesheet (inline — no external resources).
# ---------------------------------------------------------------------------
_CSS = """
:root {
  --ink: #1f2933;
  --muted: #52606d;
  --accent: #2563eb;
  --accent-soft: #eff6ff;
  --line: #d0d5dd;
  --head-bg: #f2f4f7;
  --zebra: #f8fafc;
  --ok: #16a34a;
}
* { box-sizing: border-box; }
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
  color: var(--ink);
  line-height: 1.5;
  margin: 0;
  padding: 2rem clamp(1rem, 4vw, 3rem) 4rem;
  background: #ffffff;
}
header.doc { border-bottom: 2px solid var(--accent); padding-bottom: 0.75rem; margin-bottom: 1.5rem; }
h1 { font-size: 1.6rem; margin: 0 0 0.25rem; color: var(--accent); }
.meta { color: var(--muted); font-size: 0.85rem; }
h2 {
  font-size: 1.15rem; margin: 1.75rem 0 0.5rem;
  padding-bottom: 0.25rem; border-bottom: 1px solid var(--line);
}
h3 { font-size: 1rem; margin: 1rem 0 0.4rem; color: var(--accent); }
table { border-collapse: collapse; width: 100%; margin: 0.5rem 0 1rem; font-size: 0.9rem; }
th, td { border: 1px solid var(--line); padding: 0.4rem 0.6rem; text-align: left; vertical-align: top; }
th { background: var(--head-bg); font-weight: 600; }
tbody tr:nth-child(even) { background: var(--zebra); }
code, .mono { font-family: "SFMono-Regular", Consolas, "Liberation Mono", Menlo, monospace; font-size: 0.85em; }
.note {
  background: var(--accent-soft); border-left: 4px solid var(--accent);
  padding: 0.6rem 0.9rem; border-radius: 4px; margin: 0.75rem 0; font-size: 0.9rem;
}
.badge {
  display: inline-block; background: var(--accent-soft); color: var(--accent);
  border: 1px solid var(--accent); border-radius: 999px;
  padding: 0.05rem 0.55rem; font-size: 0.75rem; font-weight: 600;
}
footer.doc {
  margin-top: 2.5rem; padding-top: 0.75rem; border-top: 1px solid var(--line);
  color: var(--muted); font-size: 0.8rem;
}
@media print {
  body { padding: 0; }
  h2, h3, table, .note { break-inside: avoid; }
  @page { margin: 1.5cm; }
}
"""


def _esc(text: str) -> str:
    """
    Escape a string for safe inclusion in HTML.

    :param text: the raw text to escape.
    :return: the HTML-escaped string.
    """
    return html.escape(text, quote=True)


def _existing_table(protocol: Protocol) -> str:
    """
    Render the pre-existing (databank-reused) variants table.

    :param protocol: the protocol to render.
    :return: the HTML table markup.
    """
    rows = "".join(
        f"<tr><td class='mono'>{_esc(ev.target_mutations)}</td><td class='mono'>{_esc(ev.existing_label)}</td></tr>"
        for ev in protocol.existing_variants
    )
    return (
        "<table><thead><tr><th>Targeted Mutations</th>"
        "<th>Existing Variant Label</th></tr></thead>"
        f"<tbody>{rows}</tbody></table>"
    )


def _final_variants_table(protocol: Protocol) -> str:
    """
    Render the final-variants overview table.

    :param protocol: the protocol to render.
    :return: the HTML table markup.
    """
    rows = "".join(
        f"<tr><td class='mono'>{_esc(v.label)}</td><td class='mono'>{_esc(v.mutations_str())}</td></tr>"
        for v in sorted(protocol.final_variants, key=lambda v: v.label)
    )
    return f"<table><thead><tr><th>Final Variant</th><th>Mutations</th></tr></thead><tbody>{rows}</tbody></table>"


def _rounds_section(protocol: Protocol) -> str:
    """
    Render the step-by-step protocol grouped by round.

    :param protocol: the protocol to render.
    :return: the HTML markup for all rounds and their steps.
    """
    parts: list[str] = []
    for index, rnd in enumerate(sorted(protocol.rounds, key=lambda r: r.round_number), start=1):
        parts.append(f"<h3>Round {index} <span class='badge'>{rnd.round_number} mutation(s)</span></h3>")
        rows = "".join(
            f"<tr><td class='mono'>{_esc(step.new_variant)}</td>"
            f"<td class='mono'>{_esc(step.parent_variant)}</td>"
            f"<td class='mono'>{_esc(', '.join(step.mutations_added))}</td></tr>"
            for step in rnd.steps
        )
        parts.append(
            "<table><thead><tr><th>New Variant</th><th>Parent Variant</th>"
            f"<th>Mutations Added</th></tr></thead><tbody>{rows}</tbody></table>"
        )
    return "".join(parts)


def _all_variants_table(protocol: Protocol) -> str:
    """
    Render the table of every produced variant.

    :param protocol: the protocol to render.
    :return: the HTML table markup.
    """
    rows = "".join(
        f"<tr><td class='mono'>{_esc(v.label)}</td><td class='mono'>{_esc(v.mutations_str() or '(none)')}</td></tr>"
        for v in sorted(protocol.all_variants, key=lambda v: v.label)
    )
    return f"<table><thead><tr><th>Variant Name</th><th>Mutations</th></tr></thead><tbody>{rows}</tbody></table>"


def render_html(protocol: Protocol) -> str:
    """
    Render a protocol to a complete, self-contained HTML document.

    :param protocol: the protocol to render.
    :return: the full HTML document as a string.
    """
    sections: list[str] = []

    if protocol.existing_variants:
        sections.append("<h2>Pre-existing Variants in Databank</h2>")
        sections.append(_existing_table(protocol))

    if protocol.is_empty:
        message = (
            "All input variants already exist in the databank."
            if protocol.existing_variants
            else "No variants were generated because no input variants were provided."
        )
        sections.append(f"<div class='note'>{_esc(message)}</div>")
    else:
        if protocol.final_variants:
            sections.append("<h2>Final Variants Overview</h2>")
            sections.append(_final_variants_table(protocol))
        sections.append("<h2>Step-by-Step Mutagenesis Protocol</h2>")
        sections.append(_rounds_section(protocol))
        sections.append("<h2>All Produced Variants</h2>")
        sections.append(_all_variants_table(protocol))

    body = "\n".join(sections)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_esc(protocol.title)}</title>
<style>{_CSS}</style>
</head>
<body>
<header class="doc">
<h1>{_esc(protocol.title)}</h1>
<p class="meta">Generated {_esc(format_timestamp(protocol.generated_at))} &middot;
prefix <span class="mono">{_esc(protocol.variant_prefix) or "(none)"}</span> &middot;
{len(protocol.final_variants)} final variant(s) &middot;
{sum(len(r.steps) for r in protocol.rounds)} step(s)</p>
</header>
{body}
<footer class="doc">
<p>Produced by PriMut &mdash; this file is a self-contained HTML document and can
be printed to PDF directly from the browser (Ctrl/Cmd&nbsp;P &rarr; &ldquo;Save as PDF&rdquo;).</p>
</footer>
</body>
</html>
"""
