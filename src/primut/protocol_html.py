"""
Self-contained HTML exporter for the mutagenesis protocol.

The HTML document is the **primary multi-purpose output** of PriMut. It is a
single, self-contained file with all styling inlined (no external CSS, no
JavaScript, no web fonts), so it opens in any browser without a network
connection and can be printed to PDF directly via the browser.
"""

from __future__ import annotations

import html

from primut.planning.model import ProtocolMode
from primut.protocol_model import Protocol, format_timestamp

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
h2 { font-size: 1.15rem; margin: 1.75rem 0 0.5rem; padding-bottom: 0.25rem; border-bottom: 1px solid var(--line); }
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
.badge.existing { background: #ecfdf3; color: var(--ok); border-color: var(--ok); margin-left: 0.4rem; }
.existing-note { background: #ecfdf3; border-left-color: var(--ok); }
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
    """Escape a string for safe inclusion in HTML."""
    return html.escape(text, quote=True)


def _existing(protocol: Protocol) -> dict[str, str]:
    """Return ``{variant label: "project(s)"}`` for constructs that already exist (reused from the databank)."""
    return protocol.existing_projects


def _existing_badge(label: str, existing: dict[str, str]) -> str:
    """Return an "already exists" badge naming the project(s) when ``label`` is an existing variant."""
    if label not in existing:
        return ""
    return f" <span class='badge existing'>already exists &middot; {_esc(existing[label])}</span>"


def _existing_note(protocol: Protocol) -> str:
    """Render a note naming every variant that already exists and the project it comes from."""
    existing = _existing(protocol)
    if not existing:
        return ""
    items = "".join(
        f"<li><span class='mono'>{_esc(label)}</span> &mdash; already exists (project: {_esc(projects)})</li>"
        for label, projects in sorted(existing.items())
    )
    return (
        "<div class='note existing-note'><b>Existing variants reused:</b> these constructs were already built, "
        f"so no reaction is planned for them.<ul>{items}</ul></div>"
    )


def _final_variants_table(protocol: Protocol) -> str:
    """Render the final-variants overview table."""
    existing = _existing(protocol)
    rows = "".join(
        f"<tr><td class='mono'>{_esc(v.label)}{_existing_badge(v.label, existing)}</td>"
        f"<td class='mono'>{_esc(v.mutations_str())}</td></tr>"
        for v in sorted(protocol.final_variants, key=lambda v: v.label)
    )
    return f"<table><thead><tr><th>Final Variant</th><th>Mutations</th></tr></thead><tbody>{rows}</tbody></table>"


def _rounds_section(protocol: Protocol) -> str:
    """Render the step-by-step protocol grouped by round."""
    parts: list[str] = []
    existing = _existing(protocol)
    for index, rnd in enumerate(sorted(protocol.rounds, key=lambda r: r.round_number), start=1):
        parts.append(f"<h3>Round {index} <span class='badge'>{rnd.round_number} mutation(s)</span></h3>")
        rows = "".join(
            f"<tr><td class='mono'>{_esc(step.new_variant)}</td>"
            f"<td class='mono'>{_esc(step.parent_variant)}{_existing_badge(step.parent_variant, existing)}</td>"
            f"<td class='mono'>{_esc(', '.join(step.mutations_added))}</td>"
            f"<td>{_esc(step.status)}</td></tr>"
            for step in rnd.steps
        )
        parts.append(
            "<table><thead><tr><th>New Variant</th><th>Parent Variant</th>"
            f"<th>Mutations Added</th><th>Status</th></tr></thead><tbody>{rows}</tbody></table>"
        )
    return "".join(parts)


def _all_variants_table(protocol: Protocol) -> str:
    """Render the table of every produced variant."""
    rows = "".join(
        f"<tr><td class='mono'>{_esc(v.label)}</td><td class='mono'>{_esc(v.mutations_str() or '(none)')}</td></tr>"
        for v in sorted(protocol.all_variants, key=lambda v: v.label)
    )
    return f"<table><thead><tr><th>Variant Name</th><th>Mutations</th></tr></thead><tbody>{rows}</tbody></table>"


def _mode_note(protocol: Protocol) -> str:
    """Render a note describing the selected protocol mode."""
    if protocol.mode == ProtocolMode.COLONY_BASED.value:
        return (
            "<div class='note'><b>Colony-based protocol:</b> after transformation, pick colonies and "
            "use the colony <b>directly as PCR template</b> (Q5 polymerase). This omits the overnight "
            "culture + plasmid isolation step, saving one working day per round.</div>"
        )
    return (
        "<div class='note'><b>Standard protocol:</b> after transformation, pick colonies, inoculate an "
        "overnight culture, isolate the plasmid, and use it as the template for the next round.</div>"
    )


def _reuse_section(protocol: Protocol) -> str:
    """Render the reuse summary table."""
    rows = "".join(
        f"<tr><td class='mono'>{_esc(r.construct)}</td><td>{_esc(r.source)}</td>"
        f"<td>{_esc(', '.join(r.projects) or '—')}</td>"
        f"<td class='mono'>{_esc(', '.join(r.reused_by))}</td><td>{r.reactions_saved}</td></tr>"
        for r in protocol.reuse
    )
    return (
        "<table><thead><tr><th>Construct</th><th>Source</th><th>Built in Project</th><th>Reused By</th>"
        f"<th>Reactions Saved</th></tr></thead><tbody>{rows}</tbody></table>"
    )


def _outcomes_section(protocol: Protocol) -> str:
    """Render the recorded step outcomes table."""
    rows = "".join(
        f"<tr><td class='mono'>{_esc(o.step_label)}</td><td>{_esc(o.outcome)}</td>"
        f"<td class='mono'>{_esc(o.observed)}</td><td class='mono'>{_esc(o.unexpected)}</td>"
        f"<td>{_esc(o.clone_label)}</td><td>{'yes' if o.verified else 'no'}</td></tr>"
        for o in protocol.outcomes
    )
    return (
        "<table><thead><tr><th>Step</th><th>Outcome</th><th>Observed</th><th>Unexpected</th>"
        f"<th>Clone</th><th>Verified</th></tr></thead><tbody>{rows}</tbody></table>"
    )


def _notes_section(protocol: Protocol) -> str:
    """Render the notes list."""
    parts: list[str] = []
    for note in protocol.notes:
        who = f" &middot; <span class='mono'>{_esc(note.author)}</span>" if note.author else ""
        parts.append(
            f"<div class='note'><b>{_esc(note.subject)} #{_esc(note.subject_id)}</b>{who}<br>{_esc(note.body)}</div>"
        )
    return "".join(parts)


def _amendments_section(protocol: Protocol) -> str:
    """Render the amendment history table."""
    rows = "".join(
        f"<tr><td>v{a.base_version} &rarr; v{a.version}</td><td class='mono'>{_esc(a.restart_label)}</td>"
        f"<td class='mono'>{_esc(a.retained)}</td><td class='mono'>{_esc(a.abandoned)}</td>"
        f"<td>{_esc(a.reason)}</td></tr>"
        for a in protocol.amendments
    )
    return (
        "<table><thead><tr><th>Versions</th><th>Restart</th><th>Retained</th><th>Abandoned</th>"
        f"<th>Reason</th></tr></thead><tbody>{rows}</tbody></table>"
    )


def render_html(protocol: Protocol) -> str:
    """
    Render a protocol to a complete, self-contained HTML document.

    :param protocol: the protocol to render.
    :return: the full HTML document as a string.
    """
    sections: list[str] = []
    sections.append(_mode_note(protocol))

    if protocol.is_empty:
        existing = _existing(protocol)
        if existing and protocol.final_variants:
            sections.append(
                "<div class='note existing-note'>No new reactions are planned: the variants below already exist.</div>"
            )
            sections.append("<h2>Final Variants Overview</h2>")
            sections.append(_final_variants_table(protocol))
        else:
            sections.append("<div class='note'>No steps were planned for this plan version.</div>")
    else:
        sections.append(_existing_note(protocol))
        if protocol.final_variants:
            sections.append("<h2>Final Variants Overview</h2>")
            sections.append(_final_variants_table(protocol))
        sections.append("<h2>Step-by-Step Mutagenesis Protocol</h2>")
        sections.append(_rounds_section(protocol))
        sections.append("<h2>All Produced Variants</h2>")
        sections.append(_all_variants_table(protocol))

    if protocol.reuse and not protocol.is_empty:
        sections.append("<h2>Reuse Summary</h2>")
        sections.append(_reuse_section(protocol))
    if protocol.outcomes:
        sections.append("<h2>Outcomes</h2>")
        sections.append(_outcomes_section(protocol))
    if protocol.amendments:
        sections.append("<h2>Amendments</h2>")
        sections.append(_amendments_section(protocol))
    if protocol.notes:
        sections.append("<h2>Notes</h2>")
        sections.append(_notes_section(protocol))
    if protocol.warnings:
        sections.append("<h2>Warnings</h2>")
        sections.append("<ul>" + "".join(f"<li>{_esc(w)}</li>" for w in protocol.warnings) + "</ul>")

    body = "\n".join(sections)
    status_text = _esc(protocol.status or "—")
    plasmid_text = _esc(protocol.base_plasmid_name) or "—"
    cds_text = _esc(protocol.target_cds_name) or "—"
    header_meta = (
        f"Plan #{protocol.plan_id} v{protocol.plan_version} &middot; status {status_text} &middot; "
        f'plasmid <span class="mono">{plasmid_text}</span> &middot; '
        f'CDS <span class="mono">{cds_text}</span> &middot; '
        f"Generated {_esc(format_timestamp(protocol.generated_at))} &middot; "
        f'prefix <span class="mono">{_esc(protocol.variant_prefix) or "(none)"}</span> &middot; '
        f"{len(protocol.final_variants)} final variant(s) &middot; "
        f"{sum(len(r.steps) for r in protocol.rounds)} step(s)"
    )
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
<p class="meta">{header_meta}</p>
</header>
{body}
<footer class="doc">
<p>Produced by PriMut &mdash; this file is a self-contained HTML document and can
be printed to PDF directly from the browser (Ctrl/Cmd&nbsp;P &rarr; &ldquo;Save as PDF&rdquo;).</p>
</footer>
</body>
</html>
"""
