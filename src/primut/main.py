"""
PriMut entry point (GUI by default, CLI with ``--cli``).

Running ``primut`` (or ``python -m primut``) launches the ``PySide6`` (Qt 6)
desktop application. Running ``primut --cli`` (or ``primut --cli <command>``)
runs the headless command-line interface for designing primers, planning
mutagenesis protocols, and exporting protocols — without the GUI.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

from primut.core.build_order import BuildOrderPlanner
from primut.core.mutation import parse_mutation
from primut.core.primer_design import PrimerGenerator
from primut.io import primer_io
from primut.io.databank_io import load_databank
from primut.io.db import get_engine
from primut.io.fasta import read_fasta_first
from primut.protocol import HTML_FILENAME, JSON_FILENAME, PDF_FILENAME, export_protocol
from primut.protocol_model import Protocol, from_dict


def launch_gui() -> int:
    """
    Start the PriMut desktop GUI (PySide6 / Qt 6).

    A pre-flight display probe runs *before* the window is created
    (``check_display``). If no usable display is available the launcher prints
    an actionable message and returns a non-zero exit code instead of failing
    deep inside Qt.

    :return: the process exit code (0 on a clean window close, 1 if unusable).
    """
    from primut.gui.display import check_display

    if check_display() != 0:
        return 1
    try:
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QApplication

        from primut.gui.app import MutagenesisApp

        # Enable High-DPI scaling so the whole UI (widgets + fonts) scales with
        # the screen resolution. Must be set before the QApplication exists.
        if QApplication.instance() is None:
            QApplication.setAttribute(Qt.ApplicationAttribute.AA_EnableHighDpiScaling, True)
            QApplication.setAttribute(Qt.ApplicationAttribute.AA_UseHighDpiPixmaps, True)
        qapp = QApplication.instance() or QApplication([])
        # Set the application base font (DPI-scaled) so every widget inherits a
        # resolution-appropriate size, in addition to the QSS font-size rule.
        from PySide6.QtGui import QFont

        from primut.gui.theme import base_font_size

        base_font = QFont()
        base_font.setPixelSize(base_font_size())
        qapp.setFont(base_font)  # type: ignore[attr-defined]
        window = MutagenesisApp()
        window.show()
        # First launch (no plans) goes straight into the New Plan wizard.
        window.startup()
    except Exception as error:
        print(f"Could not open the PriMut GUI: {error}", file=sys.stderr)
        print("If you are running headless, use `primut --cli` for the command line.", file=sys.stderr)
        return 1
    return qapp.exec()


def _load_template(template: str) -> str:
    """
    Load a WT DNA sequence from a FASTA file or a raw sequence string.

    :param template: a path to a FASTA file, or a raw DNA sequence.
    :return: the DNA sequence.
    """
    path = Path(template)
    if path.is_file():
        _header, seq = read_fasta_first(path)
        return seq
    return template.upper().strip()


def _split_mutation_list(text: str) -> list[str]:
    """
    Split a comma-separated mutation list into individual mutation strings.

    :param text: e.g. ``"N123G,P18A"``.
    :return: ``["N123G", "P18A"]``.
    """
    return [m.strip() for m in text.split(",") if m.strip()]


def _cmd_primer(args: argparse.Namespace) -> int:
    """Design SDM primers and write them to the output directory."""
    dna = _load_template(args.template)
    mutations = _split_mutation_list(args.mutations)
    for m in mutations:
        parse_mutation(m)  # validate format early

    generator = PrimerGenerator(flank_size_bases=args.flank_size)
    primer_sets = generator.generate_primers(dna, mutations)

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    primer_io.primer_sets_to_json(primer_sets, out_dir / primer_io.PRIMER_JSON_FILENAME)
    primer_io.primer_sets_to_csv(primer_sets, out_dir / primer_io.PRIMER_CSV_FILENAME)

    print(f"Designed {len(primer_sets)} primer set(s) → {out_dir}")
    for ps in primer_sets:
        print(
            f"  {ps.set_id}: FWD {ps.forward_primer} ({ps.forward_tm:.1f}°C)  "
            f"REV {ps.reverse_primer} ({ps.reverse_tm:.1f}°C)"
        )
    return 0


def _cmd_protocol(args: argparse.Namespace) -> int:
    """Plan a mutagenesis protocol and export it."""
    dna = _load_template(args.template)
    variants_path = Path(args.variants)
    with variants_path.open(encoding="utf-8") as handle:
        variant_input = [_split_mutation_list(line) for line in handle if line.strip()]
    if not variant_input:
        print("No variants provided.", file=sys.stderr)
        return 1

    generator = PrimerGenerator(flank_size_bases=args.flank_size)
    all_mutations = [mut for v in variant_input for mut in v]
    for m in all_mutations:
        parse_mutation(m)
    primer_sets = generator.generate_primers(dna, all_mutations)
    primer_dicts = [dict(ps.__dict__) for ps in primer_sets]

    existing_databank: dict[str, str] = {}
    if not args.skip_databank:
        engine = get_engine()
        existing_databank = load_databank(engine)

    mode = "colony_based" if args.colony_based else "standard"
    planner = BuildOrderPlanner(
        variant_input=variant_input,
        max_mutations_per_step=args.max_muts_per_step,
        variant_prefix=args.prefix,
        primer_sets=primer_dicts,
        existing_databank=existing_databank,
        skip_databank=args.skip_databank,
        mode=mode,
    )
    protocol = planner.plan()
    protocol.generated_at = datetime.now(UTC).isoformat()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    result = export_protocol(protocol, out_dir, html=True, pdf=True, json=True)
    print(f"Planned {protocol.reaction_count} reaction(s) across {len(protocol.rounds)} round(s) → {out_dir}")
    print(f"  HTML: {result.html_path}")
    print(f"  PDF:  {result.pdf_path}")
    print(f"  JSON: {result.json_path}")
    return 0


def _cmd_export(args: argparse.Namespace) -> int:
    """Export a protocol from a JSON file."""
    data = json.loads(Path(args.input).read_text(encoding="utf-8"))
    if isinstance(data, dict) and "title" in data:
        protocol = from_dict(data)
    else:
        protocol = Protocol()

    fmt = args.format
    out_dir = Path(args.output_dir)
    # Map each requested format to the file the exporter writes for it.
    wanted = {
        "html": fmt in ("html", "all"),
        "pdf": fmt in ("pdf", "all"),
        "json": fmt in ("json", "all"),
    }
    export_protocol(protocol, out_dir, html=wanted["html"], pdf=wanted["pdf"], json=wanted["json"])
    print(f"Exported protocol → {out_dir}")
    # ``ExportResult.html_path`` holds the *primary* path (which may be the PDF
    # or JSON file when HTML is disabled), so report each format by its own
    # dedicated path rather than the primary one.
    if wanted["html"] and (out_dir / HTML_FILENAME).exists():
        print(f"  HTML: {out_dir / HTML_FILENAME}")
    if wanted["pdf"] and (out_dir / PDF_FILENAME).exists():
        print(f"  PDF:  {out_dir / PDF_FILENAME}")
    if wanted["json"] and (out_dir / JSON_FILENAME).exists():
        print(f"  JSON: {out_dir / JSON_FILENAME}")
    return 0


def _cmd_check_display(_args: argparse.Namespace) -> int:
    """
    Diagnose whether the display can run the PriMut GUI.

    :param _args: the (unused) parsed arguments.
    :return: ``0`` if the display is usable, ``1`` otherwise.
    """
    from primut.gui.display import diagnose_display

    diagnosis = diagnose_display()
    print(diagnosis.message())
    return 0 if diagnosis.usable else 1


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser for the CLI (used after ``--cli``)."""
    parser = argparse.ArgumentParser(description="PriMut — SDM experiment planning (headless CLI)")
    subparsers = parser.add_subparsers(dest="command")

    p_primer = subparsers.add_parser("primer", help="Design SDM primers")
    p_primer.add_argument("--template", required=True, help="WT DNA sequence or FASTA file")
    p_primer.add_argument("--mutations", required=True, help="Mutation list (e.g. 'N123G,P18A')")
    p_primer.add_argument("--output-dir", default=".", help="Output directory")
    p_primer.add_argument("--flank-size", type=int, default=30, help="Flank size in bp")
    p_primer.set_defaults(func=_cmd_primer)

    p_proto = subparsers.add_parser("protocol", help="Plan a mutagenesis protocol")
    p_proto.add_argument("--template", required=True, help="WT DNA sequence or FASTA file")
    p_proto.add_argument("--variants", required=True, help="Variant file (one variant per line)")
    p_proto.add_argument("--prefix", required=True, help="Variant label prefix")
    p_proto.add_argument("--output-dir", default=".", help="Output directory")
    p_proto.add_argument("--max-muts-per-step", type=int, default=1, choices=[1, 2])
    p_proto.add_argument("--skip-databank", action="store_true")
    p_proto.add_argument("--colony-based", action="store_true")
    p_proto.add_argument("--flank-size", type=int, default=30, help="Flank size in bp")
    p_proto.set_defaults(func=_cmd_protocol)

    p_export = subparsers.add_parser("export", help="Export a protocol")
    p_export.add_argument("--input", required=True, help="Protocol JSON file")
    p_export.add_argument("--output-dir", default=".", help="Output directory")
    p_export.add_argument("--format", choices=["html", "pdf", "json", "all"], default="all")
    p_export.set_defaults(func=_cmd_export)

    p_check = subparsers.add_parser(
        "check-display",
        help="Diagnose whether the display can run the PriMut GUI",
    )
    p_check.set_defaults(func=_cmd_check_display)

    return parser


def main(argv: list[str] | None = None) -> int:
    """
    Run PriMut: the GUI by default, the CLI when ``--cli`` is given.

    ``primut`` launches the desktop GUI. ``primut --cli`` (optionally followed by
    a subcommand such as ``primer``/``protocol``/``export``) runs the headless
    command-line interface.

    :param argv: command-line arguments (defaults to ``sys.argv[1:]``).
    :return: the process exit code.
    """
    args = list(sys.argv[1:] if argv is None else argv)
    cli_mode = False
    if "--cli" in args:
        cli_mode = True
        args.remove("--cli")
    if cli_mode:
        return _run_cli(args)
    return launch_gui()


def _run_cli(args: list[str]) -> int:
    """
    Parse and run the headless CLI.

    :param args: the CLI arguments (already without the ``--cli`` flag).
    :return: the process exit code.
    """
    parser = build_parser()
    parsed = parser.parse_args(args)
    if not getattr(parsed, "func", None):
        parser.print_help()
        return 1
    return parsed.func(parsed)


if __name__ == "__main__":
    raise SystemExit(main())
