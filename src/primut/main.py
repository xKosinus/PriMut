"""
PriMut entry point (GUI by default, CLI with ``--cli``).

Running ``primut`` (or ``python -m primut``) launches the ``PySide6`` (Qt 6)
desktop application. Running ``primut --cli`` (or ``primut --cli <command>``)
runs the headless command-line interface for designing primers, planning
mutagenesis protocols, and exporting protocols — without the GUI.
"""

from __future__ import annotations

import argparse
import sys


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
        window = MutagenesisApp()  # startup() already shows the dashboard / wizard dispatch
        window.show()
    except Exception as error:
        print(f"Could not open the PriMut GUI: {error}", file=sys.stderr)
        print("If you are running headless, use `primut --cli` for the command line.", file=sys.stderr)
        return 1
    return qapp.exec()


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
    from primut.cli import (
        cmd_editor_check,
        cmd_plan_amend,
        cmd_plan_create,
        cmd_plan_export,
        cmd_version,
    )

    parser = argparse.ArgumentParser(description="PriMut — SDM experiment planning (headless CLI)")
    subparsers = parser.add_subparsers(dest="command")

    p_plan = subparsers.add_parser("plan", help="Create, amend, and export mutagenesis plans")
    plan_sub = p_plan.add_subparsers(dest="plan_command")

    p_create = plan_sub.add_parser("create", help="Create a planned draft from a plasmid and variants")
    p_create.add_argument("--plasmid", required=True, help="GenBank plasmid file")
    p_create.add_argument("--variants", required=True, help="Variants CSV (label,mutations[,notes])")
    p_create.add_argument("--out", required=True, help="Output protocol JSON path")
    p_create.add_argument("--db", default=None, help="Database path (defaults to ~/.primut/primut.db)")
    p_create.add_argument("--name", default="", help="Plan name (defaults to '<plasmid> plan')")
    p_create.add_argument("--prefix", default="", help="Label prefix for planned constructs")
    p_create.set_defaults(func=cmd_plan_create)

    p_amend = plan_sub.add_parser("amend", help="Amend a plan from a named restart candidate")
    p_amend.add_argument("--plan-id", type=int, required=True, help="Plan id")
    p_amend.add_argument("--restart", required=True, help="Restart candidate label or key")
    p_amend.add_argument("--observed", default="", help="Observed mutations (informational)")
    p_amend.add_argument("--out", required=True, help="Output protocol JSON path")
    p_amend.add_argument("--db", default=None, help="Database path")
    p_amend.add_argument("--reason", default="", help="Amendment reason")
    p_amend.set_defaults(func=cmd_plan_amend)

    p_export = plan_sub.add_parser("export", help="Export a plan's protocol")
    p_export.add_argument("--plan-id", type=int, required=True, help="Plan id")
    p_export.add_argument("--out", required=True, help="Output directory")
    p_export.add_argument(
        "--format",
        action="append",
        choices=["html", "pdf", "json", "csv", "svg"],
        help="Format to export (repeatable; default all)",
    )
    p_export.add_argument("--db", default=None, help="Database path")
    p_export.set_defaults(func=cmd_plan_export)

    p_editor = subparsers.add_parser("editor", help="Plasmid editor utilities")
    editor_sub = p_editor.add_subparsers(dest="editor_command")
    p_check_gb = editor_sub.add_parser("check", help="Load and validate a GenBank file")
    p_check_gb.add_argument("path", help="GenBank file path")
    p_check_gb.set_defaults(func=cmd_editor_check)

    p_version = subparsers.add_parser("version", help="Print the PriMut version")
    p_version.set_defaults(func=cmd_version)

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
    a subcommand such as ``plan export`` or ``editor check``) runs the headless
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
