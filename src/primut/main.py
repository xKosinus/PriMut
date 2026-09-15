"""
PriMut command-line interface.

A headless entry point for designing primers, planning mutagenesis protocols,
and exporting protocols — without the GUI.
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
from primut.protocol import export_protocol
from primut.protocol_model import Protocol, from_dict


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
    result = export_protocol(
        protocol,
        args.output_dir,
        html=fmt in ("html", "all"),
        pdf=fmt in ("pdf", "all"),
        json=fmt in ("json", "all"),
    )
    print(f"Exported protocol → {args.output_dir}")
    if result.html_path and result.html_path.exists():
        print(f"  HTML: {result.html_path}")
    if result.pdf_path and result.pdf_path.exists():
        print(f"  PDF:  {result.pdf_path}")
    if result.json_path and result.json_path.exists():
        print(f"  JSON: {result.json_path}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser for the CLI."""
    parser = argparse.ArgumentParser(description="PriMut — SDM experiment planning")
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

    return parser


def main(argv: list[str] | None = None) -> int:
    """
    Run the CLI.

    :param argv: command-line arguments (defaults to ``sys.argv[1:]``).
    :return: the process exit code.
    """
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 1
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
