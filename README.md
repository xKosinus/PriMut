# PriMut

**PriMut** is a tool for planning **site-directed mutagenesis (SDM)** experiments.
It takes a wild-type DNA sequence and a set of target mutations and produces:

- **SDM primer pairs** for each mutation (Kunkel-style overlap-extension, Q5),
- an optimised **build order** that reuses shared intermediate constructs so the
  same mutation is introduced only once, and
- a printable **protocol** (self-contained HTML, PDF, and machine-readable JSON).

PriMut ships a modern, reactive **PySide6 (Qt 6) desktop GUI** and a fully
featured **command-line interface** for headless / scripted use.

> Python 3.13 · built and managed with [`uv`](https://docs.astral.sh/uv/)

---

## Features

- **Primer design** — design forward/reverse SDM primers with flanking regions and
  melting-temperature (Tm) targets for one or many mutations.
- **Build-order optimisation** — a greedy planner reuses existing constructs from
  the variant databank and batches mutations to minimise the number of reactions.
- **SLiCE / Gibson assembly** — design assembly primers with overlapping ends, and
  a plasmid/fragment annotator.
- **Two protocol modes** — *standard* (overnight culture → plasmid isolation →
  template) and *colony-based* (use colonies directly as PCR template).
- **Colourblind-safe GUI** — seven colour schemes (incl. CVD-safe palettes); no
  information is conveyed by colour alone.
- **Headless CLI** — run any workflow without a display; diagnose the display with
  `primut --cli check-display`.

## Architecture overview

The code is organised in three layers under `src/primut/`, kept deliberately
GUI-free and I/O-free where possible so each layer can be tested in isolation:

```
src/primut/
├── core/        # Pure business logic (no GUI, no I/O)
│   ├── sequence.py         # sequence normalisation, Tm, reverse complement
│   ├── mutation.py         # mutation parsing / normalisation
│   ├── alignment.py        # (BioPython-backed) alignment helpers
│   ├── primer_design.py    # SDM primer generation
│   ├── slice_design.py     # SLiCE / Gibson assembly primer design
│   ├── build_order.py      # build-order optimiser (greedy, reuse-based)
│   ├── plasmid_annotate.py # plasmid / fragment annotation
│   ├── graph_svg.py        # pure-string SVG strategy diagrams (GUI-free)
│   └── config.py           # user configuration persistence
├── protocol_model.py       # serialisable Protocol data model (pydantic dataclasses)
├── protocol.py             # export_protocol() -> HTML / PDF / JSON
├── protocol_html.py        # self-contained HTML renderer
├── protocol_pdf.py         # PDF renderer (reportlab)
├── io/          # I/O layer (file + SQLite persistence)
│   ├── fasta.py            # FASTA reading / writing
│   ├── primer_io.py        # primer set JSON / CSV
│   ├── databank_io.py      # variant databank load / save
│   ├── wt_io.py            # wild-type sequence persistence
│   └── db.py               # SQLModel engine / session
├── gui/         # PySide6 (Qt 6) desktop GUI
│   ├── app.py              # QMainWindow, navigation, background workers
│   ├── theme.py            # colour schemes, CVD simulation, QSS
│   ├── widgets.py          # Worker, SvgImageWidget, WrappingLabel, …
│   ├── display.py          # pre-flight Qt display diagnosis
│   ├── dialogs.py          # modal dialogs
│   └── pages/              # one page per task (selection, input, primer, …)
└── main.py      # entry point: GUI by default, `--cli` for the command line
```

**Data flow:** `io` reads the WT sequence + target mutations → `core.primer_design`
builds primer sets → `core.build_order` plans the protocol into a
`Protocol` model → `protocol` renders it to HTML/PDF/JSON. The GUI and the CLI are
thin front-ends over the same core + model + exporters.

A full module diagram and data-flow description live in
[`docs/development/PriMut_architecture.md`](docs/development/PriMut_architecture.md).

## Installation

The project is managed with `uv`. From the repository root:

```bash
uv sync            # install runtime + dev dependencies into .venv
```

To install the package (editable) for use:

```bash
uv sync --all-extras
```

> **Python 3.13** is required (`requires-python == "3.13.*"`).

## Usage

### Command line

`primut` with no arguments opens the GUI; `primut --cli <command>` runs the headless
CLI.

```bash
# Design SDM primers
primut --cli primer --template wt.fasta --mutations "N123G,L58A" --output-dir out/

# Plan a full mutagenesis protocol (exports HTML + PDF + JSON)
primut --cli protocol \
    --template wt.fasta \
    --variants variants.txt \
    --prefix "3FCR-4M-" \
    --skip-databank \
    --output-dir out/

# Re-export a protocol from its JSON
primut --cli export --input out/protocol_data.json --output-dir out/ --format all

# Diagnose whether a display is available for the GUI
primut --cli check-display
```

### GUI

```bash
primut                 # or: python -m primut
```

The GUI opens on a **Plans dashboard** listing recent mutagenesis plans with
their status and step progress. With an empty database it opens the **New Plan
wizard** (base sequence → target CDS → mutations → review) and saves a draft plan.

See [docs/usage.md](docs/usage.md) for details.

## Development

```bash
uv sync --group dev          # install dev tools (ruff, zuban, pytest)
uv run ruff check src/primut/ tests/
uv run ruff format src/primut/ tests/
uv run zuban check src/primut tests
uv run pytest                # runs the full suite with coverage
uv build                     # build wheel + sdist into dist/
```

See [docs/installation.md](docs/installation.md) for a full development setup.

## License

GNU General Public License v3 — see [`pyproject.toml`](pyproject.toml).
