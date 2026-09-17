# PriMut Architecture

This document describes the module structure, the layering rules, and the data flow
of PriMut. For the high-level overview and quick-start, see the
[README](../../README.md).

## Layering rules

PriMut is organised in three layers under `src/primut/`. The rules that keep the
code testable are:

1. **`core/` is pure.** It contains business logic with **no GUI, no I/O, and no
   SQLite**. Functions take plain values (strings, dataclasses) and return plain
   values, so they can be unit-tested without a display or a database.
2. **The `protocol` model + exporters are serialisation.** `Protocol` (a pydantic
   dataclass) is the canonical in-memory representation of a planned experiment.
   `protocol.py` renders it to HTML/PDF/JSON. These depend only on `core` and
   standard libraries (+ `reportlab` for PDF).
3. **`io/` handles persistence.** FASTA, primer sets, the variant databank, and the
   wild-type sequence are read/written here. It is the only layer that touches
   files and the SQLite database.
4. **`gui/` and the CLI are thin front-ends.** They call into `core` + the model +
   exporters. Neither contains domain logic.

Dependency direction (arrows point to what is *used*):

```
gui/ ─────────┐
              ├──► core/ ──► sequence / mutation / alignment (pure)
CLI (main.py) ┤
              └──► protocol_model + protocol (exporters)
io/ ──► core/  (I/O reads sequences, core designs primers)
```

`core/` never imports from `gui/`, `io/`, or the exporters. `gui/` never imports
from `io/` directly for domain data — it goes through the same entry points as the
CLI.

## Module map

```
src/primut/
├── core/                     # Pure business logic
│   ├── sequence.py           # Tm, GC content, reverse complement, translation
│   ├── mutation.py           # Mutation parse/normalise/validate, variant keys
│   ├── alignment.py          # BioPython pairwise alignment, find mutations
│   ├── primer_design.py      # PrimerGenerator -> PrimerSet (SDM primers)
│   ├── slice_design.py       # SLiCEPrimerDesigner (Gibson/SLiCE assembly)
│   ├── build_order.py        # BuildOrderPlanner (greedy, reuse-based)
│   ├── plasmid_annotate.py   # PlasmidAnnotator (feature annotation)
│   ├── graph_svg.py          # Pure-string SVG diagrams (GUI-free, no Qt)
│   └── config.py             # Config / ConfigManager (user settings)
├── protocol_model.py         # Protocol, Reaction, ProtocolMode (pydantic dataclasses)
├── protocol.py               # export_protocol() -> HTML / PDF / JSON
├── protocol_html.py          # Self-contained HTML renderer
├── protocol_pdf.py           # PDF renderer (reportlab)
├── io/                       # I/O + persistence
│   ├── fasta.py              # read_fasta_first, FASTA write
│   ├── primer_io.py          # primer sets -> JSON / CSV
│   ├── databank_io.py        # variant databank load/save (SQLite via db)
│   ├── wt_io.py              # wild-type sequence persistence
│   └── db.py                 # SQLModel engine / session
├── gui/                      # PySide6 (Qt 6) desktop GUI
│   ├── app.py                # MutagenesisApp (QMainWindow), navigation, workers
│   ├── theme.py              # colour schemes, CVD simulation, QSS, DPI scaling
│   ├── widgets.py            # Worker, SvgImageWidget, WrappingLabel, …
│   ├── display.py            # pre-flight Qt display diagnosis
│   ├── dialogs.py            # modal dialogs
│   └── pages/                # one page per task
│       ├── selection_page.py # home page, clickable strategy diagrams
│       ├── input_page.py     # sequence + mutation input
│       ├── primer_page.py    # primer design
│       ├── slice_page.py     # SLiCE assembly design (Tm sliders)
│       ├── protocol_page.py  # build order + protocol preview
│       ├── databank_page.py  # variant databank
│       └── …                 # mutation extractor / protein / settings pages
└── main.py                   # entry point: GUI default, `--cli` for command line
```

## Data flow (CLI: `protocol`)

```
 wt.fasta ──► io.fasta.read_fasta_first ──► WT sequence (str)
 variants.txt ──► core.mutation.parse_mutation ──► [Mutation] per variant
                                                        │
                    ┌───────────────────────────────────┘
                    ▼
      core.primer_design.PrimerGenerator  (per reaction: FWD/REV + Tm)
                    │
                    ▼
      core.build_order.BuildOrderPlanner
        • reuses constructs already in the variant databank (io.databank_io)
        • batches mutations (max-muts-per-step)
        • emits an ordered list of Reactions grouped into rounds
                    │
                    ▼
      protocol_model.Protocol  (title, rounds, reactions, mode)
                    │
                    ▼
      protocol.export_protocol -> protocol_html / protocol_pdf / to_json
                    │
                    ▼
      out/mutagenesis_protocol.{html,pdf} + protocol_data.json
```

The **GUI** performs the same pipeline but runs the heavy steps on a background
`Worker` (a `QThread`-backed QObject) so the UI stays responsive, and renders the
intermediate primer sets and the final protocol as interactive SVG diagrams and
tables.

## Build-order optimisation

`BuildOrderPlanner` minimises the number of reactions by **reusing constructs**:

1. Each existing construct (the wild type plus any variant in the databank) is
   keyed by its sorted set of mutations (`core.mutation.variant_key`).
2. The planner greedily picks, for each target variant, the existing construct
   that shares the most of its mutations and adds the remainder in as few reactions
   as allowed by `max-muts-per-step`.
3. Mutations that are close together on the sequence are merged into a single
   primer pair (`core.mutation.merge_close_mutations`).
4. Each round's output is the set of new constructs available to the next round.

Two target variants that share **no** mutations are never merged — they each need
their own reaction from the wild type (see the "no shared mutations" test).

## Protocol modes

`Protocol` has a `ProtocolMode`:

- **STANDARD** — each round is: overnight culture → plasmid isolation → template.
- **COLONY_BASED** — colonies are used directly as PCR template, so the isolation
  step is omitted. The mode is a first-class field on `Protocol` and is preserved
  through `to_dict` / `from_dict` and all exporters.

## Colour and accessibility

The GUI's theming (`gui/theme.py`) provides seven colour schemes, several of which
are **CVD-safe**. `validate_palette` enforces that the colour contrast between
palette entries clears a threshold (10.0) so that **no information is conveyed by
colour alone** — each series is additionally distinguished by shape / line style /
label in the SVG diagrams (`core/graph_svg.py`, which is pure-stdlib and testable
without Qt).

## GUI responsiveness

Fonts, paddings, and the sidebar width scale with the display DPI
(`theme.base_font_size()` and `theme.scale_factor()`). `WrappingLabel` overrides
`sizeHint` to report the correct wrapped height at the current width, so text is
never clipped on small screens. `SvgImageWidget` re-renders its SVG on resize so
diagrams scale with the window.

## Testing

The test suite (`tests/`) covers all three layers. GUI tests run headless via
`QT_QPA_PLATFORM=offscreen` (set in `tests/conftest.py`) and assert on widget
geometry and behaviour rather than pixel output. `core/` and the exporters are
tested with plain pytest, with no display required.
