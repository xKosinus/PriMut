# PriMut — Software Specification

**PriMut** (Primer + Mutagenesis) is an open-source, Python-based desktop application for planning **Site-Directed Mutagenesis (SDM)** experiments in the context of **machine-learning-guided protein engineering** and combinatorial mutagenesis campaigns. It designs primers from a wild-type DNA sequence and a set of amino-acid mutations, plans a stepwise mutagenesis protocol that reuses intermediate variants to minimise the total number of reactions, and produces printable protocols, primer lists, and barcode label sheets.

PriMut addresses a practical gap in the protein-engineering workflow: while several tools exist for individual primer design (SDM-Assist, HTP-OligoDesigner, Golden Mutagenesis, Mutation Maker), none provides support for the broader planning workflow of a multi-variant mutagenesis project — build-order optimisation, reuse of existing variants as templates, and tracking of which constructs have already been generated.

- **License:** GPL-3.0 · **Author:** Konstantin Weigmann and Mark Doerr
- **Runtime:** Python 3, `customtkinter` (GUI), `primer3-py` (Tm); PDF output via a pure-standard-library writer (no `reportlab`)
- **Repository:** https://github.com/xKosinus/PriMut

---

## 1. Core Functionality

| Capability | Implemented in |
|---|---|
| **SDM primer design** — turn a WT DNA sequence + mutation list into forward/reverse primers with balanced Tm (~68 °C), optimal overlap, GC checks; supports 1 or 2 primer pairs per reaction; user-defined codon specification | [`PrimerGenerator`](PriMut_split/primer_core.py:207) |
| **Stepwise protocol planning (build-order optimisation)** — greedy search identifies shared intermediate constructs across target variants, reuses databank variants as starting templates, minimises total mutagenesis reactions | [`MutagenesisProtocol`](PriMut_split/primer_core.py:861) |
| **SLiCE / Gibson assembly primers** — design primers + overlaps for fragment assembly (circular or linear) | [`SLiCEPrimerDesigner`](PriMut_split/primer_core.py:628) |
| **Plasmid annotation** — auto-detect promoter/terminator/restriction/ori/marker features by regex | [`PlasmidAnnotator`](PriMut_split/primer_core.py:807) |
| **Protein utilities** — DNA→protein translation, mutation extraction from aligned FASTA (Needleman–Wunsch), 1/3-letter/FASTA formatting | [`format_protein_sequence`](PriMut_split/primer_core.py:1393), [`find_mutations_from_alignment`](PriMut_split/primer_core.py:1464) |
| **Multi-format protocol export** (HTML primary, PDF, JSON) — HTML is the primary self-contained deliverable; PDF is produced by a pure-standard-library writer (no `reportlab`); JSON is machine-readable | [`export_protocol`](src/primut/protocol.py:51), [`Protocol`](src/primut/protocol_model.py:139) |
| **Herma 10900 barcode labels** | [`LabelPrintingSystem`](PriMut_split/primer_core.py:1296) |
| **Persistent variant databank** + undo, GUI-browsable, editable, deletable; supports cross-project reuse of variants | [`ConfigManager`](PriMut_split/primer_core.py:1354), [`primer_io`](PriMut_split/primer_io.py:1) |
| **Colony-based mutagenesis protocol** — alternative protocol using bacterial colonies directly as PCR template, eliminating overnight culture + plasmid isolation (saves one working day per round) | [`MutagenesisProtocol`](PriMut_split/primer_core.py:861) |
| **Template validation** — sequence length mod-3 check, start/stop codon position verification, mutation-vs-WT residue matching, first-codon confirmation | [`primer_core.py`](PriMut_split/primer_core.py:1) |
| **Primer export** — sequences, Tm, GC content, length exported as CSV/JSON; copyable from GUI | [`primer_io`](PriMut_split/primer_io.py:1) |

### Key design parameters ([`PrimerGenerator`](PriMut_split/primer_core.py:215))
- Min primer length **30 nt**, min 3′ extension **15 nt**
- Target Tm **68 °C** (floor 55 °C), max forward/reverse Tm diff **3 °C**
- Close mutations merged within **21 nt**; a primer carries at most **6** nt changes
- GC: optimal **40–60 %**, acceptable **60–70 %**, warn otherwise
- primer3 is validated at import ([`primer_core.py:28`](PriMut_split/primer_core.py:28)); if broken, Tm returns `0.0` and the GUI shows a warning banner

---

## 2. User Input & Template Validation

### 2.1 Required inputs
PriMut expects three inputs to begin a mutagenesis project:

| Input | Description |
|---|---|
| **DNA template sequence** | Full coding sequence **including the stop codon**, plus flanking regions of exactly **30 bp** upstream and downstream of the CDS. |
| **Target variant list** | Variants notated in single-letter mutation format (e.g. `N123G, P18A, L58A`). Alternatively, protein sequences in a FASTA file — mutations are extracted automatically via pairwise Needleman–Wunsch alignment against the template. |
| **User-defined label** | A short identifier prefix used to generate unique construct IDs (e.g. `3FCR-4M-001`) across the protocol and databank. |

### 2.2 Template validation
Before primer design begins, the software performs the following checks:
- Sequence length is a multiple of **3**
- **Start codon** (ATG) present at the expected position
- **Stop codon** present at the expected position (end of CDS)
- Each specified mutation **matches the wild-type residue** encoded at that position
- User confirms whether the **first codon** of the CDS is correct

### 2.3 Template storage
For convenience, template sequences can be **stored inside PriMut** and re-called or deleted at any time (managed via [`wildtype_sequences.json`](PriMut_split/primer_io.py:1)).

### 2.4 Reaction mode
- **Default:** one primer pair per mutagenesis reaction
- **Optional:** two primer pairs per reaction (reduces the number of reactions for small mutation sets)

### 2.5 Codon specification
The user may override the default codon assignment for any mutation, allowing control over the resulting DNA sequence (e.g. to avoid restriction sites or optimise codon usage).

---

## 3. Primer Design Details

The automated primer design is based on experience from manually designing over 150 partially overlapping primer pairs (QuickChange protocol with 3′-end extensions to overcome primer dimerisation and low amplification efficiency, while retaining intracellular circularisation via homologous sites).

### 3.1 Mutation merging
Mutations located within **21 nucleotides** of each other are merged into a single primer pair. If a merged group would introduce **more than 6 nucleotide changes**, it is split into two primers to avoid compromising primer performance.

### 3.2 Overlap selection (multi-criteria scoring)
For each mutation group, an overlap sequence of up to **15 nucleotides** is selected by a scoring algorithm that simultaneously:
1. Maximises the number of mutations included within the overlap
2. Ensures adequate flanking sequence on both sides (minimum **4 nt**, hard cutoff **2 nt**)
3. Penalises mutations falling outside the overlap region
4. Minimises deviation from a target Tm of **68 °C**

If the 15 nt overlap cannot satisfy flank constraints, the algorithm allows extensions of up to **2 additional nucleotides** before falling back to a centred overlap. The reverse primer is the reverse complement of the overlap.

### 3.3 Iterative extension
Forward and reverse extensions are added **one base at a time** until both primers reach the target Tm with a difference of ≤ **3 °C**, constrained to:
- Maximum primer length: **45 nt**
- Minimum primer length: **30 nt**

### 3.4 Multi-step builds
When a variant requires multiple sequential primer sets, each subsequent primer is designed on the **already-mutated sequence** from the previous step (not the wild-type), ensuring no reverse mutation occurs throughout multi-step builds. Melting temperatures are calculated using the **nearest-neighbour method** via `primer3-py`.

---

## 4. Build Order Optimisation

A key feature of PriMut is determining an efficient **sequential build order** across a set of target variants:

1. **Shared-mutation identification** — the software identifies mutations common to multiple target variants
2. **Greedy search for intermediate constructs** — intermediate variants that can serve as templates for multiple downstream variants are identified, reducing total reactions compared to generating each variant independently from the wild-type
3. **Databank reuse** — variants already present in the local database are detected and either:
   - **Excluded** from planning (if they match a final target, eliminating re-synthesis), or
   - **Offered as starting templates** (if they are a subset of a target's mutations, reducing steps)
4. **Default template** — when no existing database variant is a suitable starting point, the wild-type sequence is used

### 4.1 Example
For a 20-variant combinatorial library (10 positions × 4 mutations each), a naive sequential workflow requires **80 reactions**. PriMut's optimisation reduces this to **46 reactions** by identifying shared intermediates and organising builds into 4 sequential rounds (4 → 8 → 12 → 20 constructs).

---

## 5. Variant Database

All constructs generated by PriMut are stored in a **local JSON-based variant database** (`protocols/variant_databank.json`). Each entry records:
- A unique construct identifier (user-defined label + numeric suffix)
- The mutations relative to the wild-type
- The resulting DNA sequence

### 5.1 Cross-project reuse
At the start of a new project, PriMut queries the database to identify existing variants matching the new targets — either as final variants (no re-synthesis needed) or as intermediate templates (reducing steps). This supports the iterative nature of machine-learning-guided engineering campaigns where successive prediction rounds target overlapping mutation sets.

### 5.2 GUI management
The database can be browsed directly within the GUI to:
- Search for specific mutations or a certain number of mutations
- **Edit** individual entries
- **Delete** entries if needed

---

## 6. Documentation & Output

PriMut generates several output files, all saved to a **user-defined directory** specified at the start of the session:

| Output | Format | Description |
|---|---|---|
| **Main protocol** | **HTML** (primary) | Self-contained, print-ready document organised by round. For each step: parent template, mutations introduced, resulting construct ID. Opens in any browser with no network connection; can be printed to PDF directly via the browser's native print dialog. Usable directly at the bench. |
| **Protocol PDF** | PDF | Produced by a **pure-standard-library PDF writer** bundled in the package (no `reportlab`, no browser required). Renders the same [`Protocol`](src/primut/protocol_model.py:139) model as the HTML, so both outputs always agree. A4 pages, multi-page with automatic page breaks, built-in Helvetica/Courier base-14 fonts. |
| **Protocol data** | JSON | Machine-readable protocol structure for downstream processing. |
| **Label sheet** | PDF | Herma 10900 adhesive labels pre-filled with construct identifiers, generated from selected database entries. |
| **Primer list** | CSV, JSON, TXT | Primer sequences, Tm, GC content, length. Also copyable directly from the GUI. |

### 6.1 Output strategy

All protocol outputs are rendered from a **single serialisable data model** ([`Protocol`](src/primut/protocol_model.py:139) in [`protocol_model.py`](src/primut/protocol_model.py:1)) so that HTML, PDF, and JSON are always consistent with each other. The public entry point is [`export_protocol`](src/primut/protocol.py:51), which:

- writes **HTML first** (the primary deliverable) to `mutagenesis_protocol.html`,
- optionally writes **PDF** to `mutagenesis_protocol.pdf` (via the bundled stdlib PDF writer in [`protocol_pdf.py`](src/primut/protocol_pdf.py:1)),
- optionally writes **JSON** to `protocol_data.json`,
- creates the output directory if it does not exist,
- returns an [`ExportResult`](src/primut/protocol.py:37) describing the written file paths.

Each format can be independently enabled or disabled (e.g. HTML-only for quick sharing, or PDF+JSON for archiving). When HTML is disabled, the first enabled non-HTML output is reported as the primary path.

The HTML document is **fully self-contained**: all CSS is inlined (no external stylesheets, no JavaScript, no web fonts), making it trivially diffable, version-controllable, and printable from any browser.

---

## 7. Colony-Based Mutagenesis Protocol

In the traditional SDM workflow, after transformation, clones must be selected, inoculated into overnight cultures, and plasmids isolated (≈ **2 additional days**) before the construct is available as template for the next mutagenesis round. This is inherently rate-limiting for sequential multi-mutation builds.

PriMut provides an **alternative colony-based protocol** that uses bacterial colonies **directly as PCR template** for whole-plasmid amplification, replacing the plasmid isolation step entirely:

- Based on colony-PCR, a well-established analytical technique
- Preliminary experiments with **Q5 polymerase** showed no visible difference in amplification efficiency compared to purified plasmid template
- **Saves one full working day** per mutagenesis round
- Reduces the risk of sample mix-ups from handling additional tubes/culture vessels

The GUI allows the user to select which protocol variant (standard vs. colony-based) to include in the generated PDF.

---

## 8. Architecture

The active codebase lives under [`src/primut/`](src/primut/) (src layout, importable after `uv sync`). The protocol output subsystem is split into four focused modules with a clear separation of concerns:

| Module | Responsibility |
|---|---|
| [`protocol_model.py`](src/primut/protocol_model.py:1) | Pure, serialisable data model — [`Protocol`](src/primut/protocol_model.py:139), [`ProtocolRound`](src/primut/protocol_model.py:126), [`ProtocolStep`](src/primut/protocol_model.py:111), [`Variant`](src/primut/protocol_model.py:77), [`ExistingVariant`](src/primut/protocol_model.py:98). GUI-free and I/O-free; the **single source of truth** from which every output format is rendered. |
| [`protocol_html.py`](src/primut/protocol_html.py:1) | Self-contained HTML exporter — [`render_html`](src/primut/protocol_html.py:163) produces a single HTML file with all CSS inlined (no external resources, no JavaScript, no web fonts). |
| [`protocol_pdf.py`](src/primut/protocol_pdf.py:1) | Pure-standard-library PDF writer — [`render_pdf`](src/primut/protocol_pdf.py:256) produces a valid PDF 1.4 file with multi-page support, automatic page breaks, and built-in base-14 fonts (Helvetica, Courier). No third-party dependencies. |
| [`protocol.py`](src/primut/protocol.py:1) | Public facade — [`export_protocol`](src/primut/protocol.py:51) is the single entry point that writes HTML, PDF, and JSON from the same model. |

The legacy `PriMut_split/` trio (`primer_core.py`, `primer_io.py`, `primer_gui.py`) and the single-file [`primer_windows.py`](src/PriMut_old/primer_windows.py:1) are preserved for reference.

### Output files
- `mutagenesis_protocol.html` (primary), `mutagenesis_protocol.pdf`, `protocol_data.json`
- `primer_list.{csv,txt,json}`, `primer_temp.csv` (editable temp), `slice_primers.csv`
- `protocols/variant_databank.json`, `wildtype_sequences.json`
- Herma 10900 label PDF

---

## 9. Modern, `uv`-Based Build & Packaging

The current [`MutagenesisDesigner.spec`](PriMut_split/MutagenesisDesigner.spec:1) hard-codes PyInstaller data/binary collection. A modern setup replaces ad-hoc environment management with [`uv`](https://github.com/astral-sh/uv) + a `pyproject.toml`:

### 9.1 Project manifest (`pyproject.toml`)
```toml
[project]
name = "primut"
version = "1.0.0"
description = "SDM primer design, protocol planning, and variant management"
requires-python = ">=3.10"
dependencies = [
    "primer3-py>=2.0",
    "customtkinter>=5.2",
]

[project.optional-dependencies]
dev = ["pyinstaller>=6.0", "pytest"]

[build-system]
requires = ["hatchling"]
build-backend = "hatchling.build"
```

### 9.2 Environment & dependency management (replaces manual venv/pip)
```bash
uv init                # or: uv add primer3-py customtkinter
uv sync                # create .venv + resolve & install pinned deps (uv.lock)
uv run python PriMut_split/primer_gui.py   # run the app
uv run pytest          # run tests in the locked env
```

### 9.3 Build the standalone executable
`uv` manages the interpreter + deps; the bundler still produces the binary. Drive PyInstaller (or Nuitka) from inside the `uv` environment instead of a hand-maintained spec:

```bash
uv add --dev pyinstaller
uv run pyinstaller --noconsole --onefile \
    --name MutagenesisDesigner \
    --icon PriMut_split/primut.ico \
    --add-data "customtkinter/assets:customtkinter/assets" \
    PriMut_split/primer_gui.py
# → dist/MutagenesisDesigner(.exe)
```

Because `uv sync` guarantees the exact locked versions, the fragile `collect_data_files` / `collect_submodules` blocks in the `.spec` become largely unnecessary — PyInstaller's import hooking picks them up from the resolved environment.

### 9.4 Alternatives to PyInstaller (all `uv`-driven)
| Tool | Command | Notes |
|---|---|---|
| **PyInstaller** | `uv run pyinstaller …` | Drop-in replacement for the current `.spec`; best C-extension support (primer3). |
| **Nuitka** | `uv run nuitka --standalone --onefile --windows-icon-from-ico=primut.ico primer_gui.py` | Compiles to C → smaller, faster binary; good for primer3's compiled core. |
| **`uv build` + PEX/shiv** | `uv build` → wheel; `shiv`/`pex` → runnable `.pex` | No separate installer; needs a Python on the target (less ideal for end-users). |

**Recommended path:** keep **PyInstaller** (lowest risk for the primer3 native lib + customtkinter assets) but migrate all dependency/environment handling to `uv` + `pyproject.toml` + `uv.lock`, and invoke it via `uv run`. Add a `Makefile`/`justfile` target (`just build`) wrapping the `uv run pyinstaller …` line so builds are reproducible without a hand-edited spec.
