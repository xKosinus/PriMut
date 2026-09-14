# PriMut — Detailed Implementation Plan

**Status:** Draft · **Target:** Python 3.13 · **Runtime:** `customtkinter` GUI + `primer3-py` + pure-stdlib PDF writer

---

## 0. Executive Summary

This plan translates the PriMut software specification into a concrete, phased implementation roadmap for the new `src/primut/` package. The legacy code in `src/PriMut_old/` is treated as a **reference implementation only** — it must not be imported or copied directly. The new architecture is designed for testability, type-safety, and clean separation of concerns.

The plan is organised into **seven phases**, each with concrete tasks, deliverables, and acceptance criteria. Phases 1–4 produce a fully functional CLI-level core library with no GUI dependency. Phases 5–6 build the `customtkinter` desktop application on top of that core. Phase 7 covers packaging, CI/CD, and release.

### Key architectural decisions

| Decision | Rationale |
|---|---|
| **Strict layering: core → protocol → io → gui** | The core (sequence math, primer design, build-order optimisation) is pure Python with no I/O, no GUI, no third-party dependencies beyond `primer3-py`. The protocol layer is a serialisable data model + exporters. The I/O layer handles file persistence. The GUI layer is thin presentation. |
| **Protocol model is the single source of truth** | HTML, PDF, and JSON are all rendered from the same `Protocol` dataclass. This guarantees cross-format consistency (already proven in the legacy `protocol_model.py`). |
| **`primer3-py` is the only hard runtime dependency** | The stdlib PDF writer eliminates `reportlab`. `customtkinter` is the only GUI dependency. This keeps the dependency tree minimal. |
| **`dataclass` + `slots` for all data structures** | Immutable-by-convention value objects for variants, primers, protocol steps. Fast, type-safe, serialisable. |
| **`mypy` strict mode, `ruff` linting** | Enforced in CI. The plan includes explicit typing tasks for every new module. |

### Module map (new `src/primut/`)

```
src/primut/
├── __init__.py              # Package exports, __version__
├── main.py                  # CLI entry point (argparse / typer)
│
│  ── CORE (pure logic, no I/O, no GUI) ──
├── core/
│   ├── __init__.py
│   ├── sequence.py          # Genetic code, DNA↔protein, reverse complement, GC, Tm
│   ├── mutation.py          # Mutation parsing, validation, grouping, splitting
│   ├── primer_design.py     # PrimerGenerator: overlap scoring, iterative extension
│   ├── slice_design.py      # SLiCEPrimerDesigner: fragment assembly primers
│   ├── plasmid_annotate.py  # PlasmidAnnotator: regex feature detection
│   ├── build_order.py       # MutagenesisProtocol: greedy build-order optimisation
│   ├── alignment.py         # Needleman-Wunsch, mutation extraction from FASTA
│   └── config.py            # ConfigManager: persistent key-value settings
│
│  ── PROTOCOL (serialisable model + exporters) ──
├── protocol_model.py        # Protocol, ProtocolRound, ProtocolStep, Variant, ExistingVariant
├── protocol_html.py         # Self-contained HTML exporter
├── protocol_pdf.py          # Pure-stdlib PDF writer (PDF 1.4, base-14 fonts)
├── protocol.py              # export_protocol() facade
│
│  ── I/O (file persistence) ──
├── io/
│   ├── __init__.py
│   ├── primer_io.py         # Primer CSV/TXT/JSON read/write, SLiCE CSV
│   ├── databank_io.py       # Variant databank JSON persistence + undo
│   ├── wt_io.py             # Wildtype sequence store JSON persistence
│   └── fasta.py             # FASTA parser
│
│  ── LABELS ──
├── labels.py                # Herma 10900 barcode label PDF generation
│
│  ── GUI (customtkinter) ──
├── gui/
│   ├── __init__.py
│   ├── app.py               # MutagenesisApp: main window, navigation, config
│   ├── widgets.py           # Shared widgets (ScrollableFrame, PlaceholderTextbox, etc.)
│   ├── pages/
│   │   ├── __init__.py
│   │   ├── input_page.py    # User Input: DNA, mutations, parameters, workflow trigger
│   │   ├── databank_page.py # Variant Databank: browse, search, edit, delete
│   │   ├── wt_protein_page.py   # Wildtype Protein display
│   │   ├── variant_protein_page.py  # Variant Protein display
│   │   ├── protocol_page.py   # Protocol Results display
│   │   ├── primer_page.py     # Primer list display + editor
│   │   ├── mutation_extractor_page.py  # FASTA → mutation extraction
│   │   ├── mutation_failure_page.py    # Mutation Eraser / repair protocol
│   │   └── slice_page.py      # SLiCE Assembly Designer
│   └── dialogs.py           # Toplevel dialogs (sequence manager, label picker, variant editor)
│
│  ── DATA ──
└── data/
    └── (embedded test sequences, if needed)
```

---

## Phase 1 — Project Scaffolding & Core Sequence Utilities

**Goal:** Establish the new package structure, dependency management, and the foundational sequence/mutation utilities that every other module depends on.

### 1.1 Package structure

- [ ] Create `src/primut/core/` with `__init__.py`
- [ ] Create `src/primut/io/` with `__init__.py`
- [ ] Create `src/primut/gui/` with `__init__.py` and `src/primut/gui/pages/` with `__init__.py`
- [ ] Create `src/primut/data/` (placeholder)
- [ ] Update `src/primut/__init__.py` to export the public API surface (see §1.6)
- [ ] Remove or stub `src/primut/main.py` placeholder (`add` function) — will be replaced in Phase 7
- [ ] Remove or stub `src/primut/logger.py` — the current logger is misconfigured (wrong project name, writes to a fixed filename). Replace with a minimal `logging` setup or remove if unused.
- [ ] Remove or stub `src/primut/primut_impl.py` and `src/primut/primut_interface.py` — these are template boilerplate (GreeterInterface) not related to PriMut.

### 1.2 `pyproject.toml` updates

- [ ] Add `primer3-py` to `[project] dependencies`
- [ ] Add `customtkinter` to `[project] dependencies` (GUI is a core feature, not optional)
- [ ] Verify `requires-python = "==3.13.*"` is correct (matches spec: Python 3.13)
- [ ] Add `[tool.uv]` section if needed for uv-specific build configuration
- [ ] Verify `[build-system]` uses `uv_build` (already configured)

### 1.3 `src/primut/core/sequence.py`

**Responsibility:** Genetic code tables, DNA→protein translation, reverse complement, GC content, Tm calculation (primer3-backed), codon lookup.

**Functions to implement (adapted from legacy `primer_core.py`, rewritten with full type annotations):**

| Function | Signature | Notes |
|---|---|---|
| `GENETIC_CODE` | `dict[str, str]` | Codon → amino acid (1-letter). Module-level constant. |
| `AMINO_ACID_MAP` | `dict[str, str]` | 1-letter → 3-letter amino acid name. |
| `STOP_CODONS` | `frozenset[str]` | `{"TAA", "TAG", "TGA"}` |
| `aa_to_codons()` | `def aa_to_codons() -> dict[str, list[str]]` | Reverse codon table. Built once at import or as a cached property. |
| `reverse_complement(seq: str) -> str` | | Handle upper/lower case. Translate table for speed. |
| `translate_dna_to_protein(dna: str) -> str` | | Stop at first stop codon. Unknown codons → `'X'`. |
| `get_three_letter_code(aa: str) -> str` | | 1-letter → 3-letter. |
| `calculate_tm(seq: str) -> float` | | `primer3.calc_tm()`, returns `0.0` if primer3 broken. |
| `calculate_gc_content(seq: str) -> float` | | GC %, 0–100, 1 decimal. |
| `check_gc_content(seq: str) -> tuple[float, str, str]` | | Returns `(gc, status, warning)`. Status: `"optimal"`, `"acceptable"`, `"warning"`. |
| `primer3_available() -> bool` | | Module-level flag, checked once at import. |

**Implementation details:**

- `_PRIMER3_OK: bool` — validated at import time by calling `primer3.calc_tm()` on a known sequence. If it fails or returns ≤ 10.0, set to `False`.
- `calculate_tm()` returns `0.0` when `_PRIMER3_OK` is `False` or the sequence is empty.
- Use `str.maketrans()` for `reverse_complement` for performance.
- All functions are pure — no I/O, no globals mutated.

**Acceptance criteria:**
- [ ] `uv run ruff check src/primut/core/sequence.py` passes
- [ ] `uv run mypy src/primut/core/sequence.py` passes
- [ ] Unit tests cover: all 64 codons, reverse complement round-trip, GC content edge cases (all-A, all-GC, empty), Tm with/without primer3 (mock), translation with stop codon, unknown codon → `X`

### 1.4 `src/primut/core/mutation.py`

**Responsibility:** Mutation string parsing, validation against a WT sequence, mutation grouping (merge close mutations), splitting (max nt changes).

**Functions:**

| Function | Signature | Notes |
|---|---|---|
| `parse_mutation(mut: str) -> tuple[str, int, str]` | | `"A123B"` → `("A", 123, "B")`. Raises `ValueError` on bad format. |
| `mutation_position(mut: str) -> int` | | Extract numeric position for sorting. |
| `natural_sort_key(text: str) -> list[str | int]` | | Alphanumeric sort key. |
| `normalize_mutations(mutations: list[str]) -> list[str]` | | Sort by position. |
| `variant_key(mutations: list[str]) -> str` | | Canonical, order-insensitive key. |
| `validate_mutation(mut: str, wt_aa: str) -> None` | | Raise `ValueError` if mutation's original AA ≠ WT AA. |
| `merge_close_mutations(mutations: list[tuple[str,int,str]], max_dist_nt: int = 21) -> list[list[tuple[str,int,str]]]` | | Group mutations within `max_dist_nt` nt. |
| `count_nt_changes(wt_seq: str, mutations: list[tuple[str,int,str]], flank: int) -> int` | | Count nucleotide differences after applying mutations. |
| `split_by_max_nt_changes(wt_seq: str, group: list[tuple[str,int,str]], max_nt: int = 6, flank: int = 30) -> list[list[tuple[str,int,str]]]` | | Split a merged group so each sub-group ≤ `max_nt` changes. |

**Implementation details:**

- `parse_mutation` uses `re.match(r'([A-Z])(\d+)([A-Z])', ...)` — same as legacy.
- `merge_close_mutations` sorts by position, then greedy-groups where `(pos_next - pos_prev) * 3 <= max_dist_nt`.
- `count_nt_changes` applies mutations to a copy of the WT sequence (using `aa_to_codons` to pick the minimal-diff codon) and counts differences.
- `split_by_max_nt_changes` iteratively adds mutations to the current sub-group; if the nt-change count exceeds `max_nt`, start a new sub-group.

**Acceptance criteria:**
- [ ] Round-trip: `parse_mutation` → reassemble → matches input
- [ ] `merge_close_mutations`: mutations 3 nt apart merge, 22 nt apart don't
- [ ] `split_by_max_nt_changes`: a group of 3 silent + 3 nonsilent mutations splits correctly
- [ ] All functions are pure, fully typed, have Google-style docstrings

### 1.5 `src/primut/core/alignment.py`

**Responsibility:** Needleman-Wunsch global alignment, mutation extraction from aligned protein sequences.

**Functions:**

| Function | Signature | Notes |
|---|---|---|
| `needleman_wunsch(seq1: str, seq2: str) -> tuple[str, str, int]` | | Global alignment. Score: match +2, mismatch −1, gap −2. Returns `(aligned1, aligned2, score)`. |
| `find_mutations_from_alignment(ref: str, variant: str) -> tuple[list[str], float, int]` | | Align variant against ref. Returns `(mutations, identity, n_aligned)`. |

**Implementation details:**

- Standard DP with backtrace. Use `list[list[int]]` for the score matrix (sequences are short: proteins < 1000 aa).
- `find_mutations_from_alignment` walks the alignment; when both positions are non-gap and differ, record `f"{ref_aa}{ref_pos}{var_aa}"`.
- Identity = matched / n_aligned.

**Acceptance criteria:**
- [ ] Perfect match → no mutations, identity = 1.0
- [ ] Single substitution → exactly one mutation
- [ ] Indel → gaps in alignment, no spurious mutations at gap positions
- [ ] Performance: < 1 s for 1000-aa sequences

### 1.6 Package `__init__.py` public API

Export the public surface:

```python
from primut.protocol import ExportResult, export_protocol, HTML_FILENAME, PDF_FILENAME, JSON_FILENAME
from primut.protocol_model import ExistingVariant, Protocol, ProtocolRound, ProtocolStep, Variant
from primut.protocol_html import render_html
from primut.protocol_pdf import render_pdf
from primut.core.sequence import (
    GENETIC_CODE, AMINO_ACID_MAP, STOP_CODONS,
    reverse_complement, translate_dna_to_protein,
    calculate_tm, calculate_gc_content, check_gc_content, primer3_available,
)
from primut.core.mutation import (
    parse_mutation, mutation_position, natural_sort_key,
    normalize_mutations, variant_key,
)
from primut.core.alignment import needleman_wunsch, find_mutations_from_alignment
```

### 1.7 Tests

Create `tests/test_sequence.py`, `tests/test_mutation.py`, `tests/test_alignment.py` with comprehensive unit tests.

---

## Phase 2 — Primer Design & Assembly Modules

**Goal:** Implement the SDM primer generator, SLiCE assembly primer designer, plasmid annotator, and config manager.

### 2.1 `src/primut/core/primer_design.py`

**Responsibility:** The `PrimerGenerator` class — the heart of PriMut's primer design.

**Class:**

```python
class PrimerGenerator:
    """SDM primer generator with multi-criteria overlap scoring."""

    def __init__(self, flank_size_bases: int = 30) -> None: ...

    # Sequence validation
    def check_sequence_validity(self, dna: str, flank_size: int = 30) -> tuple[bool, tuple[str, str] | None]: ...
    def validate_mutations(self, dna: str, variant_list: list[list[str]]) -> None: ...

    # Codon helpers
    def get_best_codon(self, aa: str, original_codon: str) -> str: ...

    # Sequence manipulation
    def create_mutated_sequence(self, dna: str, mutations: list[tuple[str, int, str]]) -> str: ...

    # Overlap optimisation
    def _find_optimal_overlap(self, seq: str, codon_starts: list[int], codon_ends: list[int]) -> tuple[int, int, float]: ...

    # Primer extension
    def _extend_primer_one_base(self, ...) -> tuple[str, float, int, int]: ...

    # Main entry point
    def generate_primers(self, dna: str, mutations: list[tuple[str, int, str]]) -> list[PrimerSet]: ...
```

**Data structures (new `dataclass` instead of legacy `dict`):**

```python
@dataclass(slots=True)
class PrimerSet:
    """A forward/reverse primer pair for one mutation sub-group."""
    set_id: str
    depends_on: list[str]
    mutations: list[str]              # mutations introduced by this primer set
    all_covered_mutations: list[str]  # all mutations covered up to and including this set
    overlap_sequence: str
    overlap_tm: float
    forward_primer: str
    reverse_primer: str
    forward_tm: float
    reverse_tm: float
    forward_length: int
    reverse_length: int
    overlap_length: int
    tm_difference: float
    forward_gc_content: float
    forward_gc_status: str
    reverse_gc_content: float
    reverse_gc_status: str
    overlap_gc_content: float
    overlap_gc_status: str
```

**Design parameters (class constants / constructor parameters):**

| Parameter | Default | Source |
|---|---|---|
| `flank_size_bases` | 30 | Spec §2.1 |
| `MIN_PRIMER_LEN` | 30 | Spec §1 |
| `MIN_EXTENSION_LEN` | 15 | Spec §1 |
| `TARGET_TM` | 68.0 | Spec §1 |
| `MIN_TM` | 55.0 | Spec §1 |
| `MAX_TM_DIFF` | 3.0 | Spec §1 |
| `MAX_OVERLAP_LEN` | 15 | Spec §3.2 |
| `MAX_PRIMER_LEN` | 45 | Spec §3.3 |
| `MAX_MUT_NT` | 6 | Spec §3.1 |
| `MERGE_DIST_NT` | 21 | Spec §3.1 |

**Algorithm (from legacy `primer_core.py`, rewritten):**

1. **Flatten** mixed input (strings or tuples).
2. **Merge close mutations** (`merge_close_mutations`).
3. For each merged group, **split** by max nt changes (`split_by_max_nt_changes`).
4. For each sub-group:
   - Compute codon start/end positions (accounting for flank offset).
   - Build the **mutated sequence** (applying all previous + current mutations).
   - **Find optimal overlap** via multi-criteria scoring:
     - Score = `count * 1000 + fwd_flank * 1.5 + rev_flank * 2.0 + wt_nt * 0.5 − ext_span * 10 − flank_penalty − |overlap_tm − 68| − start_pos * 0.2`
     - Stage 1: exact `MAX_OVERLAP_LEN`
     - Stage 2: +1, +2 extra bases
     - Fallback: centre between first/last mutation
   - **Initial forward primer:** overlap + 15 nt 3′ extension
   - **Initial reverse primer:** RC(overlap) + RC(15 nt upstream extension)
   - **Iterative Tm balancing:** extend the lower-Tm primer one base at a time until `|fwd_tm − rev_tm| ≤ 3` and both ≥ `TARGET_TM`, max 30 attempts, max primer length 45.
5. Return list of `PrimerSet`.

**Acceptance criteria:**
- [ ] `generate_primers` returns correct primer sets for a single-point mutation
- [ ] Merged mutations (within 21 nt) produce a single primer pair
- [ ] >6 nt changes split into two primer pairs
- [ ] Tm balancing: both primers ≥ 68 °C, diff ≤ 3 °C (when primer3 available)
- [ ] Multi-step: subsequent primers designed on already-mutated sequence
- [ ] Forward primer = overlap + 3′ extension; reverse = RC(overlap) + RC(5′ extension)
- [ ] `PrimerSet` dataclass is serialisable (for JSON export)

### 2.2 `src/primut/core/slice_design.py`

**Responsibility:** SLiCE/Gibson assembly primer design.

**Data structures:**

```python
@dataclass(slots=True)
class SLiCEFragment:
    name: str
    start: int
    end: int
    sequence: str
    is_insert: bool = True

@dataclass(slots=True)
class SLiCEPrimer:
    name: str
    sequence: str
    tm: float
    length: int
    fragment_name: str
    is_forward: bool
    overlap_sequence: str = ""
    overlap_tm: float = 0.0
    overlap_length: int = 0
```

**Class:**

```python
class SLiCEPrimerDesigner:
    def __init__(self, overlap_length_range=(15,25), overlap_tm_range=(55,65),
                 primer_tm_target=60.0, primer_tm_range=(58.0,62.0)) -> None: ...
    def find_optimal_overlap(self, seq1: str, seq2: str, circular: bool = False) -> tuple[str, int, float]: ...
    def extend_to_tm(self, template: str, start_pos: int, direction: str, target_tm: float, max_length: int = 30) -> tuple[str, float]: ...
    def design_primers(self, fragments: list[SLiCEFragment], circular: bool = True) -> list[SLiCEPrimer]: ...
    def validate_assembly(self, fragments: list[SLiCEFragment], circular: bool = True) -> dict: ...
```

**Acceptance criteria:**
- [ ] Overlap detection: finds the longest suffix/prefix match within Tm range
- [ ] Circular assembly: last fragment overlaps with first
- [ ] Forward primer = overlap + binding; reverse = RC(overlap) + RC(binding)
- [ ] `validate_assembly` reports issues for short fragments, low/high Tm overlaps

### 2.3 `src/primut/core/plasmid_annotate.py`

**Responsibility:** Regex-based plasmid feature detection.

```python
class PlasmidAnnotator:
    FEATURES: dict[str, list[tuple[str, str]]] = { ... }
    @staticmethod
    def annotate_sequence(sequence: str) -> list[dict[str, Any]]: ...
```

**Acceptance criteria:**
- [ ] Detects EcoRI, BamHI, HindIII, PstI, SalI, NheI, NdeI, BsaI, AarI
- [ ] Detects bacterial promoter (−35/−10), TATA box
- [ ] Detects ColE1/pBR322 ori
- [ ] Results sorted by position
- [ ] Returns list of dicts: `type`, `start`, `end`, `description`, `sequence`

### 2.4 `src/primut/core/config.py`

**Responsibility:** Persistent key-value configuration (replaces legacy `ConfigManager`).

```python
class ConfigManager:
    def __init__(self, config_dir: Path | None = None) -> None: ...
    def get(self, key: str, default: Any | None = None) -> Any: ...
    def set(self, key: str, value: Any) -> None: ...
```

- Stores at `~/.primut/config.json` (or custom dir for testing).
- Thread-safe: not required (single-user GUI), but atomic writes (write to temp, rename).

### 2.5 Tests

- `tests/test_primer_design.py` — comprehensive primer design tests
- `tests/test_slice_design.py` — SLiCE assembly tests
- `tests/test_plasmid_annotate.py` — feature detection tests
- `tests/test_config.py` — config persistence tests

---

## Phase 3 — Build Order Optimisation

**Goal:** Implement the greedy build-order optimisation that minimises the total number of mutagenesis reactions by reusing intermediate constructs and databank variants.

### 3.1 `src/primut/core/build_order.py`

**Responsibility:** The `BuildOrderPlanner` class (replaces legacy `MutagenesisProtocol`).

**Class:**

```python
class BuildOrderPlanner:
    """Plan a mutagenesis protocol via greedy build-order optimisation."""

    def __init__(
        self,
        variant_input: list[list[str]],      # target variants (list of mutation lists)
        max_mutations_per_step: int,         # 1 or 2
        variant_prefix: str,
        primer_sets: list[PrimerSet],        # primer sets from PrimerGenerator
        existing_databank: dict[str, str] | None = None,  # label → mutation string
        skip_databank: bool = False,
    ) -> None: ...

    def plan(self) -> Protocol: ...
```

**Algorithm (from legacy `MutagenesisProtocol.run`, rewritten):**

1. **Parse primer sets** → build `mutation_to_groups: dict[str, list[int]]` and `primer_groups: dict[int, list[str]]`.
2. **Load existing variants** from databank (unless `skip_databank`).
3. **Sort target variants** by mutation frequency (most common mutations first).
4. **For each target variant:**
   - Check if it already exists in the databank → record as `ExistingVariant`, skip planning.
   - Find the **best base variant** (largest existing variant whose mutation set is a subset of the target).
   - Determine **needed primer group IDs** (groups that introduce mutations not yet in the current set).
   - **Batch** needed groups up to `max_mutations_per_step`.
   - For each batch:
     - Compute the new mutation set (current ∪ batch).
     - If the new set is not yet in `planning_variants`, create a new intermediate construct, assign a label, add to `protocol_by_round` and `used_variants`.
     - Update the current set and base name.
5. **Assemble the `Protocol`** dataclass:
   - `existing_variants`: targets found in databank
   - `final_variants`: target → final construct label
   - `rounds`: grouped by mutation count
   - `all_variants`: every construct produced
6. **Update the databank** with all new constructs (caller handles persistence).

**Data structures:**

- `planning_variants: dict[tuple[str, ...], str]` — mutation tuple → construct label
- `protocol_by_round: dict[int, list[tuple[str, str, str]]]` — round number → [(new, parent, mutations_str)]
- `used_variants: dict[tuple[str, ...], str]` — mutation tuple → construct label
- `variant_to_label_map: dict[str, tuple[str, ...]]` — input label → mutation tuple
- `variant_to_final_variant: dict[str, str]` — input label → final construct label
- `existing_input_variants: dict[str, tuple[str, str]]` — input label → (existing_label, target_mut_str)

**Acceptance criteria:**
- [ ] 20-variant example from spec §4.1: 46 reactions (not 80)
- [ ] Databank reuse: existing variants are detected and excluded from planning
- [ ] Databank subset: existing variant that is a subset of a target is used as starting template
- [ ] `skip_databank=True`: all variants built from WT
- [ ] `max_mutations_per_step=2`: batches of 2 primer groups per step
- [ ] Labels are assigned sequentially with zero-padded numbers
- [ ] `Protocol` output is correct and serialisable

### 3.2 Tests

- `tests/test_build_order.py` — comprehensive build-order tests including the 20-variant example

---

## Phase 4 — Protocol Model & Exporters

**Goal:** Implement the serialisable protocol data model and the HTML, PDF, and JSON exporters. This is largely a port of the already-written legacy `protocol_model.py`, `protocol_html.py`, `protocol_pdf.py`, and `protocol.py` into the new package structure, with type annotations and docstrings.

### 4.1 `src/primut/protocol_model.py`

**Responsibility:** Pure, serialisable data model — the single source of truth for all output formats.

**Data classes (port from legacy `protocol_model.py`, add type annotations):**

```python
@dataclass(slots=True)
class Variant:
    label: str
    mutations: list[str] = field(default_factory=list)
    def sorted_mutations(self) -> list[str]: ...
    def mutations_str(self) -> str: ...

@dataclass(slots=True)
class ExistingVariant:
    target_mutations: str
    existing_label: str

@dataclass(slots=True)
class ProtocolStep:
    new_variant: str
    parent_variant: str
    mutations_added: list[str] = field(default_factory=list)

@dataclass(slots=True)
class ProtocolRound:
    round_number: int
    steps: list[ProtocolStep] = field(default_factory=list)

@dataclass(slots=True)
class Protocol:
    title: str = "Site-Directed Mutagenesis Protocol"
    variant_prefix: str = ""
    existing_variants: list[ExistingVariant] = field(default_factory=list)
    final_variants: list[Variant] = field(default_factory=list)
    rounds: list[ProtocolRound] = field(default_factory=list)
    all_variants: list[Variant] = field(default_factory=list)
    generated_at: str | None = None
    def is_empty(self) -> bool: ...
    def to_dict(self) -> dict[str, Any]: ...
    def to_json(self, indent: int = 2) -> str: ...
```

**Helper functions:**

| Function | Notes |
|---|---|
| `format_timestamp(value: str | None) -> str` | ISO-8601 → human-readable |
| `mutation_position(mutation: str) -> int` | Extract position |
| `natural_sort_key(text: str) -> list[str | int]` | Alphanumeric sort key |
| `normalize_mutations(mutations: list[str]) -> list[str]` | Sort by position |
| `variant_key(mutations: list[str]) -> str` | Canonical key |

### 4.2 `src/primut/protocol_html.py`

**Responsibility:** Self-contained HTML exporter.

- Port from legacy `protocol_html.py`.
- `render_html(protocol: Protocol) -> str` — complete HTML document with inline CSS.
- No external resources (no `<link>`, no `<script>`, no web fonts).
- HTML-escape all user content.

### 4.3 `src/primut/protocol_pdf.py`

**Responsibility:** Pure-standard-library PDF writer.

- Port from legacy `protocol_pdf.py`.
- `render_pdf(protocol: Protocol) -> bytes` — valid PDF 1.4 file.
- Base-14 fonts: Helvetica (F1), Helvetica-Bold (F2), Courier (F3).
- Multi-page with automatic page breaks.
- No third-party dependencies.

### 4.4 `src/primut/protocol.py`

**Responsibility:** Public export facade.

- Port from legacy `protocol.py`.
- `export_protocol(protocol, output_dir, *, html=True, pdf=True, json=True) -> ExportResult`
- `ExportResult` dataclass: `html_path`, `pdf_path`, `json_path`
- Creates output directory if missing.
- Raises `ValueError` if no formats enabled.

### 4.5 Tests

Port the existing `src/PriMut_old/tests/test_protocol.py` to `tests/test_protocol.py` (already written, needs minor path adjustments).

---

## Phase 5 — I/O Layer

**Goal:** Implement file persistence for primers, variant databank, wildtype sequences, and FASTA parsing.

### 5.1 `src/primut/io/primer_io.py`

**Responsibility:** Primer CSV/TXT/JSON read/write, SLiCE primer CSV.

**Functions (adapted from legacy `primer_io.py`, rewritten with `PrimerSet` dataclass):**

| Function | Signature | Notes |
|---|---|---|
| `save_primer_csv(primers: list[PrimerSet], output_dir: Path, filename: str = "primer_list.csv") -> Path` | | Flat per-primer rows. |
| `load_primer_csv(path: Path) -> list[dict[str, str]]` | | Read back. Try utf-8, fall back to latin-1. |
| `save_primer_txt(primers: list[PrimerSet], output_dir: Path, filename: str = "primer_list.txt") -> Path` | | Human-readable wide table. |
| `save_primer_json(primers: list[PrimerSet], output_dir: Path, filename: str = "primer_list.json") -> Path` | | Dual-section: `primer_sets` + `primers`. |
| `load_primer_json(path: Path) -> dict[str, list]` | | Read back. Handle old format. |
| `save_primer_temp_csv(rows: list[dict[str, str]], output_dir: Path) -> Path` | | Unsaved editor changes. |
| `promote_temp_to_main(output_dir: Path) -> Path | None` | | Copy temp → main with backup. |
| `active_primer_csv_path(output_dir: Path) -> Path | None` | | Return temp if exists, else main. |
| `save_primer_files(primers: list[PrimerSet], output_dir: Path) -> dict[str, Path]` | | Convenience: write all three formats. |
| `save_slice_primer_csv(primers: list[SLiCEPrimer], path: Path) -> Path` | | SLiCE assembly primer CSV. |
| `remove_primer_files(output_dir: Path) -> list[Path]` | | Cleanup for undo. |

**CSV columns (canonical):**

```
Primer Name, Primer Sequence, Length, Tm (C), GC Content (%),
Overlap Length, Overlap Tm, Overlap GC (%), Mutations
```

### 5.2 `src/primut/io/databank_io.py`

**Responsibility:** Variant databank JSON persistence with undo support.

| Function | Signature | Notes |
|---|---|---|
| `load_databank(protocols_dir: Path) -> dict[str, str]` | | `label → mutation_string`. Returns `{}` if missing/malformed. |
| `save_databank(databank: dict[str, str], protocols_dir: Path) -> Path` | | Write JSON. |
| `save_databank_undo(databank: dict[str, str], protocols_dir: Path, undo_stack: list) -> None` | | Push current state onto undo stack, then save. |
| `undo_databank(protocols_dir: Path, undo_stack: list) -> bool` | | Pop and restore. |

### 5.3 `src/primut/io/wt_io.py`

**Responsibility:** Wildtype sequence store JSON persistence with undo.

| Function | Signature | Notes |
|---|---|---|
| `load_wt_sequences(output_dir: Path) -> dict[str, str]` | | `name → DNA_sequence`. |
| `save_wt_sequences(sequences: dict[str, str], output_dir: Path) -> Path` | | Write JSON. |
| `save_wt_sequences_undo(sequences, output_dir, undo_stack) -> None` | | Push + save. |

### 5.4 `src/primut/io/fasta.py`

**Responsibility:** FASTA parser.

| Function | Signature | Notes |
|---|---|---|
| `parse_fasta(path: Path) -> list[tuple[str, str]]` | | Returns `[(header, sequence), ...]`. Try utf-8, fall back to latin-1. |

### 5.5 Tests

- `tests/test_primer_io.py`
- `tests/test_databank_io.py`
- `tests/test_wt_io.py`
- `tests/test_fasta.py`

---

## Phase 6 — GUI (customtkinter)

**Goal:** Build the `customtkinter` desktop application. The GUI is a thin presentation layer — all business logic delegates to `core/` and `protocol/` modules.

### 6.1 `src/primut/gui/widgets.py`

**Shared widgets (ported from legacy `primer_gui.py`):**

| Widget | Description |
|---|---|
| `ScrollableFrameWithWheel` | `CTkScrollableFrame` with mouse-wheel support (Windows + Linux). |
| `PlaceholderTextbox` | `CTkTextbox` with placeholder text. |
| `GithubButton` | Button that opens a GitHub URL in the browser. |
| `Primer3WarningBanner` | Orange banner shown when `primer3_available()` is `False`. |

### 6.2 `src/primut/gui/app.py`

**Main application window:**

```python
class MutagenesisApp(ctk.CTk):
    def __init__(self) -> None: ...
    def _build_layout(self) -> None: ...
    def show_frame(self, page_class: type) -> None: ...
    def get_databank(self) -> dict[str, str]: ...
    def save_databank(self, databank: dict[str, str]) -> None: ...
    def mark_variants_modified(self, updated_ids: set, new_repair_ids: set) -> None: ...
    def is_variant_modified(self, variant_id: str) -> bool: ...
    def is_variant_repair(self, variant_id: str) -> bool: ...
```

**Navigation:**
- Left sidebar with buttons: User Input, Variant Databank, Wildtype Protein, Variant Proteins, Protocol Results, Primer, Mutation Extractor, Mutation Eraser, SLiCE Designer
- Right container with stacked page frames (shown via `tkraise`)

**State:**
- `output_dir: ctk.StringVar` — persisted via `ConfigManager`
- `undo_stack: list` — for databank undo
- `modified_variants: set[str]`, `repair_variants: set[str]` — for highlighting
- `config_manager: ConfigManager`

### 6.3 `src/primut/gui/pages/input_page.py`

**User Input page:**

- Output directory selection (`filedialog.askdirectory`)
- DNA sequence text box (with placeholder)
- Sequence management: Save Sequence, Load/Manage Sequences, Undo Sequence Changes
- Mutations per variant text box (one variant per line, comma-separated mutations)
- Parameters: Max mutations per step (1 or 2), Variant prefix, Skip databank checkbox
- Action buttons: Run Complete Workflow, Undo Last Change
- Status label

**Workflow (delegates to core):**

```python
def _run_workflow(self) -> None:
    # 1. Validate inputs (DNA, mutations format)
    # 2. Create PrimerGenerator, validate sequence
    # 3. Parse mutations, validate against WT
    # 4. Generate primers per variant (deduplicate by (fwd, rev) key)
    # 5. Save primer files (CSV, TXT, JSON)
    # 6. Create BuildOrderPlanner, plan protocol
    # 7. Export protocol (HTML, PDF, JSON)
    # 8. Update databank
    # 9. Refresh DatabankPage
```

### 6.4 `src/primut/gui/pages/databank_page.py`

**Variant Databank page:**

- Scrollable variant list with checkboxes
- Search & filter: text search (AND/OR), mutation count range
- Actions: Select All, Deselect All, Delete Selection, Undo Delete, Print Labels, Refresh, View Proteins, Add Variants, Edit Variants
- Modified/repair variant highlighting

### 6.5 `src/primut/gui/pages/wt_protein_page.py`

**Wildtype Protein page:**

- Display WT protein sequence (translated from DNA, flanks removed)
- Format controls: 1-letter, 3-letter, Both, FASTA
- Copy to clipboard
- DNA/coding/protein length labels

### 6.6 `src/primut/gui/pages/variant_protein_page.py`

**Variant Protein page:**

- Display protein sequences for selected/all databank variants
- Apply mutations to WT protein, translate
- FASTA-style display
- Copy all to clipboard

### 6.7 `src/primut/gui/pages/protocol_page.py`

**Protocol Results page:**

- Read `protocol_data.json` (or the `Protocol` model)
- Display step-by-step protocol
- Final variants overview
- All produced variants

### 6.8 `src/primut/gui/pages/primer_page.py`

**Primer List page:**

- Table: Primer Name, Sequence (with mutation highlighting), Tm, GC%, Overlap Tm, Overlap GC%
- GC% colour coding (green/yellow/red)
- Copy Name + Sequence to clipboard
- Refresh, Edit Primers, Save Changes buttons
- Primer3 warning column if `primer3_available()` is False

### 6.9 `src/primut/gui/pages/mutation_extractor_page.py`

**Mutation Extractor page:**

- Reference sequence dropdown (from saved WT sequences)
- FASTA file browser
- FASTA preview
- Extract Mutations button → `find_mutations_from_alignment`
- Transferred to Input page mutations text box

### 6.10 `src/primut/gui/pages/mutation_failure_page.py`

**Mutation Failure Handler (Mutation Eraser) page:**

- Variant table with per-mutation checkboxes (mark FAILED)
- Search & filter
- Validate Selection (check for missed parent variants via `build_variant_hierarchy`)
- Process Failed Mutations → create repair variants + repair protocol
- Undo Last Processing

### 6.11 `src/primut/gui/pages/slice_page.py`

**SLiCE Assembly Designer page:**

- Plasmid sequence viewer (load from file or use WT)
- Fragment selection (start/end, add fragment)
- Parameters: overlap range, Tm range, circular assembly
- Design Primers, Validate Assembly, Export CSV, Clear All
- Results text box

### 6.12 `src/primut/gui/dialogs.py`

**Toplevel dialogs:**

| Dialog | Description |
|---|---|
| `SequenceManagementDialog` | Load/delete saved sequences |
| `AddVariantsDialog` | Add new variants to databank |
| `VariantEditorDialog` | Edit variant mutations |
| `PrimerEditorDialog` | Per-primer sequence editor with ± 5′/3′ base buttons |
| `LabelSelectionDialog` | Herma 10900 label position picker |
| `ValidationWarningDialog` | Show validation warnings |

### 6.13 `src/primut/labels.py`

**Herma 10900 barcode label PDF generation.**

- Port from legacy `LabelPrintingSystem` in `primer_windows.py`.
- Uses `reportlab.pdfgen.canvas` — **wait**: the spec says "no reportlab" for the protocol PDF. But the label PDF is a separate output. **Decision:** Use the same pure-stdlib PDF writer as the protocol PDF, adapted for label positioning. This eliminates the `reportlab` dependency entirely.

```python
class LabelPrintingSystem:
    """Herma 10900 barcode label PDF generator (pure stdlib)."""
    def __init__(self) -> None: ...
    def generate_labels_pdf(self, variants: list[str], start_row: int, start_col: int, output_path: Path) -> None: ...
```

### 6.14 GUI testing strategy

The GUI is difficult to unit-test. Strategy:

- [ ] **Core logic tests** (Phases 1–5) cover all business logic — the GUI is thin.
- [ ] **GUI smoke tests**: `tests/test_gui_smoke.py` — instantiate each page class with a mock controller, verify no exceptions. Skip if `customtkinter`/`tkinter` not available (headless CI).
- [ ] **Manual test checklist** in `docs/development/PriMut_manual_test_checklist.md`.
- [ ] GUI is excluded from `mypy` strict mode (or `# type: ignore` on tkinter types) since `customtkinter` lacks full type stubs.

### 6.15 Tests

- `tests/test_gui_smoke.py` — headless smoke tests (skip if no display)
- Manual test checklist document

---

## Phase 7 — Build Order Optimisation Refinement & Colony-Based Protocol

**Goal:** Refine the build-order optimisation and add the colony-based protocol variant.

### 7.1 Colony-based protocol

The spec (§7) describes an alternative protocol that uses bacterial colonies directly as PCR template, eliminating the overnight culture + plasmid isolation step.

**Implementation:**

- Add a `protocol_mode: ProtocolMode` enum to the `Protocol` model:
  ```python
  class ProtocolMode(Enum):
      STANDARD = "standard"
      COLONY_BASED = "colony_based"
  ```
- The protocol PDF/HTML renders different step descriptions based on the mode:
  - **Standard:** "Transform → Pick colonies → Inoculate overnight culture → Isolate plasmid → Use as template"
  - **Colony-based:** "Transform → Pick colonies → Use colony directly as PCR template (Q5 polymerase)"
- GUI: add a radio button or checkbox on the Input page to select the protocol mode.
- The mode is stored in the `Protocol` dataclass and rendered by the HTML/PDF exporters.

### 7.2 Build order optimisation refinements

- [ ] Verify the greedy algorithm handles edge cases:
  - Single-mutation variants
  - Variants with no shared mutations
  - All variants already in databank
  - Empty variant list
- [ ] Add a `reaction_count` property to `Protocol` for quick summary
- [ ] Add a `round_summary` helper that returns per-round statistics

### 7.3 Tests

- `tests/test_colony_protocol.py`
- Additional edge-case tests in `tests/test_build_order.py`

---

## Phase 8 — CLI Entry Point

**Goal:** Add a command-line interface for headless use (no GUI).

### 8.1 `src/primut/main.py`

Replace the placeholder `add` function with an `argparse`-based CLI:

```python
def main() -> None:
    parser = argparse.ArgumentParser(description="PriMut — SDM experiment planning")
    subparsers = parser.add_subparsers(dest="command")

    # primer: design primers from a template + mutations
    p_primer = subparsers.add_parser("primer", help="Design SDM primers")
    p_primer.add_argument("--template", required=True, help="WT DNA sequence or FASTA file")
    p_primer.add_argument("--mutations", required=True, help="Mutation list (e.g. 'N123G,P18A')")
    p_primer.add_argument("--output-dir", default=".", help="Output directory")
    p_primer.add_argument("--flank-size", type=int, default=30, help="Flank size in bp")

    # protocol: plan a mutagenesis protocol
    p_proto = subparsers.add_parser("protocol", help="Plan a mutagenesis protocol")
    p_proto.add_argument("--template", required=True, help="WT DNA sequence or FASTA file")
    p_proto.add_argument("--variants", required=True, help="Variant file (one variant per line)")
    p_proto.add_argument("--prefix", required=True, help="Variant label prefix")
    p_proto.add_argument("--output-dir", default=".", help="Output directory")
    p_proto.add_argument("--max-muts-per-step", type=int, default=1, choices=[1, 2])
    p_proto.add_argument("--skip-databank", action="store_true")
    p_proto.add_argument("--colony-based", action="store_true")

    # export: export a protocol from JSON
    p_export = subparsers.add_parser("export", help="Export a protocol")
    p_export.add_argument("--input", required=True, help="Protocol JSON file")
    p_export.add_argument("--output-dir", default=".", help="Output directory")
    p_export.add_argument("--format", choices=["html", "pdf", "json", "all"], default="all")

    args = parser.parse_args()
    ...
```

- [ ] Add `[project.scripts]` to `pyproject.toml`:
  ```toml
  [project.scripts]
  primut = "primut.main:main"
  ```

### 8.2 Tests

- `tests/test_cli.py` — CLI integration tests (use `subprocess` or call `main()` directly)

---

## Phase 9 — Packaging & CI/CD

**Goal:** Set up `uv`-based build, PyInstaller packaging, and GitHub Actions CI/CD.

### 9.1 Build configuration

- [ ] Verify `uv build` produces a wheel + sdist
- [ ] Add `pyinstaller` to `[dependency-groups] dev` (or a new `packaging` group)
- [ ] Create `pyinstaller/` directory with:
  - `primut.spec` — PyInstaller spec file
  - `hooks/` — custom hooks if needed for `primer3-py` C extension
- [ ] Add `[tool.uv]` build configuration if needed

### 9.2 PyInstaller spec

```python
# primut.spec
a = Analysis(
    ['src/primut/main.py'],
    pathex=['src'],
    binaries=[('primer3/*.so', 'primer3')],  # primer3-py C extension
    datas=[],
    hiddenimports=['primer3'],
)
```

### 9.3 GitHub Actions CI/CD

Update `.github/workflows/ci.yml`:

- [ ] **Test matrix:** Python 3.13 only (spec targets 3.13), all three OSes
- [ ] **Lint:** `ruff check` + `ruff format --check`
- [ ] **Type check:** `mypy src/primut/`
- [ ] **Test:** `uv run pytest` with coverage
- [ ] **Build:** `uv build` on Python 3.13
- [ ] **PyInstaller build (on push to main):**
  - Windows, macOS, Linux jobs
  - `uv run pyinstaller primut.spec`
  - Upload artifacts
- [ ] **PyPI publish** (on release tag): existing PSR workflow

### 9.4 Docker

The repo has `docker/` files. Verify they work with the new structure:
- [ ] `docker/Dockerfile` — update if it references old paths
- [ ] `docker/docker-compose.dev-full.yaml` — verify dev setup

### 9.5 Tests

- [ ] `uv build` produces installable wheel
- [ ] `uv run pytest` passes with coverage ≥ 80%
- [ ] `uv run ruff check .` and `uv run ruff format --check .` pass
- [ ] `uv run mypy src/primut/` passes

---

## Phase 10 — Documentation & Final Polish

**Goal:** Complete the documentation, clean up the legacy code, and prepare for release.

### 10.1 Documentation

- [ ] Update `README.md` with new architecture overview
- [ ] Update `docs/usage.md` with CLI + GUI usage
- [ ] Update `docs/installation.md` with `uv`-based install
- [ ] Add `docs/development/PriMut_architecture.md` — module diagram, data flow
- [ ] Add `docs/development/PriMut_manual_test_checklist.md` — GUI manual test checklist
- [ ] Update `docs/conf.py` for Sphinx autodoc (if needed)

### 10.2 Legacy code cleanup

- [ ] Mark `src/PriMut_old/` as deprecated (add a `DEPRECATED.md` in that directory)
- [ ] **Do not delete** — the spec says it can be used as inspiration
- [ ] Remove the legacy `src/PriMut_old/tests/test_protocol.py` from the test suite (it imports from `primut.protocol` which now points to the new module)

### 10.3 Final checklist

- [ ] All `uv run pytest` pass
- [ ] `uv run ruff check --fix .` and `uv run ruff format .` pass
- [ ] `uv run mypy src/primut/` passes
- [ ] Coverage ≥ 80% (core modules ≥ 90%)
- [ ] `uv build` produces a valid wheel
- [ ] CLI works: `uv run primut primer --template ... --mutations ...`
- [ ] GUI launches: `uv run primut` (on a system with a display)
- [ ] 20-variant example: 46 reactions, correct protocol output
- [ ] HTML is self-contained, PDF is valid, JSON is parseable
- [ ] Databank persistence and undo work
- [ ] Colony-based protocol renders correctly

---

## Task Dependencies

```
Phase 1 (scaffolding + sequence/mutation/alignment)
    │
    ├──► Phase 2 (primer design, SLiCE, annotator, config)
    │       │
    │       └──► Phase 3 (build order optimisation)
    │               │
    │               └──► Phase 4 (protocol model + exporters)
    │                       │
    │                       └──► Phase 5 (I/O layer)
    │                               │
    │                               └──► Phase 6 (GUI)
    │                                       │
    │                                       └──► Phase 7 (colony protocol + refinements)
    │
    └──► Phase 8 (CLI) — can start after Phase 4
            │
            └──► Phase 9 (packaging + CI/CD) — after all phases
                    │
                    └──► Phase 10 (docs + cleanup)
```

Phases 1–4 are the critical path. Phases 5–6 can partially overlap (I/O layer and GUI pages that don't depend on I/O can start in parallel). Phase 8 (CLI) can start once the protocol model is ready.

---

## Estimation

| Phase | Estimated effort | Dependencies |
|---|---|---|
| Phase 1: Scaffolding + core utilities | 2–3 days | None |
| Phase 2: Primer design + SLiCE + annotator | 3–5 days | Phase 1 |
| Phase 3: Build order optimisation | 3–4 days | Phase 2 |
| Phase 4: Protocol model + exporters | 2–3 days | Phase 3 (for integration) |
| Phase 5: I/O layer | 2–3 days | Phase 4 |
| Phase 6: GUI | 5–8 days | Phase 5 |
| Phase 7: Colony protocol + refinements | 1–2 days | Phase 6 |
| Phase 8: CLI | 1–2 days | Phase 4 |
| Phase 9: Packaging + CI/CD | 2–3 days | All |
| Phase 10: Docs + cleanup | 1–2 days | All |
| **Total** | **22–35 days** | |

---

## Risk Register

| Risk | Impact | Mitigation |
|---|---|---|
| `primer3-py` C extension fails to load on some platforms | Tm returns 0.0, primer design degraded | Already handled: `_PRIMER3_OK` flag + GUI warning banner. CLI shows a warning. |
| `customtkinter` lacks full type stubs | `mypy` errors on GUI code | Exclude `gui/` from `mypy` strict mode or use `# type: ignore` selectively. |
| Legacy algorithm has subtle bugs | Incorrect primer design or build order | The 20-variant example (46 reactions) is a known-good test case. All legacy tests are ported and must pass. |
| Pure-stdlib PDF writer has edge cases with long labels | PDF rendering issues | Thorough testing with long labels, special characters, non-Latin-1 text. |
| GUI is hard to test in headless CI | Reduced test coverage | Focus test effort on core logic (Phases 1–5). GUI smoke tests with skip-if-no-display. |
| `pyinstaller` + `primer3-py` C extension | Build fails | Custom PyInstaller hook for `primer3`. Test on all three OSes in CI. |

---

## Acceptance Criteria (Overall)

The implementation is complete when:

1. **All tests pass:** `uv run pytest` with ≥ 80% coverage
2. **Linting passes:** `uv run ruff check .` and `uv run ruff format --check .`
3. **Type checking passes:** `uv run mypy src/primut/`
4. **Build works:** `uv build` produces a valid wheel
5. **CLI works:** `uv run primut` with `primer`, `protocol`, and `export` subcommands
6. **GUI works:** `uv run primut` launches the desktop application (on a system with a display)
7. **20-variant example:** produces 46 reactions with the correct protocol
8. **Output formats:** HTML (self-contained), PDF (valid, multi-page), JSON (parseable) are all consistent
9. **Databank:** persistence, cross-project reuse, undo all work
10. **Colony-based protocol:** renders correctly in HTML and PDF
11. **CI/CD:** GitHub Actions builds and tests on all three OSes
12. **Documentation:** README, usage, installation, architecture, and manual test checklist are complete
