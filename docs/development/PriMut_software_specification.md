# PriMut — Software Specification

| | |
|---|---|
| **Version** | 2.0 — workflow redesign |
| **Date** | 2026-11-28 |
| **Status** | Design baseline for implementation |
| **Supersedes** | v1 (page-centric, primer-first workflow) |

**PriMut** (Primer + Mutagenesis) is an open-source desktop application for planning and tracking **site-directed mutagenesis (SDM)** campaigns in machine-learning-guided protein engineering. The user supplies a **base sequence**, the **plasmid** that carries it, and a set of **target mutations**. PriMut designs primers, plans a reusable build order, tracks which constructs have actually been made, and supports branching and amendment when a mutagenesis step fails.

- **License:** GPL-3.0
- **Authors:** Konstantin Weigmann and Mark Doerr
- **Runtime:** Python 3.13, PySide6 (Qt 6), primer3-py, Biopython, pydantic, SQLModel/SQLite
- **Build:** `uv` workspace + PyCrucible
- **Repository:** https://github.com/xKosinus/PriMut

---

## 0. How to read this document

This specification is organised around the user journey, not around the code base:

1. **Startup** decides whether to open the creation wizard or the plans dashboard (§3).
2. The **creation wizard** collects the three inputs: base sequence, plasmid, mutations (§4–§6).
3. The **plan** is generated, reviewed, and saved (§7).
4. **Execution** records what actually happened and drives **amendment** or **branching** (§8).
5. Primer design, persistence, export, GUI, architecture, and testing follow (§9–§15).

The **plasmid editor** is specified separately in §5 because it is delivered as its own package and can be embedded in other Qt applications.

### 0.1 Decision summary

| Decision | Choice |
|---|---|
| Primary workflow | **Plan-first**: create a mutagenesis plan, then execute and amend it |
| Required inputs | Base sequence, plasmid context, target mutations |
| Startup | No plans → creation wizard; plans exist → recent-plans dashboard |
| Reuse | Existing constructs from the databank and from any plan are reusable |
| Branching | A new plan can start from any existing construct; the parent plan is never modified |
| Amendment | A failed/partial step creates a new **plan version** from a user-chosen restart point; successful mutations are retained |
| Notes | First-class notes on plans, variants, steps, plasmids, and annotations; included in exports |
| Plasmid editor | Separate package `primut-plasmid-editor`, implemented with PySide6/QPainter, no QtWebEngine, no JavaScript |
| OVE scope | Focused editor: maps, sequence, annotations, primers, CDS, enzymes, ORFs, editing, I/O, overlays. No alignment, AB1, digest, PCR, or version-history views |
| Persistence | SQLite via SQLModel; plan versions and amendments are auditable |
| Outputs | Self-contained HTML (primary), PDF, JSON, primer CSV/JSON, label PDF, plan graph SVG |

### 0.2 Goals

- Make the common case fast: a user with a plasmid and a variant list reaches a printable protocol in one guided flow.
- Treat a mutagenesis campaign as a **living plan**, not a one-shot calculation: steps succeed, fail, are repeated, and branch.
- Never force a restart from the wild type when a verified intermediate already exists.
- Preserve provenance: which construct was used for which reaction, which mutations were confirmed, and why a plan changed.
- Reuse constructs across projects and across prediction rounds.
- Keep the plasmid editor reusable, testable, and independent of PriMut's database.

### 0.3 Non-goals

- Multi-user collaboration or a server-backed laboratory information management system.
- Primer ordering, liquid-handling integration, or automated lab execution.
- Full cloning simulation (restriction digest gels, Gibson assembly simulation, colony counting).
- Interactive sequence-alignment viewing/editing, chromatogram viewing, or variant-calling from NGS reads. Pairwise alignment for mutation extraction from FASTA is retained as a utility.
- A general-purpose molecular-biology editor with feature parity to SnapGene or Benchling.

### 0.4 Anti-goals

- A wizard that hides the plan graph from the user.
- Silent replanning that discards the history of a failed experiment.
- A plasmid editor that requires a browser engine or a JavaScript runtime.
- Storing derived state that cannot be rebuilt from the plan inputs and recorded outcomes.
- Colour-only status communication.

---

## 1. Domain model and glossary

The vocabulary is used consistently throughout the UI, database, and exports.

| Term | Meaning |
|---|---|
| **Base sequence** | The DNA sequence of the gene/CDS of interest, with or without flanking regions. It defines the protein frame in which mutations are expressed. |
| **Plasmid** | A DNA molecule with a sequence, topology (circular/linear), and annotations. The plasmid is the physical template for mutagenesis. It may be imported, composed from a backbone + base sequence, or created from a bare sequence. |
| **CDS** | A coding sequence annotation on a plasmid: start, end, strand, frame, translation, and start/stop codons. A plan has exactly one **target CDS**. |
| **Mutation** | An amino-acid substitution written `N123G` (WT residue, CDS position, mutant residue), plus an optional codon override and the resulting nucleotide edit. |
| **Variant** | A plasmid carrying a defined set of mutations relative to the target CDS. A variant may be planned, in progress, achieved, verified, failed, or a salvage construct. |
| **Construct** | Any DNA molecule in the planning graph, including the unmutated base plasmid. In this document, "construct" is the general term and "variant" is a construct with at least one mutation. |
| **Plan** | A mutagenesis campaign: one base plasmid, one target CDS, a set of target variants, and a directed acyclic graph of steps that produces them. |
| **Plan version** | An immutable snapshot of a plan's graph. Amendments create a new version; older versions remain readable. |
| **Step** | One SDM reaction that transforms a parent construct into a child variant by adding one or more mutations. A step has primers, a protocol mode, and a status. |
| **Round** | A set of steps that can be executed in parallel because their parents are available. |
| **Achieved** | The construct physically exists (a clone was obtained). |
| **Verified** | The construct's sequence has been confirmed (Sanger/NGS) or its phenotype has been confirmed by an accepted assay. |
| **Salvage construct** | A variant created from a partial clone: it carries the mutations that were actually confirmed, not necessarily the full intended set. |
| **Restart point** | The construct from which an amendment replans the remaining mutations. It may be the original parent, a verified intermediate, a salvage construct, or a construct from another plan. |
| **Branch** | A new plan whose root is an existing construct from a parent plan. The parent plan is unchanged. |
| **Amendment** | A new version of the *same* plan after a failed or partial step, with a recorded restart point and retained mutations. |
| **Note** | A timestamped free-text remark attached to a plan, variant, step, plasmid, or annotation. Notes are exported with the protocol. |

### 1.1 Mutation notation

- Protein-level mutations are canonicalised as `WTresidue + position + mutantresidue`, e.g. `N123G`.
- Multiple mutations are stored as a sorted, comma-separated set, e.g. `K2N,L58A,N123G`.
- Positions are 1-based amino-acid positions in the target CDS.
- The corresponding nucleotide edit is derived from the codon table, unless the user supplies a codon override.
- Silent nucleotide changes are allowed as part of a codon override but are not listed as protein mutations.
- A mutation set is compared as a **set**, never as a string, so ordering and whitespace never affect identity.

### 1.2 Coordinate conventions

- **Database and editor model:** 0-based, half-open intervals `[start, end)`. This is the Python convention and avoids inclusive-end off-by-one errors.
- **GenBank I/O:** convert to/from 1-based inclusive at the boundary.
- **Feature joins and origin-spanning features:** store an ordered list of segments. A feature that wraps the origin of a circular plasmid is represented by two segments; it is never represented by `start > end`.
- **Primer binding sites:** 0-based half-open on the plus strand; the primer sequence itself is written 5′→3′.

### 1.3 Status vocabulary

| Entity | Values | Meaning |
|---|---|---|
| **Plan** | `draft`, `active`, `paused`, `completed`, `abandoned`, `archived` | Lifecycle of the campaign |
| **Variant** | `planned`, `in_progress`, `achieved`, `verified`, `failed`, `salvage`, `abandoned` | Physical/experimental state of the construct |
| **Step** | `planned`, `running`, `achieved`, `partial`, `failed`, `skipped`, `superseded`, `satisfied` | Outcome of one reaction; `satisfied` means the child already exists from another source |
| **Round** | `planned`, `running`, `completed`, `partially_completed`, `failed` | Derived from its steps |
| **Verification** | `none`, `sequenced`, `phenotype` | How the construct was confirmed |
| **Plan version reason** | `initial`, `amend`, `replan`, `import` | Why the version exists |

`achieved` means the clone exists; `verified` means its sequence or phenotype has been confirmed. A target counts as done only when its variant is `achieved` or `verified`.

---

## 2. The streamlined workflow

### 2.1 Three inputs, one plan

```
┌─────────────────┐   ┌─────────────────┐   ┌─────────────────┐
│  Base sequence  │──▶│     Plasmid     │──▶│    Mutations    │
│  gene / CDS     │   │ backbone+insert │   │ target variants │
└─────────────────┘   └─────────────────┘   └────────┬────────┘
                                                     │
                                                     ▼
                                          ┌─────────────────────┐
                                          │   Plan generation   │
                                          │ build order + primers│
                                          └──────────┬──────────┘
                                                     │
                        ┌────────────────────────────┼────────────────────────────┐
                        ▼                            ▼                            ▼
                 ┌─────────────┐             ┌─────────────┐             ┌─────────────┐
                 │  Execute    │             │   Amend     │             │   Branch    │
                 │ record runs │             │ new version │             │  new plan   │
                 └──────┬──────┘             └──────┬──────┘             └──────┬──────┘
                        └────────────────────────────┴────────────────────────────┘
                                                     │
                                                     ▼
                                          ┌─────────────────────┐
                                          │ Export protocol,    │
                                          │ primers, labels     │
                                          └─────────────────────┘
```

### 2.2 The user journey

| Stage | User action | PriMut response |
|---|---|---|
| 1. Base sequence | Paste/import/fetch a gene or plasmid; choose a CDS | Validates reading frame, start/stop, translation; stores the sequence |
| 2. Plasmid | Import a plasmid or compose one from a backbone + base sequence; open the editor | Shows circular/linear maps, annotations, CDS; lets the user mark the target CDS and fix annotations |
| 3. Mutations | Paste a variant list, import CSV/FASTA, or pick existing variants | Maps mutations onto the CDS, validates WT residues, allows codon overrides and per-variant notes |
| 4. Plan | Review the generated DAG, reuse summary, primers, and warnings | Saves a draft or activates the plan |
| 5. Execute | Record round outcomes per mutation; add notes | Updates variant/step status; marks progress |
| 6. Amend/branch | Choose a restart point after a failure, or branch from an achieved construct | Creates a new plan version (amend) or a new plan (branch), reusing everything that already exists |
| 7. Export | Choose outputs | Writes HTML, PDF, JSON, primers, labels, and the plan graph |

### 2.3 Design rules for the workflow

1. **The plan is the home.** Every action belongs to a plan; there are no orphan calculations.
2. **Inputs are visible.** The plan detail page always shows the base plasmid, target CDS, and target mutation list.
3. **Nothing is lost.** A failed step remains in the history. An amendment adds a version; it does not erase the failure.
4. **Reuse is automatic but reviewable.** The planner proposes reuse; the user sees which constructs are reused and can reject a specific reuse.
5. **The user can always choose a later restart point.** PriMut never assumes that a failure means starting over.
6. **Notes are part of the record.** A variant without its lab remark is incomplete.

### 2.4 What changes from v1

| v1 | v2 |
|---|---|
| Home page with task cards | Startup decision: wizard or recent-plans dashboard |
| One input page for sequence + mutations | Three guided inputs: base sequence → plasmid → mutations |
| Primer-first calculation | Plan-first campaign with a reusable graph |
| Variant databank only | Variants + plasmids + CDS + plans + versions + notes |
| "Mutation Eraser" page | First-class amendment with restart-point selection |
| One-shot protocol export | Versioned protocol with outcomes, notes, and amendment history |
| No plasmid context | Native Qt plasmid editor with CDS selection and mutation overlays |

---

## 3. Application startup and navigation

### 3.1 Startup decision

The GUI entry point (`primut`, `python -m primut`) opens the main window and immediately decides what to show:

```python
plans = plan_repository.recent(limit=10)  # sorted by updated_at desc
if not plans:
    show_page(NewPlanWizardPage, step="base_sequence")
else:
    show_page(PlanDashboardPage, plans=plans)
```

- **No mutagenesis plan in the database** → the **New Plan wizard** opens at the base-sequence step. A short welcome panel explains the three inputs and offers "Import an existing plan" and "Open the databank".
- **At least one plan** → the **Plans dashboard** opens and lists the most recently updated plans (default 10, configurable). Active and paused plans are shown first within the recency order; completed and archived plans are available under "All plans".
- **Database unavailable/corrupt** → a recovery page with the database path, a backup button, and a "Start without database" option that disables saving.

The old "Home / task selection" page is retired. Its useful content (workflow explanation, diagrams) moves into the wizard's welcome panel and the Help menu.

Before the main window is created, PriMut runs a **display probe** (`gui/display.py::check_display`): it confirms a display is available and that Qt can open a window (falling back to Qt's `offscreen` platform for headless checks). If no usable display exists, the launcher prints a clear message and exits non-zero instead of failing inside Qt. `primut --cli check-display` reports the result with guidance.

### 3.2 Plans dashboard

Each plan is a card or table row showing:

- Plan name and status badge (`draft`, `active`, `paused`, `completed`, `abandoned`, `archived`).
- Base plasmid name and target CDS name.
- Progress: `achieved or verified targets / total targets`; reactions completed / planned.
- Last activity timestamp and last note excerpt.
- Provenance: parent plan (if this is a branch) and amendment count.
- Quick actions: **Resume**, **View graph**, **Branch**, **Export**, **Archive**.

Global actions:

- **New plan** (always available; opens the wizard).
- **All plans** (search/filter by status, plasmid, CDS, target, date).
- **Variant databank** (searchable table of all constructs).
- **Plasmid editor** (standalone editing of a plasmid, without creating a plan).
- **Settings**.

```
┌ Plans ─────────────────────────────────────────────────────────── [New plan] ┐
│ Recent plans                                            [All plans] [Search]  │
│ ┌──────────────────────────────────────┐  ┌────────────────────────────────┐ │
│ │ 3FCR round 3        [active]         │  │ 3FCR round 2        [completed]│ │
│ │ pET-3FCR · CDS 3FCR                  │  │ pET-3FCR · CDS 3FCR            │ │
│ │ 3/7 targets · 34/46 reactions        │  │ 7/7 targets · 46/46 reactions  │ │
│ │ branch of round 2 · 1 amendment      │  │ last note: "round 4 ..."       │ │
│ │ [Resume] [Graph] [Branch] [Export]   │  │ [Open] [Graph] [Branch]        │ │
│ └──────────────────────────────────────┘  └────────────────────────────────┘ │
└───────────────────────────────────────────────────────────────────────────────┘
```

### 3.3 Navigation model

The sidebar is deliberately small:

```
Plans            ← dashboard / plan detail
Plasmid Editor   ← standalone editor
Databank         ← all constructs and notes
Primers          ← primer library, manual primer entry
Settings
Help
```

The plan detail page has its own tabs (Overview, Graph, Rounds, Variants, History, Export). The creation wizard is modal in the sense that it owns the content area until the plan is saved or cancelled, but the user can leave and resume a draft.

### 3.4 Plan status lifecycle

```
draft ──▶ active ──▶ completed
  │          │
  │          ├──▶ paused ──▶ active
  │          ├──▶ abandoned
  │          └──▶ archived
  └──▶ archived
```

- `draft`: inputs and graph exist; not yet started.
- `active`: at least one round is planned or running.
- `paused`: intentionally on hold; constructs remain reusable.
- `completed`: all targets achieved or verified.
- `abandoned`: the campaign was stopped; constructs remain reusable.
- `archived`: hidden from the default dashboard; not deleted.

Deleting a plan is a separate, confirmed action. Deleting a plan never deletes shared variants that are referenced elsewhere; those are archived or detached instead.

---

## 4. Stage 1 — Base sequence

### 4.1 Input methods

| Method | Details |
|---|---|
| **Paste** | Raw DNA/RNA, FASTA, or a protein sequence. DNA/RNA is translated with the genetic code selected in Settings; a protein is back-translated only for display and is flagged as "protein only". |
| **Upload** | `.fasta`, `.fa`, `.gb`, `.gbk`, `.genbank`, `.dna` (SnapGene), `.txt`, `.seq`. The file type is detected by extension and content. |
| **Fetch** | PDB code (RCSB) or UniProt accession. The fetched sequence is a protein; the user must supply a DNA sequence or accept the protein-only warning. |
| **Existing** | Pick a plasmid or variant from the databank, or start from a construct in an existing plan (this is also the entry point to branching). |

A **protein-only** input can define the target protein and target mutations, but it cannot serve as an SDM template. PriMut requires a DNA sequence (or a plasmid) before the plan can be generated; the wizard blocks at the plasmid step until one is supplied.

### 4.2 Gene-only vs. whole-plasmid input

PriMut must handle both common situations:

- **The user has a plasmid** (GenBank/SnapGene): the base sequence is already in its plasmid context. The user selects the target CDS in the editor.
- **The user has a gene/CDS only**: PriMut can either
  - create a **linear gene template** with 30 bp flanks (fast path, suitable for SDM primer design), or
  - compose a **plasmid** by inserting the CDS into a chosen backbone at a chosen site and orientation.

The wizard asks which path applies before showing the editor. The default is "I have a plasmid"; "I only have a gene" is one click away.

### 4.3 Composition from backbone + base sequence

When composing a plasmid:

1. Choose a backbone: import a plasmid, pick one from the databank, or use the previously stored backbone.
2. Choose an insertion site: a restriction site, a selected region, or explicit coordinates.
3. Choose orientation (forward/reverse).
4. Optionally add a linker/overhang sequence.
5. PriMut creates a new plasmid:
   - sequence = backbone before the site + insert + backbone after the site (circular join if the backbone is circular),
   - annotations from the backbone are retained,
   - the insert's CDS feature is added and marked as the target CDS,
   - the result opens in the editor for review.

Composition is deliberately simple: it is a sequence splice, not a cloning simulation. Restriction-site compatibility, overhang design, and assembly checks belong to the SLiCE/Gibson tool (§11.4), which can export a plasmid that is then imported here.

### 4.4 Validation of the base sequence

Before the editor opens, PriMut checks:

- The sequence contains only IUPAC DNA characters (or is a valid protein sequence).
- The length is compatible with the chosen reading frame; for a CDS, `length % 3 == 0`.
- A start codon (`ATG`, or the configured alternative) is present at the expected position.
- A stop codon (`TAA`, `TAG`, `TGA`) is present at the expected position.
- Translation produces the expected protein (if a protein was supplied).
- The first codon is confirmed by the user when the sequence is gene-only.
- For a whole plasmid, the target CDS is fully contained in the plasmid (or wraps the origin on a circular plasmid).

Validation errors are blocking only when they make primer design impossible. Warnings (e.g. no stop codon in a linear gene template) are shown with a clear "continue anyway" path.

### 4.5 Storage

- A base sequence is stored as a **Plasmid** row (sequence, topology, annotations, source).
- The target CDS is stored as a **CodingSequence** row linked to the plasmid.
- The original file and a sequence hash are stored for provenance.
- **Plasmid revisions are immutable once referenced.** Editing a plasmid that is used by a plan or a variant creates a new `Plasmid` row with `revision + 1` and `parent_plasmid_id` set. The old plan keeps the exact template it was built from; the new revision is available for new plans. Editing in place is allowed only for an unreferenced plasmid.
- If an in-place edit does change a referenced plasmid (legacy/imported data), its `sequence_hash` changes and dependent plans are marked **stale**; the user must revalidate or fork (§7.7).

---

## 5. Stage 2 — Plasmid editor

### 5.1 Role in the workflow

The plasmid editor is where the user:

- verifies that the imported plasmid is the right molecule,
- selects the **target CDS**,
- fixes or adds annotations (features, primers, CDS, origins, markers),
- inspects restriction sites and ORFs,
- sees target mutations and primer binding sites in context,
- edits the sequence when the imported file is incomplete or wrong.

The editor is also available standalone from the sidebar, and it can be embedded in other Qt applications.

### 5.2 Analysis of OVE and scope decision

The reference implementation analysed for this specification is [`@teselagen/ove`](https://github.com/TeselaGen/tg-oss/tree/master/packages/ove), version 0.8.42 (MIT licence). OVE is a React/Redux browser component with a large feature surface. The table below records what PriMut adopts, adapts, or deliberately drops.

| OVE area | What it does | PriMut decision |
|---|---|---|
| `Editor` shell, panels, split view | Composes circular, linear, sequence, properties panels | **Adopt concept**: `PlasmidEditorWidget` with dockable panels |
| `CircularView` | Circular map, labels, zoom, rotation, selection | **Adopt** as `CircularMapView` |
| `LinearView`, `RowView`, `RowItem` | Linear map and base-level sequence rows | **Adopt** as `LinearMapView` and `SequenceView` |
| `StackedAnnotations`, `SelectionLayer`, `Cutsites`, `Translations` | Annotation tracks | **Adopt** as a shared track model |
| `ToolBar`, `MenuBar`, `StatusBar` | Editor chrome | **Adopt** as Qt toolbar/menu/status bar |
| `PropertiesDialog`, `PropertySidePanel` | Annotation/properties editor | **Adopt** as `InspectorPanel` |
| Add/edit feature, primer, part dialogs | Annotation CRUD | **Adopt** for feature, primer, CDS; parts are a feature subtype |
| `FindBar` | Find sequence/annotations | **Adopt** |
| `CutsiteFilter`, `ManageEnzymes` | Enzyme selection and cutsites | **Adopt simplified**: built-in Biopython restriction sets, filter by name/site; no custom enzyme manager |
| `AutoAnnotate` | Automatic feature detection | **Adopt** via PriMut's existing annotator, with a review dialog |
| `bio-parsers` import/export | GenBank, FASTA, SnapGene, AB1, SBOL, Geneious, JBEI | **Adopt** GenBank, FASTA, SnapGene (import), native JSON; drop AB1/SBOL/Geneious/JBEI |
| `PCRTool` | Simulated PCR | **Drop** (primer design is PriMut's own domain logic) |
| `DigestTool` | Restriction digest gel | **Drop** |
| `AlignmentView`, `AlignmentTool` | Multi-sequence and pairwise alignments | **Drop** for v1; possible future module |
| `Chromatograms`, AB1 traces | Sanger trace viewing | **Drop** for v1 |
| `VersionHistoryView` | Document version history | **Replace** with plan version/amendment history |
| Redux store | Application state | **Replace** with an immutable document + command stack + Qt signals |
| `editorProps` / `updateEditor` | Imperative embedding API | **Replace** with a typed Qt API (`set_document`, signals, commands) |
| Autosave / `onSave` | Debounced persistence | **Adopt** |
| Protein editor mode | Edit proteins as first-class sequences | **Drop**; PriMut edits DNA and displays translations |
| ORF tool | ORF detection | **Adopt** |
| Print map | Print/export the map | **Adopt** as SVG/PNG export; PDF printing is optional |

**Why not embed OVE?** Embedding would require QtWebEngine, a JavaScript/React toolchain, and a second state model to synchronise with SQLModel. It would also make headless testing and PyCrucible packaging much heavier. A native Qt implementation keeps the editor testable with `QT_QPA_PLATFORM=offscreen`, avoids a browser engine, and allows the plan overlays (mutations, primers, notes) to share the same model as the rest of PriMut.

**Licence note:** OVE is MIT-licensed; PriMut is GPL-3.0. This specification describes a clean reimplementation of behaviour and interaction patterns, not a code port. Attribution belongs in the editor package's README and About box.

### 5.3 Package and layering

The editor is a separate workspace package:

```
primut/
├── pyproject.toml                       # uv workspace root + primut app
├── packages/
│   └── primut-plasmid-editor/
│       ├── pyproject.toml
│       ├── README.md
│       └── src/primut_plasmid_editor/
│           ├── model/
│           │   ├── document.py          # PlasmidDocument, validation, hashing
│           │   ├── annotations.py       # Feature, Primer, CDS, ORF, Segment
│           │   ├── selection.py         # Selection, caret, ranges
│           │   └── edits.py             # insert/delete/replace commands
│           ├── io/
│           │   ├── genbank.py           # Biopython SeqIO round-trip
│           │   ├── fasta.py
│           │   ├── snapgene.py          # read-only via Bio.SeqIO
│           │   └── native_json.py       # lossless .primut.json
│           ├── render/
│           │   ├── palette.py
│           │   ├── layout.py            # circular/linear geometry
│           │   ├── labels.py            # collision-aware labels
│           │   └── painter.py           # shared QPainter helpers
│           ├── view/
│           │   ├── circular.py          # CircularMapView
│           │   ├── linear.py            # LinearMapView
│           │   ├── sequence.py          # SequenceView
│           │   ├── tracks.py            # Track/AnnotationItem abstractions
│           │   ├── ruler.py
│           │   └── minimap.py
│           ├── widgets/
│           │   ├── editor.py            # PlasmidEditorWidget (public entry)
│           │   ├── toolbar.py
│           │   ├── inspector.py
│           │   ├── find_bar.py
│           │   ├── dialogs.py
│           │   └── status_bar.py
│           └── commands/
│               └── undo.py              # command stack
└── src/primut/                          # application, planning, persistence
```

**Layering rules:**

- `primut_plasmid_editor` must not import `primut`, `sqlmodel`, or any PriMut database module.
- The editor model is pure Python + pydantic; only `render/`, `view/`, and `widgets/` import PySide6.
- The application adapts editor documents to database rows in `src/primut/io/plasmid_io.py`.
- The editor package owns rendering, editing, annotation validation, and file I/O. The application owns plans, variants, primers, and persistence.

`pyproject.toml` workspace configuration:

```toml
[tool.uv.workspace]
members = ["packages/*"]

[tool.uv.sources]
primut-plasmid-editor = { workspace = true }
```

The `primut` package depends on `primut-plasmid-editor`; PyCrucible collects both packages and their Qt plugins.

### 5.4 Editor data model

The document is an immutable pydantic model; edits produce a new document through commands. Views subscribe to document/selection signals.

```python
from typing import Literal
from pydantic import BaseModel, Field


class Segment(BaseModel):
    """A 0-based half-open interval on the plus strand."""
    start: int
    end: int


class Annotation(BaseModel):
    """A feature, primer, CDS, ORF, or part on a plasmid."""
    id: str
    name: str
    kind: Literal["feature", "primer", "cds", "orf", "part"]
    segments: list[Segment]
    strand: Literal[-1, 0, 1] = 1
    color: str | None = None
    notes: str = ""
    qualifiers: dict[str, str | list[str]] = Field(default_factory=dict)


class PrimerAnnotation(Annotation):
    """A primer with an explicit 5'->3' sequence and binding site."""
    kind: Literal["primer"] = "primer"
    sequence: str
    binding_site: Segment
    tm: float | None = None
    gc: float | None = None


class CDSAnnotation(Annotation):
    """A coding sequence with frame and translation."""
    kind: Literal["cds"] = "cds"
    frame: int = 0
    protein: str = ""
    start_codon: str = ""
    stop_codon: str = ""


class PlasmidDocument(BaseModel):
    """The complete editable state of one plasmid."""
    id: str
    name: str
    sequence: str
    topology: Literal["circular", "linear"] = "circular"
    annotations: list[Annotation] = Field(default_factory=list)
    description: str = ""
    source: str = ""
    revision: int = 1
    sequence_hash: str = ""
```

**Derived, not stored:**

- Feature `start`/`end` for simple annotations (derived from `segments`).
- GC content, Tm, translation, codon usage.
- Restriction sites, ORFs, primer binding positions.
- Mutation codon positions (derived from the CDS and the mutation set).
- Display labels and colours (unless explicitly overridden).

**Invariants:**

1. All segment coordinates are within `[0, len(sequence))` for linear plasmids, or normalized modulo length for circular plasmids.
2. Segments of one annotation are ordered and non-overlapping.
3. A CDS has a length divisible by 3 and a valid start codon; a warning is raised otherwise.
4. A primer's `binding_site` length equals its sequence length (after reverse-complement handling).
5. Annotation IDs are unique within a document.
6. `sequence_hash` is the SHA-256 of the uppercase sequence and changes on every sequence edit. The editor recomputes it; a host-supplied hash is treated as a hint and never trusted for staleness decisions.

**Editor document vs. database projection.** The editor document is the source of truth for sequence and annotations. `Plasmid.sequence`, `Plasmid.topology`, and `Plasmid.annotations_json` persist it losslessly. `CodingSequence` rows are a *planning projection* of the CDS annotations: `primut.io.plasmid_io` keeps them in sync when a document is saved, and the planner reads the projection rather than parsing `annotations_json` on every run. A CDS row referenced by a variant is never deleted; it is marked `is_active = False` and retained for history.

### 5.5 Views and tracks

The editor has three primary views. All three read the same `PlasmidDocument` and the same `TrackModel`, so visibility and selection stay in sync.

#### CircularMapView

- Plasmid drawn as concentric rings; 0 bp at 12 o'clock, clockwise.
- Outer ring: features/parts (arcs with arrowheads for strand).
- Middle rings: primers (inward arcs), cutsites (radial ticks), ORFs.
- Inner ring: mutation markers and note pins.
- Centre: plasmid name, length, topology.
- Labels: collision-aware, with leader lines; labels are culled when zoomed out.
- Interactions: click to select, drag to rotate (optional toggle), scroll to zoom, double-click to edit, right-click for context menu.
- Origin-spanning features are drawn as two arcs with a join indicator.

#### LinearMapView

- Horizontal coordinate = base position; zoom/pan; adaptive ruler ticks.
- Stacked tracks: ruler, features, primers, cutsites, ORFs, mutations, notes, GC plot.
- A minimap shows the visible window and supports drag-to-scroll.
- Selection is a highlighted range; the caret is a vertical line.
- Track visibility is configurable per document and persisted.

#### SequenceView

- Base-level rows (default 60 bp, configurable 60/120).
- Monospace DNA; feature backgrounds; primer underlines; mutation highlights.
- Optional translation rows: +1/+2/+3 and −1/−2/−3 frames; the target CDS translation is shown by default.
- Caret, selection, find highlights, and mutation markers.
- Virtualized rendering: only visible rows are painted; a 100 kb plasmid remains responsive.

#### Shared track model

| Track | Source | Default visibility |
|---|---|---|
| `axis` | document length | on |
| `features` | annotations of kind feature/part | on |
| `primers` | primer annotations | on |
| `cds` | CDS annotations | on (target CDS emphasized) |
| `cutsites` | Biopython restriction analysis | off |
| `orfs` | ORF detection | off |
| `translations` | CDS/6-frame translation | on for target CDS |
| `mutations` | plan overlay | on when a plan/variant is open |
| `notes` | note markers | on |
| `gc` | sliding-window GC | off |

### 5.6 Interaction model

- **Selection:** click selects; shift-click extends; drag selects a range; double-click selects a feature; `Esc` clears.
- **Caret:** click in sequence view places the caret; arrow keys move by base; `Shift+Arrow` extends selection; `Home`/`End` jump to start/end.
- **Keyboard shortcuts:**
  - `Ctrl+Z` / `Ctrl+Shift+Z` (or `Ctrl+Y`): undo/redo.
  - `Ctrl+C` / `Ctrl+V`: copy/paste sequence or annotation JSON.
  - `Ctrl+F`: find.
  - `Ctrl+A`: select all.
  - `Delete`: delete selected bases (with confirmation).
  - `+` / `-`: zoom.
  - `F2`: edit selected annotation.
- **Context menus:**
  - Feature/primer/CDS: Edit, Duplicate, Delete, Add note, Copy sequence, Set as target CDS (CDS only).
  - Selection: Copy sequence, Create feature from selection, Create primer from selection, Add note.
  - Background: Add feature, Add primer, Add note, Paste, Select all, Zoom to fit.
- **Dialogs:** add/edit feature, primer, CDS; find; enzyme filter; ORF detection; auto-annotate review; note editor.
- **Drag and drop:** dropping a GenBank/FASTA/SnapGene file opens it in a new editor window (or replaces the current document after confirmation if the current document is dirty).

### 5.7 Editing operations

All edits go through the command stack:

| Command | Behaviour |
|---|---|
| `InsertBases(position, bases)` | Inserts bases; annotations after the position shift; annotations spanning the insertion extend. |
| `DeleteRange(start, end)` | Deletes bases; annotations fully inside the range are removed after confirmation; partially overlapping annotations are trimmed; a CDS that loses its start/stop is flagged. |
| `ReplaceRange(start, end, bases)` | Delete + insert as one undoable command. |
| `AddAnnotation(annotation)` | Adds a feature/primer/CDS/ORF; validates coordinates. |
| `UpdateAnnotation(id, changes)` | Edits name, coordinates, strand, colour, notes, qualifiers. |
| `DeleteAnnotation(id)` | Removes an annotation; notes attached to it are archived, not deleted. |
| `SetTopology(circular/linear)` | Changes topology; warns if annotations wrap the origin and the document becomes linear. |
| `Rename(name)` | Renames the document. |

**Sequence-edit consequences:**

- Mutation overlays are recomputed from the target CDS; if the CDS no longer translates to the same protein, the overlay is marked stale.
- Primer binding sites are recomputed; primers that no longer match are flagged.
- The document's `sequence_hash` changes; the application is notified via `documentChanged`.
- If the document belongs to a plan's base plasmid, the plan is marked stale (§7.7).

### 5.8 File I/O

| Format | Import | Export | Notes |
|---|---|---|---|
| **GenBank** (`.gb`, `.gbk`, `.genbank`) | yes | yes | Biopython `SeqIO`; preserve features, qualifiers, topology, name, notes; convert coordinates at the boundary. |
| **FASTA** (`.fa`, `.fasta`) | yes | yes | Sequence only; annotations are not preserved. |
| **SnapGene** (`.dna`) | yes | no | Read-only via Biopython ≥1.88 `Bio.SeqIO` SnapGene support. Export is deferred; users can export GenBank. |
| **Plain text** | yes | yes | Raw sequence. |
| **Native JSON** (`.primut.json`) | yes | yes | Lossless `PlasmidDocument` round-trip; used for editor autosave and as the plasmid payload inside plan snapshots. |

**Import rules:**

- Unknown or malformed files produce a clear error with the parser's message and the offending line/record where possible.
- Multi-record GenBank/FASTA files open a chooser; the user picks one record, or imports all into separate editor windows.
- A file with no annotations is accepted but flagged "no features/CDS found; select or create a CDS".
- Very large sequences (> 1 Mb) require confirmation; the editor remains usable but some features (6-frame translation) are disabled.

**Export rules:**

- GenBank export writes a valid record with `molecule_type="DNA"`, topology, features, and qualifiers.
- FASTA export writes the uppercase sequence with a descriptive header.
- JSON export is the canonical lossless format and is used by the plan snapshot.

### 5.9 Enzymes, ORFs, and translation

- **Restriction sites:** use `Bio.Restriction` with built-in enzyme sets (e.g. common, all). The user filters by enzyme name or recognition site; selected enzymes are shown as cutsites. This is a viewer/annotation aid, not a digest simulation.
- **ORF detection:** find ORFs on both strands with a configurable minimum length (default 30 aa), standard genetic code, and optional alternative start codons. Results are proposed as annotations; the user accepts selected ORFs.
- **Translation:** target CDS translation is always available; 6-frame translation is optional. The genetic code is configurable in Settings.
- **Auto-annotation:** reuse PriMut's `PlasmidAnnotator` to propose promoters, terminators, origins, markers, and restriction features; show a review dialog with accept/reject per feature. Auto-annotation never overwrites existing annotations without confirmation.

### 5.10 Mutation and note overlays

The editor is also the best place to see what a plan will do. An overlay is a read-only layer supplied by the application:

```python
class MutationMark(BaseModel):
    """One amino-acid mutation rendered on the plasmid."""
    mutation: str                 # "N123G"
    codon_start: int              # 0-based, half-open
    codon_end: int
    wt_codon: str
    mutant_codon: str
    wt_residue: str
    mutant_residue: str
    status: Literal["planned", "achieved", "verified", "failed", "salvage"]


class PrimerMark(BaseModel):
    """A primer binding site rendered on the plasmid."""
    name: str
    sequence: str
    binding_start: int
    binding_end: int
    strand: Literal[-1, 1]
    tm: float | None = None


class NoteMark(BaseModel):
    """A note marker rendered at a position or annotation."""
    note_id: str
    position: int
    excerpt: str
    pinned: bool = False


class EditorOverlay(BaseModel):
    """Read-only plan/variant information drawn over the document."""
    cds_id: str | None = None
    mutations: list[MutationMark] = []
    primers: list[PrimerMark] = []
    notes: list[NoteMark] = []
```

Overlay behaviour:

- Mutation codons are highlighted in the sequence view and marked on the circular/linear maps.
- Hovering a mutation shows WT → mutant codon and residue.
- Primer binding sites are drawn as arcs/boxes; mismatches are flagged.
- Notes appear as pins; clicking opens the note.
- An overlay never edits the document; it is cleared when no plan/variant is open.
- If the overlay's CDS or sequence hash does not match the document, the editor shows a "stale overlay" banner and hides the marks.

### 5.11 Undo, redo, and autosave

- **Undo stack:** command pattern, bounded to 200 commands per document; each command stores enough state to revert.
- **Redo:** cleared on a new edit.
- **Dirty state:** a document is dirty after any command; the window title shows `*`.
- **Autosave:** debounced 500 ms; the editor writes the native JSON to a recovery directory, and the host persists to the database through `saveRequested`. A crash-recovery prompt appears on next start.
- **Explicit save:** `Ctrl+S`; if the document is new, asks for a name and destination.
- **Close guard:** closing a dirty document prompts Save / Discard / Cancel.

### 5.12 Public API

The application embeds the editor through a small, typed API. The editor never knows about plans or SQLModel.

```python
class PlasmidEditorWidget(QWidget):
    """Embeddable Qt plasmid editor."""

    documentChanged = Signal(object)          # PlasmidDocument
    selectionChanged = Signal(object)         # Selection
    annotationActivated = Signal(object)      # Annotation | None
    saveRequested = Signal(object)            # PlasmidDocument
    statusMessage = Signal(str)

    def set_document(self, document: PlasmidDocument, *, read_only: bool = False) -> None: ...
    def document(self) -> PlasmidDocument: ...
    def set_overlay(self, overlay: EditorOverlay | None) -> None: ...
    def set_read_only(self, read_only: bool) -> None: ...
    def set_theme(self, theme: EditorTheme) -> None: ...
    def focus_position(self, position: int) -> None: ...
    def select_range(self, start: int, end: int) -> None: ...
    def open_file(self, path: Path) -> None: ...
    def save_file(self, path: Path, fmt: str | None = None) -> None: ...
```

**Embedding contract:**

- The host owns persistence; the editor emits `documentChanged` and `saveRequested`.
- The host owns the plan/variant; it supplies an `EditorOverlay`.
- The host may put the editor in read-only mode (e.g. viewing a verified variant).
- The editor never opens a database connection and never imports `primut`.
- File dialogs are provided by the editor; the host can also supply a path programmatically.

**Building a variant document.** When the host opens a variant, it constructs a `PlasmidDocument` by:

1. starting from the base plasmid's sequence and annotations,
2. applying the variant's nucleotide edits (or using `Variant.dna` if it is present and verified),
3. replacing the target CDS's translation with the mutant translation,
4. attaching the mutation/primer/note overlay.

If `Variant.dna` and the mutation set disagree, the editor opens in read-only mode and shows a "sequence/mutation mismatch" banner; the user must correct the sequence or the mutation set before editing.

### 5.13 Non-functional requirements

| Requirement | Target |
|---|---|
| Open a 50 kb GenBank plasmid | < 300 ms on a laptop; parsing on a worker thread |
| Pan/zoom circular or linear view | ≥ 30 fps at 50 kb; no full-document reparse on paint |
| Sequence view | Virtualized; only visible rows painted; caret move < 16 ms |
| Memory | < 150 MB for a 100 kb plasmid with 500 annotations |
| Threading | File parsing and auto-annotation on worker threads; painting on the GUI thread |
| Headless testing | Constructs and renders with `QT_QPA_PLATFORM=offscreen` |
| HiDPI | All dimensions scale with the display DPI; no clipped labels |
| Accessibility | Keyboard-only operation; screen-reader names on controls; colourblind-safe palettes; no colour-only status |
| Robustness | Malformed files fail with a clear error; no crash on invalid coordinates |

### 5.14 Explicitly out of scope for v1

- Multi-sequence alignment and pairwise alignment view.
- AB1 chromatogram traces and base-quality display.
- Restriction digest gel simulation.
- PCR simulation (PriMut designs primers; it does not simulate amplification).
- Custom enzyme manager and enzyme sets beyond Biopython's built-in sets.
- Protein sequence editing.
- SnapGene `.dna` export (import only).
- Version history of the plasmid document itself (plan versions cover the campaign history).
- Real-time collaboration.

These are candidates for later modules; they must not delay the mutagenesis workflow.

---

## 6. Stage 3 — Mutations and target variants

### 6.1 Input methods

| Method | Details |
|---|---|
| **Paste list** | One variant per line, comma- or whitespace-separated mutations, e.g. `N123G,L58A` or `N123G L58A`. Blank lines and `#` comments are ignored. |
| **Table editor** | Add/remove rows; each row is a target variant with a label and a mutation list; autocomplete from the CDS protein. |
| **CSV/TSV** | Columns `label`, `mutations`, optional `notes`, `codon_overrides`, `parent_label`. |
| **FASTA** | Protein sequences aligned to the target CDS by Needleman–Wunsch; mutations are extracted automatically. |
| **Existing variants** | Pick constructs from the databank; their mutation sets become targets. |
| **From a parent plan** | Branching: choose a construct from an existing plan; new targets are defined relative to it. |

### 6.2 Mapping mutations onto the CDS

For each mutation:

1. Parse `WT + position + mutant`; validate the residue letters and the position range.
2. Translate the target CDS; check that the WT residue at the position matches the mutation's WT residue.
3. Choose a codon for the mutant residue:
   - default: the codon with the highest usage for the host organism (configurable) or the first valid codon;
   - user override: a specific codon, validated for the mutant residue;
   - avoid creating/removing restriction sites only when the user asks for it.
4. Compute the nucleotide edit (possibly multiple bases) and the resulting codon.
5. Check that the mutation does not accidentally introduce a stop codon or a frameshift.
6. Check for conflicts: two mutations in the same codon, or a mutation whose codon overlaps another mutation's codon.
7. Check for duplicate variants (same mutation set) and merge/reject with a clear message.

### 6.3 Codon specification

- The default codon table is stored in Settings (e.g. *E. coli* K-12).
- Per-mutation codon overrides are stored with the target variant.
- The UI shows the WT codon, the proposed mutant codon, the amino-acid change, and any silent changes.
- A "codon preview" in the editor highlights the affected codons.
- Overrides are preserved through plan versions and exports.

### 6.4 Validation rules

A target variant is **valid** when:

- every mutation parses and maps to the CDS,
- the WT residue matches the translated CDS,
- the mutant codon encodes the requested residue,
- no mutation conflicts with another in the same variant,
- the resulting DNA sequence has no unexpected stop codon before the native stop,
- the variant is not identical to the base plasmid (unless the user explicitly wants a WT control).

Warnings (non-blocking):

- mutation is close to another mutation (< 21 nt) and will be merged into one primer pair,
- mutation creates or destroys a restriction site,
- mutation changes a splice site or a predicted epitope (future),
- variant is already present in the databank (reuse instead of rebuilding).

### 6.5 Notes on variants

Every target variant has a note field and a notes drawer:

- **Quick note:** a single-line remark shown in the variant table (e.g. "expression test failed at 30 °C").
- **Full notes:** timestamped entries with author, tags (`failed`, `sequencing`, `expression`, `ordering`), and pinning.
- **Auto-notes:** the system adds notes for amendments, external reuse, and verification events.
- **Visibility:** notes are searchable in the databank and included in the protocol export.
- **Immutability:** notes are editable, but `modified_at` is recorded; deleting a note archives it rather than removing the audit trail.

### 6.6 Target table

The target table is the bridge between mutations and the plan:

| Column | Meaning |
|---|---|
| Label | Unique variant label; auto-generated from the prefix, editable |
| Mutations | Canonical mutation set |
| Status | planned / in progress / achieved / verified / failed / salvage |
| Verification | none / sequenced / phenotype |
| Source | planned / databank / branch / amendment |
| Notes | Quick note + note count |
| Actions | Edit, duplicate, remove, open in editor, add note |

Bulk actions: add note, set status, export, delete, create plan from selection.

---

## 7. Mutagenesis plans

### 7.1 Plan content

A plan contains:

- **Identity:** name, description, status, owner, timestamps.
- **Inputs:** base plasmid, target CDS, target variants, codon table, primer settings, protocol mode, label prefix, output directory.
- **Graph:** rounds, steps, parent/child constructs, primers.
- **Execution state:** step outcomes, variant status/verification, notes.
- **Provenance:** parent plan (branch), versions, amendments.
- **Exports:** last generated files and their timestamps.

### 7.2 Graph model

A plan version is a DAG:

```
Round 1          Round 2          Round 3
WT ──▶ V1 ──▶ V2 ──▶ V3 (target A)
        │        └──▶ V4 (target B)
        └──▶ V5 ──▶ V6 (target C)
```

- **Node:** a variant (or the base plasmid for the root).
- **Edge (step):** `parent → child`, labelled with the mutations added.
- **Round:** a topological level; all steps in a round can be executed in parallel.
- **Target:** a variant marked as a plan target; targets are leaves or near-leaves.
- **Reuse node:** a variant that already exists and is reused; drawn with a distinct shape/border and labelled with its source.

Graph invariants:

1. The graph is acyclic.
2. Mutations are monotonic: `child.mutations = parent.mutations ∪ step.mutations_added`.
3. `step.mutations_added` is non-empty.
4. A child mutation set appears at most once per version; duplicate plans are merged.
5. Every target is reachable from the root.
6. Every step's parent is available in an earlier round, or is the root.
7. A parent that is not achieved must be produced by an earlier step.
8. Every step belongs to exactly one round.
9. A plan version is immutable once a newer version exists.
10. Every target is a member of the plan's target list; an intermediate may be a subset of several targets.

### 7.3 Plan generation

The planner is a pure module (`primut.planning`) with no Qt or database imports. It receives plain data. The dataclasses below are **planning-layer** types; `primut.io.plan_io` maps them to the SQLModel rows in §10. They intentionally share vocabulary but not identity with the ORM classes.

Input:

```python
@dataclass
class PlannerInput:
    base_plasmid: PlasmidRef
    target_cds: CDSRef
    targets: list[TargetVariant]
    available_constructs: list[AvailableConstruct]  # achieved/verified, databank + other plans
    primer_settings: PrimerSettings
    max_primer_groups_per_step: int = 1          # 1 or 2 primer pairs per reaction
    mode: ProtocolMode = ProtocolMode.STANDARD
    reuse: bool = True
    label_prefix: str = ""
```

The output is a `PlanGraph`:

```python
@dataclass
class PlanGraph:
    root: VariantRef
    steps: list[GraphStep]
    rounds: list[GraphRound]
    targets: list[VariantRef]
    reuse: list[ReuseRecord]
    warnings: list[PlanWarning]
    estimated_reactions: int
    estimated_rounds: int
```

Generation pipeline:

1. **Normalise** target mutation sets; reject duplicates/conflicts.
2. **Collect available constructs**: base plasmid, achieved/verified variants in the databank, achieved/verified variants in other plans, and the chosen branch/amendment restart point.
3. **Find reuse candidates**: any available construct whose mutation set is a subset of a target.
4. **Find shared intermediates**: mutation subsets that occur in ≥ 2 targets and are reachable with fewer total reactions than building each target independently.
5. **Group mutations into primer groups**: mutations within 21 nt merge; a group with > 6 nt changes is split.
6. **Batch groups into steps**: respect `max_primer_groups_per_step` (the UI's "primer pairs per reaction") and primer-group constraints.
7. **Build the DAG**: add steps, merge duplicate child mutation sets, and compute rounds by topological level.
8. **Design primers** for each step against the actual parent sequence.
9. **Score the plan**: total reactions first, rounds second, number of manually designed primers third, warnings fourth.
10. **Attach reuse records and warnings**; return the graph.

The planner is deterministic for a given input. If a user rejects a reuse candidate, the planner re-runs with that candidate excluded.

### 7.4 Build-order optimisation

The optimisation goal is to minimise the number of SDM reactions, then the number of rounds.

- **Shared-mutation identification:** mutations common to multiple targets are identified from the target sets.
- **Greedy intermediate search:** the planner considers mutation subsets that are shared by multiple targets and that can serve as a parent for several downstream variants. It greedily adds the intermediate with the best reaction saving.
- **Databank reuse:** achieved/verified variants are treated as free starting points. A variant that matches a final target is excluded from synthesis; a variant that is a subset of a target becomes a parent.
- **Branch reuse:** constructs from other plans are available; a branched plan starts from its chosen root but may still reuse other achieved constructs.
- **Default template:** the wild-type/base plasmid is the root when no better existing construct is available.

**Example.** For a 20-variant combinatorial library (10 positions × 4 mutations each), a naive sequential workflow requires 80 reactions. PriMut reduces this to 46 reactions by identifying shared intermediates and organising builds into four rounds (4 → 8 → 12 → 20 constructs). The exact numbers depend on the primer grouping and the databank; the planner reports the estimate before the plan is saved.

### 7.5 Reuse rules

Reuse is **cross-project**: any achieved/verified construct in the shared database is a candidate, not only constructs from the current plan. A construct is reusable when:

- it belongs to the same base plasmid (same `sequence_hash` or an explicitly accepted compatible plasmid),
- its target CDS is the same (same coordinates/strand or an explicitly accepted equivalent CDS),
- its mutation set is a subset of the target's mutation set,
- its status is `achieved` or `verified` (planned constructs are not reused unless the user opts in),
- it has no unexpected mutations relative to the target (unless the user accepts them as part of the target).

The plan review screen shows:

- reused constructs and their source (databank, plan, branch),
- reactions saved by each reuse,
- targets that are already satisfied,
- targets that require a new construct,
- warnings for incompatible plasmids/CDS.

### 7.6 Branching mutagenesis routes

Branching is the mechanism for building on older workflows.

**When to branch:**

- A new prediction round wants new targets from an existing construct.
- A different mutation route should be explored without changing the original plan.
- A construct from another project is a better starting point.
- A plan is completed/archived but its constructs remain useful.

**How to branch:**

1. From the dashboard: **Branch** on a plan, or **New plan → Start from existing construct**.
2. Select the source plan/version and the **fork construct** (any achieved/verified variant, or the base plasmid).
3. Name the new plan; the target CDS and base plasmid are inherited (editable with confirmation).
4. Define new targets relative to the fork construct (or absolute mutation sets).
5. The planner treats the fork construct as the root and reuses all other available constructs.
6. Save. The new plan records `parent_plan_id` and `fork_variant_id`.

**Properties:**

- The parent plan is never modified.
- Variants are shared globally; achieving a variant in the branch updates its status everywhere.
- The branch appears in the parent's history and in the dashboard with a branch icon.
- A branch can itself be branched or amended.
- Deleting a branch does not delete shared variants or the parent plan.

**Example:**

```
Plan P1: WT → V1 (N123G) → V2 (N123G,L58A)
Branch P2 from V2:
  targets: V2+K2N (V7), V2+R45K (V8)
  planner reuses V2; only 2 reactions are added.
P1 remains unchanged and can still be completed/archived.
```

### 7.7 Plan versions and staleness

- Every plan starts at version 1 (`reason="initial"`).
- An amendment creates version *n+1*; the previous version is preserved.
- A branch creates a new plan (not a version) with `parent_plan_id`.
- Renaming, changing notes, or recording outcomes does not create a version.
- **Immutability applies to the graph** (steps, targets, primers), not to global variant status or notes. Those are shared across plans and continue to update everywhere.
- Plans reference an **immutable plasmid revision**. Editing a referenced plasmid creates a new `Plasmid` row; the plan continues to reference the original row. The plan detail page shows "Newer plasmid revision available" with **Compare** and **Fork to revision** actions.
- Changing the target CDS requires a **fork** (a new plan) because all mutation coordinates and primers depend on it.
- Changing the **target set** always requires a **branch or a new plan**. Amendments preserve the target set (§8.4.6), so an old version's targets are never silently replaced.
- A plan is **stale** only when a referenced plasmid row was edited in place (legacy/imported data) or when its `sequence_hash` no longer matches. A stale plan cannot be exported as an executable protocol until revalidated or forked.

**Sequence hash rule:** a plan stores the base plasmid's `sequence_hash` at creation. Because referenced plasmid revisions are immutable, the hash normally never changes. If an in-place edit changes it, the plan detail page shows a banner: "Base plasmid changed since this plan was created" with **Revalidate** and **Fork** actions.

### 7.8 Plan review screen

Before saving a plan, the user sees:

- **Inputs summary:** base plasmid, target CDS, target count, codon table, protocol mode.
- **Graph preview:** interactive DAG, zoomable, with reuse nodes highlighted.
- **Rounds table:** steps, parents, mutations added, primers, estimated Tm/GC, warnings.
- **Reuse summary:** which constructs are reused and how many reactions are saved.
- **Warnings:** primer design failures, manual steps, mutations that cannot be merged, targets that already exist, incompatible plasmids.
- **Cost estimate:** reactions, rounds, primers, manual steps.
- **Actions:** Save draft, Activate plan, Back, Cancel.

The review screen is also where the user can:

- exclude a specific reuse candidate and re-plan,
- change `max_primer_groups_per_step`,
- switch standard/colony-based mode,
- edit the label prefix,
- add a plan note.

### 7.9 Plan detail page

Tabs:

| Tab | Content |
|---|---|
| **Overview** | Status, progress, inputs, notes, quick actions (record outcome, branch, amend, export) |
| **Graph** | Interactive DAG; click a node for variant details; right-click for "Branch from here", "Amend from here", "Add note" |
| **Rounds** | Table of rounds/steps; primer details; status; "Record outcome" per step |
| **Variants** | All plan variants with status, verification, notes, editor link |
| **History** | Versions, amendments, branches, outcome events, note events |
| **Export** | Output selection and last export results |

```
┌ 3FCR round 3  [active]   v2   branch of round 2      [Record outcome] [Export] ┐
│ Overview │ Graph │ Rounds │ Variants │ History │ Export                         │
├─────────────────────────────────────────────────────────────────────────────────┤
│ Progress  ███████████░░░░░░  3/7 targets   34/46 reactions                       │
│ Next      Round 3: V2 → V3 (K2N)   [Record outcome]   [Open primers]            │
│ Warnings  1 step needs manual primers · base plasmid unchanged                   │
│ Notes     "Round 3 colony 5: N123G and K2N confirmed, L58A absent."              │
│           [Amend from V3s]  [Branch from V2]                                    │
└─────────────────────────────────────────────────────────────────────────────────┘
```

The graph is generated by a pure module (`primut.planning.graph_svg` or a Qt painter) and always uses shape + line style + label in addition to colour.

---

## 8. Execution, recording, and amendment

### 8.1 Recording a round

For each step, the user records:

- **Outcome:** `achieved`, `partial`, `failed`, or `skipped`.
- **Observed mutations:** which intended mutations are present in the clone (checkboxes).
- **Unexpected mutations:** any additional mutations found (if sequenced).
- **Verification:** `none`, `sequenced`, `phenotype`.
- **Note:** free text, tags, optional attachment reference.
- **Clone label:** the physical clone ID (optional but recommended).

Recording is per step, not per plan. A round's status is derived:

- `completed`: all steps achieved or satisfied.
- `partially_completed`: at least one achieved and at least one failed/partial.
- `failed`: all steps failed.
- `running`: at least one step in progress.

### 8.2 Per-mutation outcomes

A step may introduce several mutations. The outcome dialog lists each intended mutation:

```
N123G   [x] present   [ ] absent
L58A    [ ] present   [x] absent
K2N     [x] present   [ ] absent
```

The user can also add an unexpected mutation found by sequencing. The dialog validates that the observed set is consistent with the step's parent and the clone's sequence (if supplied).

**Outcome semantics:**

- All intended mutations present → step **achieved**; child variant **achieved** (or **verified** if sequenced).
- Some intended mutations present → step **partial**; a **salvage construct** can be created from the confirmed set.
- None present → step **failed**; the parent remains the restart candidate.
- Mutations present that were not intended → record them; if verified, the salvage construct carries them and the plan warns about extra mutations.

### 8.3 Notes and remarks

Notes are first-class records:

- **Plan note:** campaign-level context ("round 2 uses the new Q5 lot").
- **Variant note:** "clone 3 has N123G but not L58A; re-amend".
- **Step note:** "PCR worked at 68 °C; colony 5 was sequenced".
- **Plasmid note:** "backbone from lab stock 2024-11".
- **Annotation note:** "this primer was ordered with a 5' phosphate".

Notes have:

- `body` (plain text with line breaks; no rich text in v1),
- `author` (from Settings, default OS user),
- `tags` (comma-separated, searchable),
- `pinned` (shown first),
- `created_at` / `modified_at`,
- `archived` (soft delete).

Notes are exported in the protocol and are searchable from the dashboard, databank, and editor. An amendment automatically creates a note with the reason and the restart point.

### 8.4 The amend path

The amend path is used when a mutagenesis step did not produce the intended variant. The key rule: **do not restart from the beginning unless the user chooses to**. Successful mutations and constructs are retained.

#### 8.4.1 When to amend

Amend when:

- a step failed or was only partially successful,
- the target set is unchanged,
- the user wants to continue the same campaign with an auditable version.

Branch instead when:

- the target set changes,
- the restart point belongs to another plan,
- the user wants to keep the current plan untouched.

#### 8.4.2 Restart-point selection

The amend dialog shows a **restart-point picker** containing:

- the base plasmid (start over),
- every achieved/verified variant in the plan,
- every salvage construct created from partial clones,
- every achieved/verified construct in the databank or other plans (branch if selected),
- the failed step's parent.

For each candidate, show:

- mutation set and count,
- status and verification,
- distance from the failed step (if in the same plan),
- whether it is an ancestor of the failed step,
- whether its mutations are a subset of each remaining target,
- estimated reactions if replanned from here.

**Default selection:** the **salvage construct** from the failed step if one was created from a sequenced clone and its mutations are a subset of the remaining targets; otherwise the most downstream **verified** construct that is an ancestor of the failed step and whose mutations are a subset of the remaining targets; otherwise the failed step's parent. If the parent is not verified, mark the choice with a warning.

**Never default to the base plasmid** unless no other candidate exists. The base plasmid is always available as an explicit choice.

#### 8.4.3 Partial clones and salvage constructs

A partial clone is a real outcome: the reaction introduced some of the intended mutations. PriMut must be able to use it.

1. The user records the observed mutations and verification status.
2. If the clone is sequenced and carries a subset of the intended mutations (plus possibly unexpected mutations), PriMut offers **Create salvage construct**.
3. The salvage construct gets:
   - a new label (e.g. `V3-salvage` or the clone label),
   - the confirmed mutation set,
   - the actual DNA sequence if supplied, otherwise the sequence derived from the parent + confirmed mutations,
   - status `salvage`, verification `sequenced` or `none`,
   - a note describing the origin (failed step, clone, observed mutations).
4. The salvage construct appears in the plan graph and the databank, and can be chosen as a restart point.
5. If the clone carries unexpected mutations, the plan warns that a target containing only the intended mutations cannot be reached from this salvage construct without removing them; the user can accept the extra mutations as part of the target or choose another restart point.

#### 8.4.4 Amendment algorithm

Input:

- the current plan version,
- the failed/partial step,
- the observed outcome (per-mutation),
- the chosen restart construct,
- the unchanged target list.

Steps:

1. **Validate the restart construct:** it must belong to the same base plasmid/CDS and its mutation set must be a subset of every target it will be used for. Warn if it is unverified or carries extra mutations. If the chosen construct belongs to another plan, the UI switches to **Branch** instead; the algorithm below applies only within the plan.
2. **Create/find the salvage construct** if the restart point is a partial clone.
3. **Mark the failed step and its descendants as `superseded`** in the new version. Other branches remain valid.
4. **Compute remaining targets:** for each target, `remaining = target.mutations − restart.mutations`. Targets already satisfied by the restart construct become satisfied with zero reactions.
5. **Replan** from the restart construct using the normal planner, with all achieved/verified constructs (including sibling branches and other plans) available for reuse.
6. **Merge** the new steps into the graph, reusing existing nodes where the mutation set matches.
7. **Create a new plan version** (`reason="amend"`) with an `Amendment` record:
   - failed step,
   - base version,
   - restart construct,
   - retained mutations,
   - abandoned mutations,
   - reason/note,
   - new version.
8. **Update statuses:** the failed step remains visible as `failed` in the old version and `superseded` in the new version; the new steps are `planned`.
9. **Show a diff:** retained mutations, remaining mutations, reactions saved, targets already satisfied, warnings.
10. **Save** (or cancel, which discards the new version).

Pseudocode:

```python
def amend(plan, version, failed_step, observed, restart, targets):
    salvage = maybe_create_salvage(observed, restart)
    root = salvage or restart
    validate_restart(root, targets)

    new_version = version.clone(reason="amend")
    new_version.mark_superseded(failed_step, descendants=True)

    remaining_targets = [
        target for target in targets
        if not target.mutations.issubset(root.mutations)
    ]
    graph = planner.plan(
        root=root,
        targets=remaining_targets,
        available=achieved_and_verified_constructs(),
        reuse=True,
    )
    new_version.merge(graph)
    amendment = Amendment(
        plan=plan,
        base_version=version,
        failed_step=failed_step,
        restart_construct=root,
        retained_mutations=root.mutations & failed_step.intended_mutations,
        abandoned_mutations=failed_step.intended_mutations - root.mutations,
        new_version=new_version,
        reason=observed.note,
    )
    return new_version, amendment
```

#### 8.4.5 Amendment UI flow

```
Step V2 → V3 (failed)
  [Record outcome]
    intended: N123G [x] present, L58A [ ] absent, K2N [x] present
    verification: sequenced
    note: "clone 5; L58A not present"
  [Create salvage construct V3s: N123G,K2N]
  [Amend plan]
    restart point: V3s (2 of 3 mutations retained)
    remaining: L58A
    plan preview: 1 reaction, 1 round, 2 reactions saved
    reason: "L58A failed; N123G and K2N confirmed"
  [Confirm]
    → plan version 4
    → failed step superseded
    → new step V3s → V3 (L58A)
    → note added automatically
```

If the user chooses the original parent instead, the preview shows the cost of going back; the UI does not hide it, but it does not force it.

#### 8.4.6 Amendment invariants

1. The target set is unchanged by an amendment. Changing targets requires a branch or a new plan.
2. The base plasmid and target CDS are unchanged. Changing them requires a fork.
3. The restart construct's mutations are a subset of each remaining target (or the extra mutations are accepted explicitly).
4. The failed step remains in the previous version; it is never deleted.
5. The new version is complete: every target is either satisfied by the restart construct or reachable by a step.
6. Achieved/verified constructs outside the failed branch are reused, not rebuilt.
7. The amendment record links old version, failed step, restart construct, and new version.
8. A note is created automatically; the user can add more notes.

#### 8.4.7 Worked example: partial success

Targets:

- `A = N123G,L58A,K2N`
- `B = N123G,L58A`
- `C = N123G`

Plan:

```
Round 1: WT → V1 (N123G)                  achieved
Round 2: V1 → V2 (N123G,L58A)             achieved
Round 3: V2 → V3 (N123G,L58A,K2N)         failed
```

Observed clone for V3: `N123G` and `K2N` present, `L58A` absent (inherited `L58A` was lost or the clone is a revertant). The clone is sequenced.

Naive restart from WT would require 6 reactions (3 for A, 2 for B, 1 for C). The amend path:

- Create salvage `V3s = N123G,K2N`.
- Restart from `V3s`.
- Remaining target A: `L58A`; target B: `L58A`; target C: already satisfied.
- Replan: `V3s → B` (adds L58A) and `V3s → A` (adds L58A, then K2N in a second step, or directly if the primer group allows it). Two reactions cover A and B; C needs none.

The plan now has a new version; the failed round remains in the history. The user did not lose the successful `N123G` and `K2N` mutations.

#### 8.4.8 Worked example: another mutation worked

Suppose the failed round intended `N123G,L58A,K2N` from the wild type, and a different clone from the same round is `N123G,L58A` (K2N absent). That clone is exactly the existing construct `V2`. The user can restart from `V2` and replan only `K2N`; no salvage construct is needed. PriMut matches the observed mutation set to an existing construct automatically.

This is the case the specification explicitly supports: **other mutations may have worked in the meantime**, so the best restart point is not always the parent or the original intermediate.

### 8.5 Branch vs. amend vs. duplicate

| Situation | Action | Result |
|---|---|---|
| Step failed; targets unchanged; restart inside the plan | **Amend** | New plan version; old version preserved |
| Step failed; restart construct is in another plan | **Branch** | New plan with `parent_plan_id`; old plan untouched |
| New prediction round wants new targets from an achieved construct | **Branch** | New plan rooted at the construct |
| Explore an alternative route for the same targets | **Branch** | New plan; compare outcomes later |
| Copy a plan for a different plasmid/CDS | **Duplicate** | New plan; inputs editable; no shared execution history |
| Correct a typo in a note or label | **Edit** | No version created |
| Change the target list after execution started | **Branch** or **new plan** | Old targets and outcomes are preserved in the old plan |

### 8.6 Progress and completion

- **Target progress:** a target counts as done when its variant is `achieved` or `verified`.
- **Step progress:** a step counts as done when `achieved` or `satisfied` (reused from outside).
- **Plan completion:** all targets done. The plan status becomes `completed` automatically, with a confirmation if any target is only `achieved` (not verified).
- **Partial completion:** the overview shows `x/y targets`, `x/y reactions`, and a list of blockers.
- **External reuse:** if a target is achieved outside the plan, the plan marks the corresponding step `satisfied` and records the source.

---

## 9. Primer design

Primer design remains PriMut's core domain logic, but it is now invoked per plan step against the **actual parent construct** (which may be a salvage or branch construct).

### 9.1 Design parameters

| Parameter | Default |
|---|---|
| Minimum primer length | 30 nt |
| Minimum 3′ extension | 15 nt |
| Maximum primer length | 45 nt |
| Target Tm | 68 °C |
| Tm floor | 55 °C |
| Max forward/reverse Tm difference | 3 °C |
| Mutation merge distance | 21 nt |
| Max nucleotide changes per primer | 6 |
| GC optimal | 40–60 % |
| GC acceptable | 60–70 % |
| GC warning | < 40 % or > 70 % |
| Primer pairs per reaction | 1 (optionally 2) |

Tm is calculated with the nearest-neighbour method via `primer3-py`. If `primer3-py` is unavailable or broken, Tm returns `0.0` and the GUI shows a warning banner; the user can still enter primers manually.

### 9.2 Mutation merging

- Mutations within **21 nt** of each other are merged into one primer pair.
- If a merged group would introduce **more than 6 nt changes**, it is split into two primers.
- A mutation may belong to only one primer group; conflicts are reported.
- The grouping is recomputed when the plan is amended, because the parent sequence may differ.

### 9.3 Overlap selection

For each mutation group, an overlap of up to **15 nt** is selected by a scoring function that:

1. maximises the number of mutations inside the overlap,
2. ensures flanking sequence on both sides (minimum 4 nt; hard cutoff 2 nt),
3. penalises mutations outside the overlap,
4. minimises deviation from the target Tm.

If the 15 nt overlap cannot satisfy the flank constraints, the algorithm extends by up to 2 nt before falling back to a centred overlap. The reverse primer is the reverse complement of the overlap.

### 9.4 Iterative extension

Forward and reverse extensions are added one base at a time until both primers reach the target Tm with a difference ≤ 3 °C, constrained by the min/max primer length. The primer pair is rejected if:

- it cannot reach the Tm window,
- it contains a homopolymer run above the configured limit,
- it forms a strong hairpin/dimer (primer3 check),
- it binds more than once in the plasmid (off-target warning; blocking for whole-plasmid reactions),
- it introduces an unintended mutation in the template.

### 9.5 Multi-step builds

When a variant requires multiple sequential primer sets, each subsequent primer is designed on the **already-mutated sequence** from the previous step, not on the wild type. This prevents reverse mutations and ensures the primers match the actual template.

### 9.6 Manual primers and failures

- If automatic design fails, the step is marked `needs_manual_design`; the plan is still valid.
- The user can enter forward/reverse primers manually; PriMut validates the binding site, Tm, GC, and mutations covered.
- A manually designed primer is stored with the step and included in exports.
- A warning is shown in the plan review and on the step card.
- **Primer reuse:** a saved primer set (from the primer library or an older plan step) is proposed when its binding site and covered mutations match the new step's parent sequence exactly. If the parent context differs, the primer is redesigned; the user can still choose the saved primer manually with a warning.

### 9.7 Primer models

```python
class PrimerSet(BaseModel):
    """One SDM primer pair covering one or more mutations."""
    forward: str
    reverse: str
    forward_tm: float
    reverse_tm: float
    forward_gc: float
    reverse_gc: float
    mutations: list[str]
    binding_start: int
    binding_end: int
    overlap_start: int
    overlap_end: int
    warnings: list[str] = []
    manual: bool = False
```

Primer sets are serialised to JSON in the plan step and exported to CSV/JSON.

---

## 10. Database schema

### 10.1 Principles

- SQLite via SQLModel; no server.
- One database file (default `~/.primut/primut.db`, overridable per project).
- All writes transactional.
- Plan versions and amendments are auditable; shared variants are global.
- Schema migrations are versioned and idempotent.
- The editor document is stored as JSON; structured planning entities are relational.

### 10.2 Core tables

```python
from datetime import datetime
from sqlmodel import Field, SQLModel


class _RecordBase(SQLModel):
    """Common audit fields shared by all persisted records."""
    id: int | None = Field(default=None, primary_key=True)
    created_at: datetime = Field(default_factory=datetime.now)
    modified_at: datetime | None = None


class Plasmid(_RecordBase, table=True):
    """A DNA molecule with annotations (base plasmid, backbone, or construct)."""
    name: str = Field(index=True)
    sequence: str
    topology: str = "circular"                 # circular | linear
    annotations_json: str = "[]"               # editor document annotations
    description: str = ""
    source: str = ""                           # file, fetch, composed, databank
    sequence_hash: str = Field(index=True)
    revision: int = 1
    parent_plasmid_id: int | None = Field(default=None, foreign_key="plasmid.id")
    is_reference: bool = False


class CodingSequence(_RecordBase, table=True):
    """A CDS annotation on a plasmid; one may be the target of a plan."""
    plasmid_id: int = Field(foreign_key="plasmid.id", index=True)
    name: str
    start: int                                 # 0-based, half-open
    end: int
    strand: int = 1                            # +1 | -1
    frame: int = 0
    protein: str | None = None
    is_target: bool = False
    is_active: bool = True                       # false = retired projection, kept for history


class Variant(_RecordBase, table=True):
    """A construct with a defined mutation set, planned or achieved."""
    label: str = Field(index=True, unique=True)
    plasmid_id: int = Field(foreign_key="plasmid.id", index=True)
    cds_id: int | None = Field(default=None, foreign_key="codingsequence.id")
    mutations: str = Field(default="", index=True)   # canonical "K2N,L58A"
    dna: str | None = None
    sequence_hash: str = Field(default="", index=True)
    status: str = Field(default="planned", index=True)  # planned|in_progress|achieved|verified|failed|salvage|abandoned
    verification: str = "none"                 # none | sequenced | phenotype
    origin: str = "databank"                   # databank | plan | amendment | branch | import
    notes: str = ""                            # quick note; full notes in Note


class Primer(_RecordBase, table=True):
    """A saved primer that can be reused across plans."""
    name: str = Field(index=True)
    sequence: str = Field(index=True)
    tm: float | None = None
    gc: float | None = None
    source: str = "manual"                     # manual | plan | import
    notes: str = ""
```

### 10.3 Planning tables

```python
class MutagenesisPlan(_RecordBase, table=True):
    """A mutagenesis campaign."""
    name: str = Field(index=True)
    base_plasmid_id: int = Field(foreign_key="plasmid.id")
    target_cds_id: int = Field(foreign_key="codingsequence.id")
    base_sequence_hash: str = ""
    parent_plan_id: int | None = Field(default=None, foreign_key="mutagenesisplan.id")
    fork_variant_id: int | None = Field(default=None, foreign_key="variant.id")
    status: str = Field(default="draft", index=True)
    description: str = ""
    settings_json: str = "{}"                  # primer settings, mode, prefix, output dir
    current_version: int = 1                   # version number, resolved through PlanVersion


class PlanVersion(_RecordBase, table=True):
    """An immutable snapshot of a plan graph."""
    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    version: int
    parent_version_id: int | None = Field(default=None, foreign_key="planversion.id")
    reason: str = "initial"                    # initial | amend | replan | import
    note: str = ""


class PlanTarget(_RecordBase, table=True):
    """A target variant of a plan."""
    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    variant_id: int = Field(foreign_key="variant.id")
    target_index: int = 0


class PlanStep(_RecordBase, table=True):
    """One SDM reaction in a plan version."""
    plan_version_id: int = Field(foreign_key="planversion.id", index=True)
    round_number: int = 1
    order_in_round: int = 0
    parent_variant_id: int | None = Field(default=None, foreign_key="variant.id")  # None = base plasmid
    child_variant_id: int = Field(foreign_key="variant.id")
    mutations_added: str = ""                  # canonical, comma-separated
    primer_set_json: str = "{}"
    mode: str = "standard"                     # standard | colony_based
    status: str = Field(default="planned", index=True)  # planned|running|achieved|partial|failed|skipped|superseded|satisfied
    notes: str = ""


class StepOutcome(_RecordBase, table=True):
    """What actually happened in a step."""
    step_id: int = Field(foreign_key="planstep.id", index=True)
    outcome: str = "achieved"                  # achieved | partial | failed | skipped
    observed_mutations: str = ""               # confirmed in the clone
    unexpected_mutations: str = ""
    sequence_verified: bool = False
    clone_label: str = ""
    recorded_by: str = ""
    note_id: int | None = Field(default=None, foreign_key="note.id")


class Amendment(_RecordBase, table=True):
    """A recorded amendment of a plan after a failed/partial step."""
    plan_id: int = Field(foreign_key="mutagenesisplan.id", index=True)
    base_version_id: int = Field(foreign_key="planversion.id")
    new_version_id: int = Field(foreign_key="planversion.id")
    failed_step_id: int | None = Field(default=None, foreign_key="planstep.id")
    restart_variant_id: int | None = Field(default=None, foreign_key="variant.id")
    retained_mutations: str = ""
    abandoned_mutations: str = ""
    reason: str = ""
```

### 10.4 Notes

```python
class Note(_RecordBase, table=True):
    """A timestamped remark attached to a plan, variant, step, plasmid, or annotation."""
    subject_type: str = Field(index=True)      # plan | variant | step | plasmid | annotation
    subject_id: str = Field(index=True)        # decimal row id, or annotation UUID
    body: str
    author: str = ""
    tags: str = ""                             # comma-separated
    pinned: bool = False
    archived: bool = False
```

Index: `(subject_type, subject_id, archived)`.

`subject_id` is stored as a string: integer row IDs use their decimal representation, and editor annotation IDs use the annotation UUID. This keeps one note table for all subjects without a nullable foreign key per subject type.

**Why a polymorphic note table?**

- One note UI, search, and export path for every subject.
- No nullable note columns on every table.
- Soft delete preserves the audit trail.
- The trade-off is no database-level foreign key on `subject_id`; the application validates the subject and cleans up orphaned notes during migration/repair.

### 10.5 Relationships

```
Plasmid 1 ──< CodingSequence
Plasmid 1 ──< Variant
MutagenesisPlan 1 ──< PlanVersion 1 ──< PlanStep >── Variant
MutagenesisPlan 1 ──< PlanTarget >── Variant
PlanStep 1 ──< StepOutcome
MutagenesisPlan 1 ──< Amendment
Note >── plan | variant | step | plasmid | annotation   (polymorphic)
```

- A `Variant` is global: it can be a target, a step child, or a databank entry.
- A `PlanStep` references a `Variant` child; if the child does not exist yet, `plan_io` creates it with status `planned`.
- A `PlanVersion` owns its steps; old versions are never mutated.
- `PlanTarget` is plan-level; amendments do not change targets.
- `Primer` is a standalone library row; steps store their own `PrimerSet` JSON, and the library is for reuse/search, not a foreign-key dependency.

### 10.6 Indexes and constraints

- `Variant.label` unique.
- `Variant.sequence_hash` indexed for dedupe.
- `Variant.mutations` indexed; a canonical form is enforced in the application.
- `Primer.name` and `Primer.sequence` indexed for search.
- `Plasmid.sequence_hash` indexed.
- `PlanVersion(plan_id, version)` unique.
- `PlanStep(plan_version_id, round_number, order_in_round)` indexed.
- `Note(subject_type, subject_id, archived)` indexed.
- `StepOutcome.step_id` indexed.

SQLite does not enforce all of these as database constraints; the application validates on write and the migration/repair command checks them.

### 10.7 Migrations

- Use a `schema_version` table (or `PRAGMA user_version`) and idempotent migration functions in `src/primut/io/migrations.py`.
- Before any migration, copy the database to `primut.db.bak-YYYYMMDD-HHMMSS`.
- v1 → v2 migration:
  - `WildtypeSequence` → `Plasmid` (name, sequence, protein; topology defaults to `linear`, user can change). If `dna` is null but `protein` exists, create a protein-only placeholder (empty sequence, flagged for completion) instead of failing the migration.
  - `Variant` → `Variant` with `label`, `mutations`, `dna`, `plasmid_id` from `wt_label`, status `achieved`, verification `none`, origin `databank`. If `wt_label` is null or unknown, create/reuse an "imported" reference plasmid and flag the variant for review.
  - Create the plan tables; no plans are created automatically.
- The migration is covered by tests with a v1 fixture database.

### 10.8 Undo

- The editor has its own command stack (session-scoped).
- The databank keeps an in-memory undo stack of row snapshots for the last mutating operation, as before.
- Plan operations are auditable through versions/amendments; there is no destructive "undo plan" button. A mistaken amendment is corrected by another amendment or by reverting to a previous version (which creates a new version with `reason="replan"`).
- Database backups are the recovery mechanism for catastrophic errors; the UI exposes "Back up database" in Settings.

### 10.9 Concurrency and integrity

- Single-user desktop app; SQLite WAL mode for responsiveness.
- Each operation uses a short transaction; the GUI never holds a transaction open while waiting for user input.
- A plan version is written in one transaction with its steps and targets.
- Referenced variants cannot be hard-deleted; they are archived or detached.
- Orphaned notes are repaired by a maintenance command.

---

## 11. Output and export

### 11.1 Output set

| Output | Format | Contents |
|---|---|---|
| **Protocol** | HTML (primary) | Plan header, inputs, rounds, steps, primers, variant notes, amendment history, execution checklist |
| **Protocol PDF** | PDF | Same model as HTML; A4, multi-page, base-14 fonts; pure-stdlib writer |
| **Protocol data** | JSON | Complete serialisable plan, graph, variants, primers, outcomes, notes |
| **Plan graph** | SVG (and PNG via Qt) | Publication-style DAG with status shapes and branch/amend provenance |
| **Primer list** | CSV, JSON, TXT | Sequence, Tm, GC, length, mutations, binding site, warnings |
| **Variant list** | CSV, JSON | Label, mutations, status, verification, notes |
| **Label sheet** | PDF | Herma 10900 labels for selected variants |
| **Plan snapshot** | `.primut-plan.json` | Lossless plan + plasmid documents for archiving/re-import |

### 11.2 Export strategy

All outputs are rendered from one serialisable model:

- `Protocol` (pydantic) is the single source of truth for HTML, PDF, and JSON.
- The HTML is self-contained: inline CSS, no JavaScript, no external fonts.
- The PDF uses the existing pure-standard-library writer; no `reportlab`, no browser.
- The graph is rendered from the same graph model used by the GUI; SVG is the primary vector format.
- Each format can be enabled/disabled independently.
- The output directory is stored per plan and shown before export.
- The export result records paths, timestamps, and a hash of the plan version.

### 11.3 Protocol content

The protocol is organised by round and step:

- **Header:** plan name, version, status, base plasmid, target CDS, operator, date, parent plan/branch.
- **Inputs and validation:** mutation table, codon overrides, warnings.
- **Reuse summary:** constructs reused and their sources.
- **Rounds:** for each step:
  - parent construct, mutations added, child label,
  - forward/reverse primers with Tm/GC,
  - protocol mode (standard/colony-based),
  - status and outcome (if executed),
  - notes.
- **Variant notes:** all notes, grouped by variant.
- **Amendment history:** versions, restart points, retained/abandoned mutations, reasons.
- **Execution checklist:** checkboxes for each step, colony labels, sequencing status.
- **Appendix:** primer list, label sheet reference, plan graph.

### 11.4 Supporting tools

These remain available but are not part of the core plan graph:

- **SLiCE/Gibson assembly designer:** designs overlapping fragments for building the base plasmid; the resulting sequence can be exported/imported into the editor. Inspired by the cited gene-assembly literature ([NAR 2014](https://academic.oup.com/nar/article-abstract/42/W1/W395/2435296), [CSBJ 2023](https://spj.science.org/doi/abs/10.1016/j.csbj.2023.09.013)).
- **Gene assembly primer design:** for PCR-based assembly of larger constructs.
- **Protein utilities:** translation, mutation extraction from aligned FASTA, 1/3-letter formatting.
- **Colony-based protocol:** a protocol mode that uses colonies directly as PCR template, saving one working day per round.
- **Label printing:** Herma 10900 barcode labels.
- **Primer library:** store, search, and reuse primers across plans.

---

## 12. GUI specification

### 12.1 Design principles

1. **Plan-first, not page-first.** The dashboard, wizard, and plan detail are the primary surfaces. The editor is a tool inside the workflow.
2. **One primary action per screen.** The wizard advances; the plan detail shows the next action (record outcome, resolve warning, export).
3. **Modern, calm, breathable.** Flat cards, rounded corners, generous spacing, dark mode default, light/high-contrast options.
4. **Responsive.** Long operations run in `QThread` workers; the UI never blocks.
5. **Resolution-aware.** Fonts and fixed dimensions scale with DPI (96 dpi baseline, clamped).
6. **Accessible.** Keyboard navigation, screen-reader names, no colour-only status, colourblind-safe palettes.
7. **Consistent navigation.** Small sidebar; plan tabs; breadcrumbs.

### 12.2 Pages

| Page | Purpose |
|---|---|
| **Plans dashboard** | Recent plans, progress, quick actions, new plan, branch |
| **New Plan wizard** | Base sequence → plasmid → mutations → review |
| **Plan detail** | Overview, graph, rounds, variants, history, export |
| **Plasmid editor** | Standalone or embedded editor with overlays |
| **Databank** | Search/filter all variants and plasmids; notes, status, verification; edit, archive/delete, undo last change |
| **Primers** | Primer library and manual primer entry |
| **Settings** | Appearance, genetic code, codon usage, primer defaults, database, user name |
| **Help** | Workflow explanation, keyboard shortcuts, OVE attribution, diagnostics |

### 12.3 New Plan wizard

Progress indicator:

```
[1 Base sequence] —— [2 Plasmid] —— [3 Mutations] —— [4 Review]
```

**Step 1 — Base sequence**

- Cards: Paste, Upload, Fetch, Existing.
- A sequence preview with length, topology guess, and translation.
- Validation banner.
- "I have a plasmid" vs "I only have a gene" toggle.
- Back/Cancel; Continue.

**Step 2 — Plasmid**

- If a plasmid was imported: the editor opens with the plasmid; the right panel asks the user to select the target CDS.
- If only a gene was supplied: choose "linear gene template" or "compose with backbone"; composition controls appear.
- The editor's inspector shows CDS candidates (start/stop/frame) and a "Set as target CDS" action.
- Validation checklist: CDS selected, start/stop, translation, topology.
- Continue.

**Step 3 — Mutations**

- Target table with add/paste/import.
- Per-variant notes and codon overrides.
- Validation badges.
- "Reuse existing variants" suggestions.
- Continue.

**Step 4 — Review**

- Plan graph preview, rounds, reuse summary, warnings, cost estimate.
- Plan name, label prefix, protocol mode, max primer groups/step.
- Save draft / Activate.

### 12.4 Plan detail interactions

- **Record outcome** is the primary action on active plans; it opens the per-mutation dialog (§8.2).
- **Amend** is offered when a step is failed/partial; it opens the restart-point picker (§8.4.5).
- **Branch from here** is available on any achieved/verified node and on the plan header.
- **Add note** is available on the plan, any variant, any step, and any graph node.
- **Open in editor** shows the variant's plasmid with the mutation overlay and primer binding sites.

### 12.5 Colour and accessibility

Seven schemes:

| Scheme | Description |
|---|---|
| Dark (default) | Dark background, light text |
| Light | Light background, dark text |
| High contrast | Maximum foreground/background separation |
| Deuteranopia-safe | Blue/orange palette; no red/green distinctions |
| Protanopia-safe | Red-green-safe palette |
| Tritanopia-safe | Blue-yellow-safe palette |
| Achromatopsia-safe | Monochrome + patterns + labels |

Rules:

- Status is always encoded by **label + shape/icon + colour**, never colour alone.
- Variant status: planned = hollow circle; achieved = filled circle; verified = filled circle + check; failed = cross; salvage = dashed circle + "S".
- Amendment nodes use a dashed border and an "AMEND" badge.
- Branch nodes use a double border and a "BRANCH" badge.
- GC content uses text ("optimal/acceptable/warning") plus colour.
- The palette is validated for contrast and CVD distinguishability (CVDsim or equivalent); adjacent status colours remain distinguishable under the target deficiency.
- The scheme is persisted in `ConfigManager` and applied at runtime.

### 12.6 Keyboard and focus

- Tab order follows the visual order.
- The editor has its own focus scope; shortcuts do not leak into the host when the editor is not focused.
- `Esc` closes dialogs; `Ctrl+Enter` confirms the primary action in the wizard.
- A shortcuts cheat sheet is available in Help.

### 12.7 Error presentation

- **Inline validation:** next to the field, with a short reason.
- **Banner:** plan-level warnings (stale plan, primer failure, incompatible plasmid).
- **Dialog:** blocking errors (cannot parse file, database unavailable).
- **Log:** a diagnostics panel with the last error and a "Copy diagnostics" button.
- Never show a raw traceback in the UI; log it and show a friendly message with a details toggle.

---

## 13. Architecture

### 13.1 Packages and dependency direction

```
primut (app)
├── primut.gui            PySide6 pages, wizard, dashboard, plan detail
├── primut.planning       pure planner, graph, amend algorithm
├── primut.core           sequence, mutation, primer design, annotation, fetch
├── primut.io             SQLModel, migrations, file I/O, editor adapter
├── primut.protocol       HTML/PDF/JSON export
└── primut_plasmid_editor (separate package)
    ├── model             pure pydantic document model
    ├── io                GenBank/FASTA/SnapGene/JSON
    ├── view              Qt painting
    └── widgets           editor, toolbar, inspector, dialogs
```

**Rules:**

- `primut.planning` is pure: no Qt, no database, no file I/O.
- `primut.core` is pure: no Qt, no database.
- `primut.io` is the only **application** layer that touches SQLite and the application's files; the editor package owns its own import/export files.
- `primut.gui` calls `planning` + `io`; it contains no domain logic.
- `primut_plasmid_editor` imports neither `primut` nor SQLModel.
- The editor adapter (`primut.io.plasmid_io`) converts between `PlasmidDocument` and `Plasmid`/`CodingSequence` rows.

### 13.2 Module map (application)

```
src/primut/
├── main.py                     # entry point: GUI default, --cli
├── core/
│   ├── sequence.py             # translation, GC, reverse complement
│   ├── mutation.py             # parse/normalise/validate mutations
│   ├── alignment.py            # mutation extraction from aligned FASTA
│   ├── primer_design.py        # SDM primer design
│   ├── slice_design.py         # SLiCE/Gibson assembly
│   ├── plasmid_annotate.py     # auto-annotation
│   └── config.py               # settings
├── planning/
│   ├── model.py                # PlanGraph, PlanStep, PlanRound, ReuseRecord
│   ├── planner.py              # build-order optimisation
│   ├── amend.py                # amendment algorithm
│   ├── branch.py               # branch creation
│   └── graph_svg.py            # pure graph rendering (SVG)
├── protocol_model.py           # Protocol, ProtocolRound, ProtocolStep (pydantic)
├── protocol.py                 # export facade
├── protocol_html.py
├── protocol_pdf.py
├── io/
│   ├── db.py                   # SQLModel engine/session
│   ├── migrations.py           # schema versioning
│   ├── plasmid_io.py           # PlasmidDocument <-> DB rows
│   ├── plan_io.py              # plan/version/step persistence
│   ├── variant_io.py           # databank CRUD
│   ├── note_io.py              # note CRUD/search
│   ├── fasta.py
│   └── primer_io.py
└── gui/
    ├── app.py                  # QMainWindow, navigation, startup decision
    ├── theme.py
    ├── widgets.py
    ├── display.py
    ├── dialogs.py
    └── pages/
        ├── plan_dashboard_page.py
        ├── new_plan_wizard.py
        ├── plan_detail_page.py
        ├── plasmid_editor_page.py
        ├── databank_page.py
        ├── primer_page.py
        ├── settings_page.py
        └── help_page.py
```

### 13.3 Data flow: create a plan

```
sequence file ──▶ editor package ──▶ PlasmidDocument
                                      │
                                      ▼
                              plasmid_io.save()
                                      │
                                      ▼
                          Plasmid + CodingSequence rows
                                      │
mutations ──▶ mutation parser ──▶ target Variants
                                      │
                                      ▼
                         planning.planner.plan(PlannerInput)
                                      │
                                      ▼
                                PlanGraph
                                      │
                                      ▼
                         plan_io.save(version, steps, targets)
                                      │
                                      ▼
                         GUI plan detail / exports
```

### 13.4 Data flow: record outcome and amend

```
StepOutcome dialog ──▶ StepOutcome row
                         │
                         ├── all intended mutations present → Variant achieved/verified
                         ├── partial → offer salvage Variant
                         └── failed → offer amend/branch
                                           │
                                           ▼
                                    planning.amend.amend()
                                           │
                                           ▼
                                    new PlanVersion + Amendment
                                           │
                                           ▼
                                    updated graph + note
```

### 13.5 Threading

- `planning.planner.plan()` runs on a worker thread for > 200 ms jobs; it is pure and receives copies of inputs.
- File parsing and auto-annotation run on worker threads.
- The editor updates the document on the GUI thread; heavy analysis (enzymes/ORFs) can run on a worker and return annotations.
- Workers report through Qt signals; no GUI object is touched from a worker.
- A job has a cancellation token; the UI shows progress and a Cancel button.

### 13.6 Third-party libraries

| Package | Role | Notes |
|---|---|---|
| `biopython` (≥ 1.88) | Sequence I/O, translation, restriction analysis, alignment, SnapGene import | 1.88 adds `Bio.SeqIO` SnapGene support; wheels for cp313 |
| `primer3-py` (≥ 2.0) | Tm, GC, hairpin/dimer checks | C extension; fast |
| `pydantic` (≥ 2.5) | Validated plan/editor/protocol models | Rust core |
| `SQLModel` (≥ 0.0.21) | SQLite ORM | Pydantic + SQLAlchemy |
| `PySide6` (≥ 6.6) | GUI and editor rendering | Qt 6; offscreen platform for tests |

The implementation must raise the Biopython lower bound to **1.88** to use `Bio.SeqIO` SnapGene support; the current project metadata (`>= 1.84`) is updated as part of phase 0.

No `reportlab`; PDF is generated by the bundled standard-library writer. No QtWebEngine.

**Library strategy.** PriMut does not reimplement generic bioinformatics. Sequence I/O, translation, reverse complement, GC content, restriction analysis, pairwise alignment for mutation extraction, and Tm calculation are delegated to the packages above; PriMut owns only the SDM primer design, build-order optimisation, plan/amendment logic, plasmid-editor interaction, and GUI. Dependencies are pinned with lower bounds, resolved by `uv`, and locked in `uv.lock`. Every structure that crosses a boundary (editor document, plan graph, primer set, protocol) is a validated pydantic model and serialises to JSON without custom code.

### 13.7 Packaging

- `uv` workspace with `primut` and `primut-plasmid-editor`.
- `uv sync` installs both in editable mode.
- `uv run pycrucible build` produces a standalone executable for the current platform; PyCrucible collects Qt plugins and both packages.
- GitHub Actions builds Windows/macOS/Linux artifacts on every push to `main`.
- The editor package is independently publishable; its tests do not require the PriMut database.

```toml
# root pyproject.toml (abridged)
[tool.uv.workspace]
members = ["packages/*"]

[tool.uv.sources]
primut-plasmid-editor = { workspace = true }
```

```bash
uv run pycrucible build                 # current platform
uv run pycrucible build --os windows    # cross-target where supported
uv run pycrucible build --os macos
uv run pycrucible build --os linux
```

```yaml
# .github/workflows/build.yml (abridged)
jobs:
  build:
    strategy:
      matrix:
        os: [ubuntu-latest, windows-latest, macos-latest]
    runs-on: ${{ matrix.os }}
    steps:
      - uses: actions/checkout@v4
      - uses: astral-sh/setup-uv@v5
      - run: uv sync --no-python-downloads
      - run: uv run pytest
      - run: uv run pycrucible build
      - uses: actions/upload-artifact@v4
        with:
          name: primut-${{ matrix.os }}
          path: dist/
```

---

## 14. Validation and error handling

### 14.1 Validation layers

| Layer | What it validates |
|---|---|
| **Editor model** | Coordinates, segment order, CDS frame, primer binding length, annotation IDs |
| **Mutation parser** | Syntax, WT residue match, codon validity, duplicates/conflicts |
| **Planner** | Graph invariants, target reachability, reuse compatibility, primer-group conflicts |
| **Amendment** | Restart subset rule, target preservation, no cycle, version consistency |
| **Database** | Unique labels, required foreign keys, transaction integrity, migration version |
| **Export** | All required fields present; HTML/PDF/JSON generated from the same model |

### 14.2 Failure modes and responses

| Failure | Response |
|---|---|
| Invalid DNA characters | Block; show the offending position and character |
| CDS length not divisible by 3 | Block for target CDS; allow for non-coding features |
| WT residue mismatch | Block the variant; show expected vs observed |
| Duplicate variant | Offer reuse; block duplicate creation unless forced |
| Primer design failure | Mark step `needs_manual_design`; allow manual primers |
| Off-target primer binding | Warn; block in whole-plasmid mode unless overridden |
| Base plasmid changed after plan creation | Mark plan stale; offer revalidate/fork |
| Database locked | Retry with backoff; show a clear message; never corrupt |
| File parse error | Show parser message + line; keep the current document |
| Crash during edit | Recover from autosave JSON; offer the last good state |
| Amendment invalid | Block; explain which target/restart rule failed |

### 14.3 Logging and diagnostics

- Structured logs to `~/.primut/logs/primut.log` with rotation.
- Log level configurable in Settings.
- A diagnostics page shows app version, Python/Qt versions, database path, schema version, and last errors.
- No telemetry; network access only for explicit PDB/UniProt fetches.

---

## 15. Testing strategy

### 15.1 Unit tests (no Qt, no database)

- Mutation parsing, canonicalisation, validation, codon overrides.
- Primer design against known sequences (golden primer sets).
- Planner: reuse, shared intermediates, rounds, duplicate merging, warnings.
- Amendment: restart subset rule, partial clones, salvage constructs, target preservation, version creation.
- Branching: parent/child linkage, shared variants, no parent mutation.
- Graph invariants: acyclic, monotonic, every target reachable.
- Note CRUD and search.
- Schema migration from a v1 fixture.

### 15.2 Editor package tests

- Model: coordinate conversion, origin-spanning features, joins, edits, undo/redo.
- I/O: GenBank round-trip with features/qualifiers/topology; FASTA; SnapGene fixture; native JSON.
- Rendering: construct views headless (`QT_QPA_PLATFORM=offscreen`), render to `QImage`, assert geometry/selection/hit-testing rather than pixel-perfect output.
- Interaction: QTest for click/select/edit/find/undo.
- Performance smoke test: 50 kb plasmid opens and paints within the target.

### 15.3 Integration tests

- Startup with zero plans → wizard; with plans → dashboard.
- Wizard: base sequence → plasmid → mutations → review → save.
- Record outcome: achieved, partial, failed.
- Amend from parent, from intermediate, from salvage, from another plan (branch).
- Branch from an achieved construct; verify parent unchanged.
- Notes on variant/step/plan; export includes them.
- Stale plan after plasmid edit; revalidate/fork.
- Export HTML/PDF/JSON/CSV/SVG; check required content.

### 15.4 Golden files

- GenBank fixtures (circular, linear, multi-record, origin-spanning feature, SnapGene).
- Primer sets for known mutations.
- Plan graph SVG.
- Protocol HTML/PDF text content.
- Migration fixture database.

### 15.5 Quality gates

- `uv run ruff check --fix .`
- `uv run ruff format .`
- `uv run zuban check src/primut tests`
- `uv run pytest` with coverage report
- Headless GUI tests in CI (`QT_QPA_PLATFORM=offscreen`)
- No test may require network access; PDB/UniProt fetches are mocked.

---

## 16. Migration from the current application

### 16.1 What is retired

- `SelectionPage` (home/task cards) — replaced by the dashboard/wizard.
- `InputPage` (single-page sequence + mutations + run) — replaced by the wizard.
- `MutationFailurePage` ("Mutation Eraser") — replaced by the first-class amend flow.
- `ProtocolPage` as a standalone calculation page — replaced by the plan detail Export tab.
- The old greedy `build_order.py` — replaced by `primut.planning`.
- The legacy `PriMut_split/` trio (`primer_core.py`, `primer_io.py`, `primer_gui.py`) and `src/PriMut_old/` — deprecated; use them only as historical reference, never as implementation dependencies.

### 16.2 What is retained

- `core/sequence.py`, `core/mutation.py`, `core/alignment.py`, `core/primer_design.py`, `core/slice_design.py`, `core/plasmid_annotate.py`, `core/fetch.py`, `core/config.py`.
- `protocol_model.py`, `protocol_html.py`, `protocol_pdf.py`, `protocol.py` (extended with plan/notes/amendments).
- `io/db.py`, `io/databank_io.py` (renamed to `io/variant_io.py` and extended), `io/fasta.py`, `io/primer_io.py`.
- `gui/theme.py`, `gui/widgets.py`, `gui/display.py`, `gui/dialogs.py`.
- `DatabankPage`, `PrimerPage`, `SettingsPage` (updated).
- Label printing and colony-based mode.

### 16.3 Database migration

See §10.7. The migration is automatic on first start, with a backup. If it fails, the app starts in read-only recovery mode and points to the backup.

### 16.4 CLI compatibility

New commands:

```bash
primut --cli plan create --plasmid p.gb --variants variants.csv --out plan.json
primut --cli plan amend --plan-id 3 --restart V2 --observed "N123G,L58A" --out plan.json
primut --cli plan export --plan-id 3 --out out/
primut --cli editor check p.gb
primut --cli check-display
```

Legacy `primer`, `protocol`, and `export` subcommands remain as aliases for one release and print a deprecation notice.

---

## 17. Implementation phases

| Phase | Deliverable | Exit criteria |
|---|---|---|
| **0. Data model** | Plasmids, CDS, variants, plans, versions, steps, outcomes, notes; migrations | v1 DB migrates; CRUD works; tests pass |
| **1. Editor foundation** | `primut-plasmid-editor`: model, GenBank/FASTA/SnapGene import, circular/linear/sequence views, selection, undo | Open, view, edit, save a GenBank plasmid headlessly |
| **2. Editor completion** | Annotation CRUD, inspector, find, enzymes, ORFs, translations, overlays, autosave | Full focused-editor acceptance tests |
| **3. Startup + wizard** | Dashboard, no-plan wizard, base sequence/plasmid/mutations steps | New user reaches a saved draft plan |
| **4. Planning** | Reuse, shared intermediates, rounds, primer design, review, graph | Plan matches expected reactions on fixtures |
| **5. Execution + amend** | Outcome recording, notes, restart picker, salvage constructs, amendments, branches | Failed-step scenarios produce correct new versions |
| **6. Export + QA** | HTML/PDF/JSON/CSV/SVG, labels, CLI, packaging, accessibility | End-to-end campaign on a real plasmid |

Phases 1–2 (editor) and 3–5 (planning) can run in parallel after phase 0, with a shared fixture set.

### 17.1 Definition of done — user-level acceptance

The implementation is accepted when these scenarios pass end to end:

1. **First launch.** A database with no plans opens the New Plan wizard at the base-sequence step; the user can cancel and later resume.
2. **Returning user.** A database with at least one plan opens the dashboard and shows the most recently updated plans with status and progress.
3. **Import and plan.** A user imports a GenBank plasmid, selects the target CDS, adds 10 target variants (including codon overrides and notes), reviews the plan, and saves it.
4. **Execution.** The user records an achieved step, a failed step, and a partial step with per-mutation observations; statuses and progress update correctly.
5. **Amend.** A partial clone becomes a salvage construct; the user chooses it as the restart point, sees retained/remaining mutations and reactions saved, and confirms a new plan version. The failed step remains in the history.
6. **Branch.** The user branches from an achieved construct of an existing plan, defines new targets, and saves. The parent plan is unchanged; the branch records its provenance.
7. **Notes.** A note added to a variant appears in the databank, the plan detail, the editor overlay, and the exported protocol.
8. **Plasmid revision.** Editing a referenced plasmid creates a new revision; the old plan still references the old revision and shows a "newer revision available" action.
9. **Editor round-trip.** A GenBank plasmid with features, primers, a CDS, and a joined feature opens, edits, saves, and reopens with the same annotations and topology.
10. **Offline and headless.** The GUI and editor construct under `QT_QPA_PLATFORM=offscreen`; the test suite passes without network access.

---

## 18. Risks and mitigations

| Risk | Mitigation |
|---|---|
| Editor scope creep | Frozen v1 scope (§5.14); future modules listed but not started |
| Plan model complexity | Pure planner + invariants + property-based tests; version snapshots |
| Amendment ambiguity | Restart picker with explicit retained/abandoned mutations; never auto-restart from WT |
| Data migration loss | Automatic backup; migration fixture tests; read-only recovery mode |
| Performance on large plasmids | Virtualized sequence view; culling; worker parsing; performance smoke tests |
| Qt packaging size | Keep editor dependency-light; no QtWebEngine; PyCrucible collects only required plugins |
| User confusion between branch and amend | Inline explanation + recommended action in the dialog; branch/amend table in Help |
| Stale overlays/plans after edits | Sequence hash checks; explicit revalidate/fork banner |

---

## 19. Decisions log

| # | Decision | Reason |
|---|---|---|
| 1 | Plan-first workflow | A campaign is a living record; a one-shot calculation cannot represent failure, reuse, or branching |
| 2 | Startup: no plans → wizard; plans → dashboard | Matches the user's requested entry behaviour and avoids an empty home page |
| 3 | Separate `primut-plasmid-editor` package | Reusable, testable without PriMut/DB, clear dependency boundary |
| 4 | Focused OVE subset | Full parity would duplicate alignment/digest/PCR tools PriMut does not need |
| 5 | PySide6/QPainter, no QtWebEngine | Native performance, offscreen testing, simpler packaging |
| 6 | 0-based half-open coordinates internally | Pythonic; explicit conversion at GenBank boundaries |
| 7 | Plan versions are immutable snapshots | Auditable amendments; simple reasoning; small plans make copying cheap |
| 8 | Variants are global | Reuse across plans/branches; achieving a variant updates it everywhere |
| 9 | Amendment stays in the plan; branch creates a new plan | Preserves history and makes provenance explicit |
| 10 | Targets unchanged by amendment | Prevents silently changing the experiment; target changes require a branch |
| 11 | Notes are polymorphic and soft-deleted | One UI/search/export path; audit trail preserved |
| 12 | SnapGene import via Biopython ≥ 1.88; no export | Avoids a custom binary parser; GenBank export covers the need |
| 13 | PDF via stdlib writer | No `reportlab` dependency; consistent with the existing exporter |
| 14 | Colony-based mode remains a protocol mode | It is orthogonal to planning and saves a day per round |
| 15 | SLiCE/Gibson stays a supporting tool | It builds the base plasmid; it is not part of the SDM plan graph |

---

## 20. Open questions (deferred)

These do not block the design baseline; they are recorded for later decisions:

1. Should SnapGene `.dna` export be added after v1?
2. Should sequencing attachments (AB1/FASTQ) be stored with a variant?
3. Should the editor support multi-sequence alignment for comparing clones?
4. Should plans support multiple target CDSs (e.g. a two-gene construct)?
5. Should there be a shared team database or only a local SQLite file?
6. Should the planner support a cost model that weighs rounds more heavily than reactions (e.g. when round time dominates)?
7. Should notes support Markdown/rich text and images?

---

## Appendix A — OVE component mapping (detail)

| OVE module | PriMut counterpart | Notes |
|---|---|---|
| `src/Editor` | `PlasmidEditorWidget` | Shell and panel composition |
| `src/CircularView` | `view/circular.py` | Rings, labels, rotation/zoom |
| `src/LinearView`, `src/RowView`, `src/RowItem` | `view/linear.py`, `view/sequence.py`, `view/tracks.py` | Tracks and virtualized rows |
| `src/CircularView/Labels` | `render/labels.py` | Collision-aware labels |
| `src/RowItem/StackedAnnotations` | `view/tracks.py` | Feature/annotation rendering |
| `src/RowItem/SelectionLayer` | `model/selection.py` + views | Selection model |
| `src/RowItem/Cutsites` | `view/tracks.py` | Enzyme cutsites |
| `src/RowItem/Translations` | `view/tracks.py` | Translation tracks |
| `src/ToolBar` | `widgets/toolbar.py` | Import, export, undo, find, view toggles |
| `src/MenuBar` | `widgets/editor.py` | Menus |
| `src/StatusBar` | `widgets/status_bar.py` | Length, GC, selection, caret |
| `src/helperComponents/PropertiesDialog` | `widgets/inspector.py` | Annotation properties |
| `src/helperComponents/AddOrEditFeatureDialog` | `widgets/dialogs.py` | Feature dialog |
| `src/helperComponents/AddOrEditPrimerDialog` | `widgets/dialogs.py` | Primer dialog |
| `src/FindBar` | `widgets/find_bar.py` | Find sequence/annotations |
| `src/CutsiteFilter`, `src/ManageEnzymes` | `widgets/dialogs.py` | Simplified enzyme filter |
| `src/AutoAnnotate` | `widgets/dialogs.py` + `core/plasmid_annotate.py` | Review dialog |
| `src/withEditorProps` (import/export, autosave) | `io/*`, `widgets/editor.py` | Qt API and signals |
| `src/redux` | `model/*`, `commands/undo.py` | Document + command stack |
| `src/VersionHistoryView` | Plan History tab | Replaced by plan versions/amendments |
| `src/AlignmentView`, `src/AlignmentTool` | — | Out of scope |
| `src/DigestTool` | — | Out of scope |
| `src/PCRTool` | — | Out of scope |
| `src/RowItem/Chromatograms` | — | Out of scope |
| `src/CreateCustomEnzyme` | — | Out of scope |

## Appendix B — Example plan JSON (abridged)

```json
{
  "plan": {
    "id": 7,
    "name": "3FCR round 3",
    "status": "active",
    "base_plasmid": {"id": 2, "name": "pET-3FCR", "sequence_hash": "9f2c…"},
    "target_cds": {"id": 4, "name": "3FCR", "start": 812, "end": 1627, "strand": 1},
    "parent_plan_id": 5,
    "fork_variant_id": 31,
    "current_version": 2
  },
  "version": {
    "version": 2,
    "reason": "amend",
    "steps": [
      {
        "round": 1,
        "parent": "V2",
        "child": "V7",
        "mutations_added": ["K2N"],
        "primers": {"forward": "…", "reverse": "…", "forward_tm": 68.1, "reverse_tm": 67.4},
        "status": "planned"
      }
    ]
  },
  "targets": [
    {"label": "V7", "mutations": ["N123G", "L58A", "K2N"], "status": "planned"}
  ],
  "reuse": [
    {"label": "V2", "source": "plan:5", "mutations": ["N123G", "L58A"], "reactions_saved": 2}
  ],
  "amendments": [
    {
      "failed_step": "V2 → V3",
      "restart": "V3s",
      "retained": ["N123G", "K2N"],
      "abandoned": ["L58A"],
      "reason": "L58A not present in sequenced clone"
    }
  ],
  "notes": [
    {"subject": "variant:V3s", "author": "kw", "body": "Clone 5; N123G and K2N confirmed.", "tags": ["sequencing"]}
  ]
}
```

---

*End of specification.*
