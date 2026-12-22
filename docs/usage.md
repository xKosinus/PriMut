(usage)=

# Usage

Assuming that you've followed the {ref}`installation steps <installation>`, you're
now ready to use PriMut either from the **command line** (headless / scripted) or
the **graphical interface**.

## Command-line interface

`primut` with no arguments opens the GUI; prefix with `--cli` to run the headless
command line. The CLI has four subcommands: `primer`, `protocol`, `export`, and
`check-display`.

### Design SDM primers

Design a forward/reverse primer pair for each mutation:

```bash
primut --cli primer \
    --template wt.fasta \
    --mutations "N123G,L58A" \
    --output-dir out/
```

- `--template` — the wild-type sequence (a FASTA file or a plain `ACGT…` string).
- `--mutations` — comma-separated mutation codes (e.g. `N123G,L58A`).
- `--flank-size` — flanking nucleotides added to each primer (default 20).
- `--output-dir` — where to write `primer_sets.json` and `primer_sets.csv`.

### Plan a mutagenesis protocol

Plan the full build order and export the protocol (HTML + PDF + JSON):

```bash
primut --cli protocol \
    --template wt.fasta \
    --variants variants.txt \
    --prefix "3FCR-4M-" \
    --skip-databank \
    --output-dir out/
```

- `--variants` — a file with one variant (comma-separated mutations) per line.
- `--prefix` — a prefix for construct names.
- `--max-muts-per-step {1,2}` — maximum mutations batched into one reaction.
- `--colony-based` — plan in colony-based mode (colonies are used directly as PCR
  template, so no isolation step appears).
- `--skip-databank` — do not reuse constructs from a saved variant databank.
- `--flank-size` — flanking nucleotides (default 20).

The command prints a reaction / round summary, e.g.
`Protocol complete: 46 reactions across 1 round(s)`, and writes
`mutagenesis_protocol.html`, `mutagenesis_protocol.pdf`, and `protocol_data.json`.

### Re-export a protocol from JSON

```bash
primut --cli export \
    --input out/protocol_data.json \
    --output-dir out/ \
    --format all
```

`--format` selects `html`, `pdf`, `json`, or `all`.

### Check the display

Diagnose whether a display is available for the GUI (useful on headless hosts):

```bash
primut --cli check-display
```

## Graphical interface

```bash
primut            # or: python -m primut
```

The GUI opens on a **Plans dashboard** listing the ten most recently updated
mutagenesis plans with their name, status, and progress; the most recent plan
is highlighted. A planned plan's progress is `x/y targets · a/b steps` (targets
count when achieved or verification-sequenced); unplanned legacy drafts keep the
step count. Each row has an **Open** button that opens the **Plan detail page**,
and **New Plan** is always available in the header.

With an empty database the **New Plan wizard** opens automatically at the
base-sequence step. If you cancel it you land on the dashboard's empty-state
welcome panel, whose **Start a new plan** (and the header **New Plan**) button
reopens the wizard. The wizard has four steps — **base sequence** (plasmid name
and DNA), **target CDS** (name, start/end, topology), **mutations** (target
table: one variant per line, e.g. `N123G,L58A` or `V2: N123G L58A`; `#` comments
and blank lines ignored), and **review** — with Back/Next gated by validation;
Back never loses entered data. The **review** step shows the inputs summary,
the planned build graph (SVG), the rounds table, the reuse summary (reused
constructs and reactions saved), warnings, and the cost estimate (reactions,
rounds, primers, manual steps), plus re-plan controls: primer pairs per
reaction (1–2), protocol mode, label prefix, plan note, and per-construct reuse
exclusion checkboxes. **Finish** validates the targets, designs primers against
the actual parent sequence, and creates one draft plan with its plasmid, target
CDS, version 1, target variants, and plan steps in a single transaction, then
returns to the dashboard; nothing is written unless Finish succeeds (an invalid
mutation shows an error in the review).

The **Plan detail page** has six tabs: **Overview** (status, progress, inputs,
description, plan notes with an **Add note** field, quick actions), **Graph**
(interactive build graph; click a node for its details, **Amend from here** /
**Branch from here**), **Rounds** (steps, parents, mutations, primers, status,
round status, per-row **Record outcome…** and **Add note**), **Variants** (target
table with status, verification, source, notes), **History** (versions,
amendments, branches, outcome events), and **Export** (placeholder until Phase
6). Lifecycle actions (Activate, Pause, Resume, Abandon, Archive) change the
plan status; **Re-plan** opens the review dialog pre-filled from the saved plan:
a `draft` plan's version 1 is replaced in place, while re-planning an `active`
or `paused` plan creates a new plan version (reason `replan`) and leaves the old
version intact. The plan graph is stored relationally (`PlanStep`/`PlanTarget`/
`Variant`/`PlanVersion` rows); `settings_json` holds plan inputs only.

**Record outcome** (Overview or Rounds) records what happened in a step: the
outcome (`achieved`, `partial`, `failed`, `skipped`), which intended mutations
were observed (per-mutation checkboxes), unexpected mutations, sequence
verification, clone label, and a step note. Achieving all intended mutations
sets the child variant `achieved` (or `verified`/`sequenced` when verified) and
completes the plan when every target is achieved or verified; correcting an
outcome re-derives the child and re-evaluates completion. A sequenced partial
outcome offers **Create salvage construct** (a `salvage` variant with the
confirmed mutations and derived DNA, linked by an origin note); outcomes can
only be recorded on the current version's steps, and the outcome history is
kept.

**Amend** (available on an `active` or `paused` plan with a failed/partial step;
Overview button or **Amend from here** on the failed node) picks a restart
point from the ranked candidates (a sequenced partial clone first, then the
failed step's parent / achieved or verified constructs, then external databank
constructs — which must use Branch — with the base plasmid last), shows the
retained/abandoned mutations, satisfied targets and reaction estimate, and
creates a new plan version (reason `amend`) with the re-planned steps, an
`Amendment` record and an automatic plan note; the old version and its failed
step are preserved.

**Branch** (Overview button or **Branch from here** on a node) creates a new
draft plan from a chosen fork construct (base plasmid or an achieved/verified/
salvage variant) with new targets that must contain the fork's mutations,
inheriting the parent's plasmid and CDS; the parent plan is untouched, the
branch records `parent_plan_id`/`fork_variant_id`, appears in the parent's
History and the dashboard shows "branch of <parent>".

Notes can be added to plans (Overview), steps (Rounds) and variants (Variants
tab shows notes; the databank has a Notes column and **Add Note** for the
selected variant). The note author comes from the `author` field in the app
config, falling back to the OS user name.

The retired legacy pages (**Home / `SelectionPage`**, **User Input /
`InputPage`**, **Protocol Results / `ProtocolPage`**) have been removed from
the sidebar; their work is done by the dashboard, the New Plan wizard, the plan
detail page, and the CLI.

**Export tab.** The Export tab of the plan detail page writes the current
version's protocol in any combination of formats: self-contained **HTML**,
**PDF** (stdlib writer), **JSON**, **CSV** (`<slug>.primers.csv` and
`<slug>.variants.csv`), and **SVG** (the build graph). Choose the output
directory (default `<configured output dir>/<plan slug>`) and click **Export**;
the exported paths are shown in the tab and recorded in the plan's settings
(`exports`). The protocol (header with plan version/status/plasmid/CDS/parent,
rounds/steps with primers, outcomes, notes, amendments, reuse, warnings) is
built from the plan's relational rows.

**Headless CLI** (`primut --cli ...`):

- `version` — print the PriMut version.
- `editor check <file.gb>` — load a GenBank file with the editor package and
  print its summary (exit 0/1).
- `plan create --plasmid <p.gb> --variants <variants.csv> --out <plan.json> [--db <path>] [--name <name>]`
  — create a planned draft from a GenBank plasmid (first CDS annotation) and a
  `label,mutations[,notes]` CSV; writes the protocol JSON.
- `plan amend --plan-id <id> --restart <label|key> --observed <muts> --out <plan.json> [--db <path>]`
  — amend the current version from a named restart candidate; writes the new
  protocol JSON.
- `plan export --plan-id <id> --out <dir> [--format html ...] [--db <path>]` —
  write the export set for a plan and print the paths.
- `check-display` — diagnose whether a display is available for the GUI.

The legacy `primer`, `protocol`, and `export` subcommands, the legacy protocol
layer (`core/build_order.py`, `protocol.py`), and the old `InputPage`,
`ProtocolPage`, and `SelectionPage` pages have been removed.

**Settings.** The Settings page stores the note **Author** (used by
`default_author()`, falling back to the OS user name), offers **Back up
database** (a timestamped `.bak-*` copy next to the SQLite file), and lists the
keyboard shortcuts cheat sheet (**Esc** closes dialogs, **Ctrl+Enter** confirms
the primary action in dialogs and the wizard Finish; the editor adds find/undo/
redo/save/zoom/select/delete shortcuts). Interactive controls carry accessible
names, and status is always shown by text/shape in addition to colour.


Key behaviours:

- **Reactive layout** — the window rescales with screen resolution (fonts, padding,
  and the sidebar width all scale with the display DPI), and labels wrap so text is
  never clipped on small screens.
- **Colourblind-safe theming** — seven colour schemes, including CVD-safe palettes;
  no information is conveyed by colour alone (the build graph uses shape, line
  style, and text labels too).
- **Primer page** — paste a sequence and mutations, set flanking length, and design;
  results render in an SVG diagram plus a table.
- **SLiCE page** — design assembly primers; the melting-temperature range is
  controlled with **horizontal sliders** (min / max Tm) with live value labels.
- **Build order** — the planner reuses existing constructs from the variant
  databank to minimise reactions; shared intermediates save reactions, and
  mutations within 21 nt merge into one primer pair (split above 6 nt changes).
- **New Plan wizard** — base sequence → target CDS → mutations → review; Finish
  creates one draft plan (and its plasmid/CDS/targets/steps) in a single
  transaction. Cancel leaves nothing behind.
- **Plasmid Editor** — a standalone editor with circular/linear/sequence views,
  overlays, translation tracks, cutsites, ORFs, an inspector, find, and autosave.
  The autosave (recovery) folder is configurable under **Settings → Plasmid editor
  autosave folder**; leave it empty for the default `~/.primut/editor_recovery`.

### Headless operation

On a machine without a display (e.g. a server or CI runner), use the CLI. The GUI
performs a pre-flight display check before creating the Qt application and reports
a clear diagnostic if no display is available (`primut --cli check-display` runs
the same diagnosis on demand).
