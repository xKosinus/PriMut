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
mutagenesis plans with their name, status, and step progress (achieved / total
steps); the most recent plan is highlighted. Each row has an **Open** button
(reserved for the plan detail view, which arrives with Phase 4; it emits
`openPlanRequested` but no detail page listens yet) and **New Plan** is always
available in the header.

With an empty database the **New Plan wizard** opens automatically at the
base-sequence step. If you cancel it you land on the dashboard's empty-state
welcome panel, whose **Start a new plan** (and the header **New Plan**) button
reopens the wizard. The wizard has four steps — **base sequence** (plasmid name
and DNA), **target CDS** (name, start/end, topology), **mutations** (optional
one-per-line wish list), and **review** — with Back/Next gated by validation;
Back never loses entered data. **Finish** creates one draft plan with its
plasmid, target CDS, and version 1 in a single transaction, then returns to the
dashboard with the new plan listed; nothing is written unless Finish succeeds.
The old static **Home / task-selection page (`SelectionPage`) is no longer the
startup page**; it stays reachable from the sidebar until the Phase 4/5 flows
replace it. Key behaviours:

- **Reactive layout** — the window rescales with screen resolution (fonts, padding,
  and the sidebar width all scale with the display DPI), and labels wrap so text is
  never clipped on small screens.
- **Colourblind-safe theming** — seven colour schemes, including CVD-safe palettes;
  no information is conveyed by colour alone.
- **Primer page** — paste a sequence and mutations, set flanking length, and design;
  results render in an SVG diagram plus a table.
- **SLiCE page** — design assembly primers; the melting-temperature range is
  controlled with **horizontal sliders** (min / max Tm) with live value labels.
- **Build order** — the planner reuses existing constructs from the variant
  databank to minimise reactions.
- **New Plan wizard** — base sequence → target CDS → mutations → review; Finish
  creates one draft plan (and its plasmid/CDS) in a single transaction. Cancel
  leaves nothing behind.
- **Plasmid Editor** — a standalone editor with circular/linear/sequence views,
  overlays, translation tracks, cutsites, ORFs, an inspector, find, and autosave.
  The autosave (recovery) folder is configurable under **Settings → Plasmid editor
  autosave folder**; leave it empty for the default `~/.primut/editor_recovery`.

### Headless operation

On a machine without a display (e.g. a server or CI runner), use the CLI. The GUI
performs a pre-flight display check before creating the Qt application and reports
a clear diagnostic if no display is available (`primut --cli check-display` runs
the same diagnosis on demand).
