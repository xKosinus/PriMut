# PriMut Workflow v2 — Phase 6 Export, QA, and Remaining Shell: Design (draft)

**Status:** draft for review (written while the Phase 5 whole-branch review runs; adjust if Phase 5 review changes interfaces)
**Spec:** `docs/development/PriMut_software_specification.md` §11 (output/export), §12 (GUI spec: pages, accessibility, shortcuts, errors), §14 (validation/errors), §15 (testing/golden files/quality gates), §17 (Phase 6: "Export + QA — HTML/PDF/JSON/CSV/SVG, labels, CLI, packaging, accessibility; exit: end-to-end campaign on a real plasmid"), §17.1 acceptance scenarios 1–10, §10.8 (backup).

## Intent and why

Phases 0–5 built the data model, the plasmid editor, startup/dashboard/new-plan wizard, the pure planner + review + plan detail page, and execution/outcome/amend/branch + notes. Phase 6 closes the loop: the **export set** (HTML protocol, PDF, JSON, CSV, SVG graph, label sheet), a plan-scoped **Protocol model** built from the relational rows (single source of truth), **CLI** commands for headless campaigns (`plan create/amend/export`, `editor check`, `check-display`), **packaging** (PyInstaller/PyCrucible resource collection, no extra Qt modules), and an **accessibility/QA pass** (keyboard/focus, screen-reader names, colour-only checks, shortcuts cheat sheet, error presentation, Settings author field, DB backup button). Exit criterion: an end-to-end campaign on a real plasmid runs export and passes the acceptance scenarios of §17.1 (scenarios already covered in Phases 3–5 must stay green).

## Goals

- **Protocol model** (extend `protocol_model.py` or add `primut.export` package): a serialisable `Protocol` built from `plan_io` rows (plan, version, inputs, targets, graph steps with primers, outcomes, notes, amendments, branches, reuse summary, warnings, label prefix, mode) plus `to_dict`/`from_dict` and a builder `build_protocol(engine, plan_id, version=None) -> Protocol`.
- **Exporters** rendered from the single `Protocol` model: `export_html`, `export_pdf` (stdlib writer, no reportlab), `export_json`, `export_csv` (primer list + variant list), `export_svg` (reuse `planning.graph_svg.render_svg` with a palette; PNG optional via Qt), `export_labels_pdf` (reuse `labels.LabelPrintingSystem`). `export_all(protocol, out_dir, formats=...) -> list[ExportResult]` writes all enabled formats and records paths/timestamps/plan-version hash in `MutagenesisPlan.settings_json["exports"]` (no new tables).
- **Export tab** on `PlanDetailPage`: format checkboxes, output directory (from plan settings/config), "Export" button, results list; runs export through `_run_in_background` when files are large (or inline for small), never blocks the UI.
- **CLI** (`primut --cli ...`): `plan create`, `plan amend`, `plan export`, `editor check`, `check-display` (exists), `version`. The legacy `primer`, `protocol`, `export` subcommands and `core/build_order.py` are removed — there is no legacy protocol layer (user decision 2026-12-22).
- **Settings**: author field (already in `Config`; add the SettingsPage `QLineEdit`), codon table (`translation_table` exists), primer defaults (min/max length, target Tm), **Back up database** button (copy via `migrations.backup_database`).
- **Accessibility & QA**: accessible names/tooltips for interactive controls on the dashboard/wizard/review/detail/dialogs, keyboard tab order and `Esc`/`Ctrl+Enter` in dialogs, Help/shortcuts cheat sheet (Help page or dialog), error presentation (inline + banner), colour-only check tests (graph uses shape+line+label; status uses text), colourblind palette test already exists.
- **Packaging**: PyInstaller spec collects the editor package and Qt plugins; a smoke test verifies `primut` entry point imports and `--cli version` works without the GUI.

## Non-goals

- No new DB tables or schema changes (Phase 6 keeps schema v2; export metadata in `settings_json`).
- **No legacy protocol compatibility layer** (user decision 2026-12-22): `protocol_model.Protocol` is the plan protocol model with required plan fields (no defaults for old JSON without plan data); `protocol.from_dict` on a dict lacking the plan keys raises; the legacy `primer`/`protocol`/`export` CLI aliases, `core/build_order.py` + `tests/test_build_order.py`, `protocol.export_protocol` (replaced by `export.export_all`), and the legacy `InputPage`/`ProtocolPage`/`SelectionPage` pages with their navigation entries are removed (the retired §16.1 pages).
- No SnapGene export (spec §19 decision 12), no AB1/FASTQ attachments, no multi-sequence alignment.
- No web/JavaScript HTML; no external fonts; no network access.
- The retired §16.1 legacy pages (`SelectionPage`, `InputPage`, `ProtocolPage`), the legacy `primer`/`protocol`/`export` CLI commands, `core/build_order.py`, and `protocol.export_protocol` are removed in Phase 6 (no legacy layer). Other legacy pages (`VariantProteinPage`, `WtProteinPage`, `MutationExtractorPage`, `MutationFailurePage`, `SlicePage`) stay unless cheap.

## Anti-goals

- Exporters never re-derive a different graph from the one stored in rows (the `Protocol` is built from rows; the SVG is `planning.graph_svg` over `load_plan_graph`).
- No hidden failures: an export failure is reported to the user/CLI with a non-zero exit code and no partial success claimed.
- No colour-only status anywhere in new UI.

## Constraints

- Python 3.13, type hints, Google docstrings, ruff (line 120), zuban clean, pytest, headless Qt (`LD_LIBRARY_PATH="$HOME/.cache/primut-qtdeps" QT_QPA_PLATFORM=offscreen`).
- `primut.planning` stays pure; `primut.export` (if created) pure except file writing via `io`; `gui` thin.
- Existing paginated stdlib PDF writer (`protocol_pdf.py`) and `protocol_html.py` are extended/reused, not replaced with new dependencies.
- No test requires network; golden files checked into `tests/golden/` or inline fixtures.

## Approaches considered

1. **Extend `protocol_model.Protocol` + `protocol.py::export_protocol` and add a `plan_export` module that builds the Protocol from rows and writes the full output set.** Chosen: reuses the existing HTML/PDF renderers and `protocol` facade, keeps one model, lets the new Export tab/CLI call `export_all`.
2. **New independent export package separate from `protocol_model`.** Would duplicate the HTML/PDF renderers. Not chosen.
3. **Export directly from `PlanGraph` only.** The graph lacks outcomes, notes, amendments, and plan metadata; would need a second model. Not chosen.

## Design

### 1. `primut.protocol_model` extensions and `primut.io.export_io` (or `primut.export`)

- `Protocol` becomes the plan protocol model: required `plan_id: int`, `plan_version: int`, `title: str` plus `status`, `base_plasmid_name`, `target_cds_name`, `parent_plan_name`, `amendments: list[AmendmentInfo]`, `notes: list[NoteInfo]`, `outcomes: list[OutcomeInfo]`, `reuse: list[ReuseInfo]`, `warnings: list[str]`, `label_prefix`, `generated_at`, `mode`, `rounds: list[ProtocolRound]`, `final_variants`, `all_variants`. `ProtocolStep` becomes `round_number`, `parent_variant`, `new_variant`, `mutations_added`, `status`, `outcome`, `clone_label`, `notes`, `warnings`, `primers: list[PrimerInfo]`. `ProtocolMode` moves to `planning.model` (re-exported from `protocol_model` for existing planning/gui imports to be updated to `planning.model.ProtocolMode`). `from_dict` builds from the plan-protocol keys only (missing plan keys raise `KeyError`/`ValueError`); there is no legacy `Variant`/`ExistingVariant`/legacy step shape. `protocol_html`/`protocol_pdf` render the plan protocol sections (header with version/status/plasmid/CDS/parent, inputs, reuse, rounds/steps with primers/outcomes, notes, amendments, warnings); the old legacy rendering helpers for `ExistingVariant` are removed.
- `primut/plan_export.py` (pure apart from calling `io.plan_io`): `build_protocol(engine, plan_id, version=None) -> Protocol` gathering plan, plasmid/CDS names, version, targets (variants + notes), `load_plan_graph` steps (primers from `step.primers`), outcomes (`list_step_outcomes`), amendments (`list_amendments`), branch parent (`parent_plan_id`/`fork_variant_id`), notes (`note_io.list_notes` for plan/variant/steps), reuse/warnings from the graph.
- `primut/export.py` (or `protocol.py` facade extension): `export_all(engine, plan_id, out_dir: Path, formats: Iterable[str] = ("html","pdf","json","csv","svg"), version=None) -> list[ExportResult]` — writes `<plan-slug>.html`, `.pdf`, `.json`, `primers.csv`, `variants.csv`, `graph.svg`; records `settings_json["exports"]` (list of `{format, path, timestamp, version, hash}`) in one transaction; returns results with paths.
- CSV: primitives `format_primers_csv(protocol) -> str` (columns: step, round, parent, child, forward, reverse, forward_tm, reverse_tm, forward_gc, reverse_gc, mutations, warnings) and `format_variants_csv(protocol) -> str` (label, mutations, status, verification, source, notes). JSON: `protocol.to_dict()`.
- SVG: `planning.graph_svg.graph_svg(graph, palette)` with a neutral palette (dark or light per config); plan status shapes already encode root/reuse/intermediate/target; add `plan_export.graph_svg_for_plan`.
- Labels PDF: `labels.LabelPrintingSystem().generate_labels_pdf(labels, 1, 1, path)` for selected variants.

### 2. Export tab (PlanDetailPage) and Settings

- Export tab (`_export_tab` in `plan_detail_page.py`): `QCheckBox` per format (html, pdf, json, csv, svg), output directory `QLineEdit` + Browse (`QFileDialog`), "Export" `QPushButton`, results `QLabel`/list; calls `export_all` (via `app._run_in_background` when > threshold or inline) and shows exported paths or an error; reloads the plan.
- Settings page (`settings_page.py`): Author `QLineEdit` (saves `Config.author`), "Back up database" button (calls `migrations.backup_database` and shows the backup path), primer defaults fields if not already present.

### 3. CLI (`src/primut/main.py`, new `src/primut/cli.py`)

- `primut --cli plan create --plasmid p.gb --variants variants.csv --out plan.json` — creates a plan from a GenBank plasmid file (via editor package import) + variants file (CSV label,mutations), runs the planner, saves to the DB (`create_planned_draft`), writes `plan.json` (protocol JSON) to `--out`.
- `primut --cli plan amend --plan-id 3 --restart V2 --observed "N123G,L58A" --out plan.json` — records a partial/failed outcome? (spec §16.4: "amend --plan-id 3 --restart V2 --observed ... --out plan.json"): finds the current version's failed/partial step, runs `restart_candidates`/`amend`/`apply_amendment`, writes the new protocol JSON.
- `primut --cli plan export --plan-id 3 --out out/` — `export_all` for the current version; prints paths.
- `primut --cli editor check p.gb` — loads a GenBank file with the editor package and reports validity (exit 0/1).
- `primut --cli version` — prints the package version.
- Legacy `primer`, `protocol`, `export` subcommands and `core/build_order.py` are removed (with `tests/test_build_order.py`); `main.py` no longer imports `BuildOrderPlanner`/`protocol.export_protocol`. `protocol.export_protocol` is removed; `export.export_all` replaces it. `InputPage`/`ProtocolPage`/`SelectionPage` and their `NAVIGATION` entries and page exports are removed (their `test_gui_app.py`/`test_selection_page.py`/`test_gui_smoke.py`/`test_protocol.py`/`test_colony_protocol.py` tests are updated or removed accordingly); `ProtocolMode` stays in `planning.model`.

### 4. Accessibility, Help, error presentation

- Accessible names (`setAccessibleName`) and tooltips on the interactive controls added in Phases 3–5 (dashboard New/Open buttons, wizard Back/Next/Finish, review controls, detail page tabs/buttons, dialogs' fields), tab order (default Qt order checked by tests where feasible), `Esc` closes dialogs (QDialog default), `Ctrl+Enter` confirms the primary action (wizard Finish, dialogs Save) via `QShortcut`.
- Help: a shortcuts cheat-sheet dialog/section (existing Help/shortcuts content in `selection_page`/`settings_page`? check) listing the main shortcuts (editor shortcuts, wizard Ctrl+Enter, Esc).
- Error presentation: inline error labels (already in review/outcome/amend/branch dialogs) + plan-level banner for warnings (graph `warnings`, stale plan) on the detail Overview.

### 5. Packaging

- `pyproject.toml` / PyInstaller spec: ensure `primut_plasmid_editor` and Qt platform plugins are collected; a smoke test runs `uv run python -m primut --cli version` and `--cli check-display` under offscreen.
- No new runtime dependencies.

## Settled questions / upfront rulings

1. **Single export model**: `Protocol` is the plan protocol (no legacy JSON shape); `build_protocol` reads rows (never graph JSON). Legacy protocol code is removed (no compatibility layer).
2. **Export metadata**: stored in `MutagenesisPlan.settings_json["exports"]` (no schema change).
3. **CLI scope**: the four spec commands + `version`; `plan create` imports GenBank via `primut_plasmid_editor` and parses a CSV (`label,mutations[,notes]`) — reuse `planning.mutations.parse_target_list` for the mutations column.
4. **PDF**: reuse `protocol_pdf.render_pdf` after extending `_build_lines` for the new sections (amendments, notes, outcomes, reuse) — no new dependency.
5. **SVG palette**: use `gui.theme.get_palette(ColorScheme.DARK)` by default or the config scheme; export is pure given a palette.
6. **Labels**: reuse `LabelPrintingSystem` with variants selected in the Variants tab (selection column).
7. **Accessibility checks**: testable via `accessibleName()` non-empty on key controls and graph SVG text labels; no screen-reader automation.
8. **Packaging**: keep as a documented `packaging/` directory + a smoke test (no build in CI unless a tool is present).

## What is left to the builder

Exact CLI argument names/flags beyond the spec examples, file-name slugs, the CSV column order (pinned in the plan), the Help page location, and the PyInstaller spec details. The implementation plan will pin interfaces and tests.
