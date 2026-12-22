# PriMut Workflow v2 — Phase 6 Export, QA, CLI Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Close the campaign loop: build one serialisable `Protocol` from relational rows, export HTML/PDF/JSON/CSV/SVG/labels from it (Export tab + `export_all`), add the headless CLI commands (`plan create/amend/export`, `editor check`, `version`), remove the legacy protocol layer (`build_order.py`, legacy CLI aliases, legacy pages), a Settings author field + DB backup button, accessibility/help/error-banner polish, and packaging smoke checks.

**Architecture:** Extend the existing `protocol_model.Protocol` with optional fields (rows-derived via a new `primut.plan_export.build_protocol`), add `primut.export` for `export_all` + CSV/SVG helpers (reusing `protocol_html`, `protocol_pdf`, `planning.graph_svg`, `labels`), wire an Export tab on `PlanDetailPage` and CLI subcommands in `main.py` (with a new `primut.cli` module for the plan commands), extend `SettingsPage`, and add accessibility names/shortcuts/help text.

**Tech Stack:** Python 3.13, pydantic dataclasses, PySide6/Qt 6, SQLModel/SQLite, Biopython, stdlib PDF writer, pytest.

**Spec:** `docs/superpowers/specs/2026-12-22-primut-workflow-v2-phase-6-export-qa-design.md` (authority); domain spec `docs/development/PriMut_software_specification.md` §11, §12, §14, §15, §16.4, §17.

## Global Constraints

- Python **3.13**; type hints; Google-style docstrings; ruff line width **120**, rules `B`, `D`, `C4`, `S`, `F`, `E`, `W`, `UP`, `I`, `RUF`; zuban clean (`uv run zuban check src/primut packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests`).
- `primut.planning` pure; `primut.plan_export`/`primut.export` read rows via `io.plan_io` and write files; `gui` thin; no new DB tables or schema changes (schema stays v2; export metadata in `MutagenesisPlan.settings_json["exports"]`).
- No new runtime dependencies (reuse the stdlib PDF writer + existing HTML renderer + `planning.graph_svg` + `labels.LabelPrintingSystem`).
- Page contract `Page(parent, app)`; colour scheme via `app.active_palette` + `role` QSS; status never colour-only.
- Headless Qt tests: `LD_LIBRARY_PATH="$HOME/.cache/primut-qtdeps" QT_QPA_PLATFORM=offscreen uv run pytest <paths> -q --no-cov`.
- Before every commit: `uv run ruff check --fix .`, `uv run ruff format .`, `uv run zuban check ...`, GitNexus `impact` before symbol edits and `detect-changes` before commits; Conventional Commits. Untracked/modified `AGENTS.md`, `CLAUDE.md`, `.claude/` are the user's work — leave them.

## Review Focus

1. **Plan-protocol model is the only protocol shape (legacy removed).** `Protocol.from_dict` on a dict missing the plan keys raises (no legacy defaults); the legacy `primer`/`protocol`/`export` CLI aliases, `core/build_order.py`, `protocol.export_protocol`, `InputPage`/`ProtocolPage`/`SelectionPage` (and their nav entries/exports/tests) are removed; `ProtocolMode` lives in `planning.model` and all planning/gui imports use it; `render_html`/`render_pdf` render only the plan-protocol sections (Task 1, Task 2, Task 4, Task 10).
2. **Export reflects the rows exactly.** `build_protocol` must read the row-derived `load_plan_graph`, targets, outcomes (`list_step_outcomes`), amendments, branches, and notes for the current version — no graph JSON; every exported format (HTML/PDF/JSON/CSV/SVG) must agree on steps, primers, outcomes, notes, and amendments; an amended/branched plan exports its version/provenance (Task 2, Task 3, Task 4).
3. **CLI error handling and exit codes.** Invalid input (malformed CSV, unknown plan id, missing file, amend with no failed/partial step) must print a clear message to stderr and return non-zero without writing partial output files; `plan export` writes all requested formats and prints paths; `editor check` returns 0/1 (Task 5, Task 6).
4. **Export tab robustness.** Export runs without blocking the UI; a failure shows an error and leaves no "success" claim; output dir defaults to the plan/config setting; results and `settings_json["exports"]` update after export; Export tab works under the active colour scheme (Task 7).
5. **Settings, accessibility, and packaging.** Author field persists via `ConfigManager` and feeds `default_author()`; DB backup button creates a timestamped backup next to the DB (or in the config dir) and shows the path; key interactive controls have accessible names; Help shows a shortcuts cheat sheet; `python -m primut --cli version` and `editor check` work headless (Task 8, Task 9, Task 10).

---

### Task 1: Plan-protocol model (`protocol_model.py`, `planning.model.ProtocolMode`)

**Files:**
- Modify: `src/primut/protocol_model.py` (replace the legacy model with the plan protocol model)
- Modify: `src/primut/planning/model.py` (define `ProtocolMode`), `src/primut/planning/amend.py`, `src/primut/planning/branch.py`, `src/primut/planning/planner.py`, `src/primut/gui/wizard.py`, `src/primut/gui/pages/review_widget.py`, `src/primut/gui/dialogs.py`, `tests/test_plan_io_graph.py`, `tests/test_review_widget.py`, `tests/test_cli.py` (import `ProtocolMode` from `primut.planning.model`)
- Delete: `src/primut/core/build_order.py`, `tests/test_build_order.py`
- Test: `tests/test_protocol_model.py`

**Interfaces:**
- Produces in `planning/model.py`: `class ProtocolMode(StrEnum): STANDARD = "standard"; COLONY_BASED = "colony_based"` (and re-export from `protocol_model` for the one transition step? Ruling: no re-export — `protocol_model` imports it from `planning.model`; all imports updated).
- Produces in `protocol_model.py` (no legacy `Variant`/`ExistingVariant`/legacy step): pydantic dataclasses `AmendmentInfo(version: int, base_version: int, restart_label: str, retained: str, abandoned: str, reason: str = "")`, `NoteInfo(subject: str, subject_id: str, body: str, author: str = "", tags: str = "")`, `OutcomeInfo(step_label: str, outcome: str, observed: str = "", unexpected: str = "", clone_label: str = "", verified: bool = False)`, `ReuseInfo(construct: str, source: str, reused_by: list[str] = field(default_factory=list), reactions_saved: int = 0)`, `PrimerInfo(round_number: int, parent: str, child: str, mutations: list[str] = field(default_factory=list), forward: str = "", reverse: str = "", forward_tm: float = 0.0, reverse_tm: float = 0.0, forward_gc: float = 0.0, reverse_gc: float = 0.0, warnings: list[str] = field(default_factory=list))`, `ProtocolVariant(label: str, mutations: list[str] = field(default_factory=list), status: str = "", verification: str = "", source: str = "")`, `ProtocolStep(round_number: int, parent_variant: str, new_variant: str, mutations_added: list[str] = field(default_factory=list), status: str = "", outcome: str = "", clone_label: str = "", notes: list[str] = field(default_factory=list), warnings: list[str] = field(default_factory=list), primers: list[PrimerInfo] = field(default_factory=list))`, `ProtocolRound(round_number: int, steps: list[ProtocolStep] = field(default_factory=list))`, `Protocol(plan_id: int, plan_version: int, title: str, status: str = "", base_plasmid_name: str = "", target_cds_name: str = "", parent_plan_name: str = "", variant_prefix: str = "", final_variants: list[ProtocolVariant] = field(default_factory=list), all_variants: list[ProtocolVariant] = field(default_factory=list), rounds: list[ProtocolRound] = field(default_factory=list), amendments: list[AmendmentInfo] = field(default_factory=list), notes: list[NoteInfo] = field(default_factory=list), outcomes: list[OutcomeInfo] = field(default_factory=list), reuse: list[ReuseInfo] = field(default_factory=list), warnings: list[str] = field(default_factory=list), label_prefix: str = "", generated_at: str | None = None, mode: str = ProtocolMode.STANDARD.value)`. `Protocol.is_empty`, `reaction_count`, `round_summary`, `to_dict`, `to_json`, `from_dict` (strict: requires `plan_id`, `plan_version`, `title`; `KeyError`/`ValueError` otherwise), `format_timestamp` stays.
- Deletes `core/build_order.py` + `tests/test_build_order.py`; `protocol_html.py`/`protocol_pdf.py` are updated in Task 3 (this task keeps them importable: they will temporarily reference removed classes — Task 3 must update them in the same commit OR this task leaves `protocol_html`/`protocol_pdf` untouched and they break imports until Task 3; ruling: **this task updates `protocol_html.py`/`protocol_pdf.py` to the new model minimally** (drop `ExistingVariant` usage, render rounds/steps from the new fields; Task 3 adds the new sections), so the tree is importable after Task 1).
- Consumes: `core.mutation.normalize_mutations`.

- [x] **Step 1: Write failing tests** `tests/test_protocol_model.py`: `Protocol(plan_id=1, plan_version=2, title="P")` → `to_dict()` has `plan_id`, `plan_version`, `amendments`, `notes`, `outcomes`, `reuse`, `warnings`, `parent_plan_name`; round-trip a populated `Protocol` (with `AmendmentInfo`, `NoteInfo`, `OutcomeInfo`, `ReuseInfo`, `ProtocolVariant`, `ProtocolStep` with `primers=[PrimerInfo(...)]`) → `from_dict(p.to_dict()) == p`; `from_dict({"title": "x"})` raises (`KeyError` or `ValueError`); `ProtocolMode` is importable from `primut.planning.model` and `primut.protocol_model.ProtocolMode is primut.planning.model.ProtocolMode`; `import primut.core.build_order` raises `ModuleNotFoundError`; `render_html(Protocol(plan_id=1, plan_version=1, title="P", rounds=[ProtocolRound(1, [ProtocolStep(1, "WT", "V1", ["K2N"])])]))` returns HTML with the title and `K2N`; `render_pdf(...)` starts with `%PDF`.
- [x] **Step 2: Run to fail** — `uv run pytest tests/test_protocol_model.py -q --no-cov` → FAIL.
- [x] **Step 3: Implement** the new `protocol_model.py`, move `ProtocolMode` to `planning/model.py` and update all imports (`grep -rn "protocol_model import ProtocolMode" src tests`), delete `core/build_order.py` + its test, minimally adapt `protocol_html.py`/`protocol_pdf.py` to the new model fields (remove `ExistingVariant`/`Variant` legacy usage).
- [x] **Step 4: Run to pass** — `uv run pytest tests/test_protocol_model.py tests/test_protocol_html.py tests/test_protocol_pdf.py -q --no-cov` → PASS (update/delete legacy `tests/test_protocol.py`/`tests/test_colony_protocol.py` that import removed classes: rewrite them against the new model or delete; ruling: rewrite `tests/test_protocol.py` for the new model's HTML/PDF rendering and delete `tests/test_colony_protocol.py`'s legacy-protocol cases, keeping a colony-mode HTML test via the new `mode`).
- [x] **Step 5: Commit** — `git add -A src/primut/protocol_model.py src/primut/planning src/primut/protocol_html.py src/primut/protocol_pdf.py src/primut/gui tests/test_protocol_model.py tests/test_protocol.py tests/test_plan_io_graph.py tests/test_review_widget.py tests/test_cli.py && git rm -q src/primut/core/build_order.py tests/test_build_order.py tests/test_colony_protocol.py && git commit -m "refactor(protocol): make the plan protocol model the only protocol shape"`

---

### Task 2: Build the protocol from plan rows (`primut/plan_export.py`)

**Files:**
- Create: `src/primut/plan_export.py`
- Test: `tests/test_plan_export.py`

**Interfaces:**
- Produces: `build_protocol(engine: Engine, plan_id: int, version: int | None = None) -> Protocol` (raises `ValueError` for an unknown plan): loads plan, current (or given) version, `load_plan_graph(engine, plan_id, version)` (row-only), targets (`list_targets` + variants → `final_variants`/`all_variants` with label/mutations), steps grouped into `ProtocolRound`/`ProtocolStep` from `graph.steps` (parent = parent node label or `graph.root.label`, `new_variant` = child node label, `mutations_added`, `status`, `primers` mapped from `graph` step primers (each `PrimerInfo` per `PrimerPair` with child label), `warnings`), outcomes (`list_step_outcomes` for the version → `OutcomeInfo` per step with outcome, observed, unexpected, clone, verified), notes (`note_io.list_notes(engine, "plan", plan_id)` + per-variant notes for targets + step notes → `NoteInfo`), amendments (`list_amendments` with `base_version`/`new_version` numbers and restart variant label → `AmendmentInfo`), `reuse` from `graph.reuse`, `warnings` from `graph.warnings`, header fields (`plan_id`, `plan_version`, `status`, `base_plasmid_name`/`target_cds_name` from `Plasmid`/`CodingSequence`, `parent_plan_name` from `parent_plan_id`, `label_prefix`, `generated_at` = now ISO, `title` = plan name, `mode` from `graph.steps[0].mode` or settings), `variant_prefix = graph.label_prefix`. `protocol_slug(protocol) -> str` (lowercase plan title, non-alnum → `-`).
- Consumes: `io.plan_io` (`get_plan`, `get_version`, `load_plan_graph`, `list_targets`, `list_amendments`, `list_step_outcomes`, `current_version_steps`), `io.note_io`, `io.plasmid_io`, `io.variant_io`, `protocol_model` (Task 1).

- [x] **Step 1: Write failing tests** `tests/test_plan_export.py` (planned draft via `create_planned_draft` with targets `K2N`, `K2N,M4G`, activated, step outcomes recorded: one achieved with clone `c1`, one partial sequenced with salvage; a plan note added; an amendment applied): `build_protocol(engine, plan.id)` returns `title == "Draft"`, `plan_id == plan.id`, `plan_version == 1`, `status == "active"`, `base_plasmid_name == "pET"`, `target_cds_name == "gfp"`; `rounds` have the same steps as `current_version_steps` (new_variant labels match variants, mutations_added, status); the achieved step's `outcome == "achieved"` and `clone_label == "c1"`; `primers` non-empty for a designed step; `notes` contains the plan note with author; after `apply_amendment` `build_protocol(engine, plan.id)` has `plan_version == 2`, `amendments` has one `AmendmentInfo` with `base_version == 1`, `reason`; `build_protocol(engine, plan.id, version=1)` has `plan_version == 1` and no amendments list changes (amendments list is plan-level); `protocol_slug` of "My Plan!" == "my-plan"; unknown plan raises `ValueError`.
- [x] **Step 2: Run to fail** — `uv run pytest tests/test_plan_export.py -q --no-cov` → FAIL missing module.
- [x] **Step 3: Implement** `plan_export.py` with `build_protocol`, `protocol_slug`, helpers `_steps_by_round`, `_notes_for_plan`, `_amendment_infos`.
- [x] **Step 4: Run to pass** — same command → PASS.
- [x] **Step 5: Commit** — `git add src/primut/plan_export.py tests/test_plan_export.py && git commit -m "feat(export): build the protocol model from plan rows"`

---

### Task 3: Exporters (`primut/export.py`) — HTML/PDF/JSON/CSV/SVG/labels + `export_all`

**Files:**
- Create: `src/primut/export.py`
- Modify: `src/primut/protocol_html.py`, `src/primut/protocol_pdf.py` (add the plan-protocol sections: header version/status/plasmid/CDS/parent, outcomes, notes, amendments, reuse, warnings)
- Test: `tests/test_export.py`

**Interfaces:**
- Produces in `export.py`: `ExportRecord(format: str, path: str, timestamp: str, version: int | None, hash: str)`, `export_all(engine, plan_id, out_dir: str | Path, *, formats: Iterable[str] = ("html", "pdf", "json", "csv", "svg"), version: int | None = None) -> list[ExportResult]` where `ExportResult` is a dataclass `ExportResult(format: str, path: Path)` — wait: reuse `protocol.ExportResult`? Ruling: define `ExportResult(format: str, path: Path)` in `export.py`; `formats` validated against `TEMP_EXPORT_FORMATS = ("html", "pdf", "json", "csv", "svg")` (unknown → `ValueError`); writes `<slug>.html`, `<slug>.pdf`, `<slug>.json` (protocol JSON), `<slug>.primers.csv`, `<slug>.variants.csv`, `<slug>.svg`; records `settings_json["exports"]` list entries `{"format","path","timestamp","version","hash"}` (hash = sha256 of the JSON payload) in one transaction via a new `plan_io.record_exports(engine, plan_id, records)`; returns `[ExportResult(format, path)]`. `format_primers_csv(protocol) -> str` (columns `round,step,parent,child,mutations,forward,reverse,forward_tm,reverse_tm,forward_gc,reverse_gc,warnings`), `format_variants_csv(protocol) -> str` (columns `label,mutations,status,verification,source,notes`), `export_svg(protocol, graph, palette) -> str` (delegates to `planning.graph_svg.graph_svg(graph, palette)`), `default_palette() -> Palette` (dark palette from `gui.theme.get_palette(ColorScheme.DARK)` or a small standalone palette with the same attrs so `export.py` doesn't need Qt? Ruling: use a tiny `SimplePalette` dataclass in `export.py` with dark colours so `export` is Qt-free). `export_labels_pdf(labels: list[str], out_path: Path) -> Path` (delegates to `labels.LabelPrintingSystem`).
- `protocol_html.render_html`/`protocol_pdf.render_pdf` include a "Plan & status" header line, "Outcomes", "Notes", "Amendments", "Reuse" sections when those fields are non-empty (no legacy rendering path).
- `plan_io.record_exports(engine, plan_id, records: list[dict]) -> None` merges/replaces `settings_json["exports"]` in one transaction.
- Consumes: `plan_export.build_protocol`, `plan_io.load_plan_graph`/`record_exports`, `protocol_html.render_html`, `protocol_pdf.render_pdf`, `planning.graph_svg.graph_svg`, `labels.LabelPrintingSystem`.

- [x] **Step 1: Write failing tests** `tests/test_export.py`: build a protocol with outcomes/notes/amendment → `export_all(engine, plan.id, out_dir)` writes 6 files (`draft.html`, `.pdf`, `.json`, `.primers.csv`, `.variants.csv`, `.svg`) all non-empty; html contains the plan name, a primer sequence, the plan note text, "Amended" or the amendment reason; pdf bytes start with `%PDF`; json parses and has `plan_id`; primers CSV header + one row per primer pair; variants CSV rows for targets; svg starts `<svg` and contains the target label; `settings_json["exports"]` has 6 records with the version; `export_all(..., formats=("json",))` writes only the JSON; unknown format raises `ValueError`; a minimal `Protocol(plan_id=1, plan_version=1, title="Minimal")` renders HTML with the title and no "Outcomes" section; `export_labels_pdf(["V1","V2"], path)` writes a PDF; `format_primers_csv` with no primers returns the header only; `record_exports` replaces the list.
- [x] **Step 2: Run to fail** — `uv run pytest tests/test_export.py -q --no-cov` → FAIL missing module.
- [x] **Step 3: Implement** `export.py` + the HTML/PDF section additions + `plan_io.record_exports`.
- [x] **Step 4: Run to pass** — `uv run pytest tests/test_export.py tests/test_protocol_html.py tests/test_protocol_pdf.py tests/test_protocol.py -q --no-cov` → PASS.
- [x] **Step 5: Commit** — `git add src/primut/export.py src/primut/protocol_html.py src/primut/protocol_pdf.py src/primut/io/plan_io.py tests/test_export.py && git commit -m "feat(export): add the full export set rendered from the protocol model"`

---

### Task 4: Plan export CLI command + `primut.cli` module

**Files:**
- Create: `src/primut/cli.py`
- Modify: `src/primut/main.py` (parser: `plan create|amend|export`, `editor check`, `version`; remove the legacy `primer`/`protocol`/`export` subcommands and `_cmd_primer`/`_cmd_protocol`/`_cmd_export`/legacy imports `BuildOrderPlanner`, `protocol.export_protocol`, `protocol_model.from_dict`, `PrimerGenerator`, `primer_io`, `load_databank`, `json` (if unused); keep `check-display`)
- Test: `tests/test_cli.py`

**Interfaces:**
- Produces in `cli.py`: `cmd_plan_create(args: argparse.Namespace) -> int` (`--plasmid p.gb --variants v.csv --out plan.json [--name NAME] [--db PATH]`): reads the GenBank with `primut_plasmid_editor.io.genbank.read_genbank` (document.sequence, `document.topology`, CDS annotations — first CDS or a required `--cds-name`? Ruling: target CDS = the first annotation with `kind == "cds"` (or `--cds` 0-based `start:end`), else error), parses the variants CSV (`label,mutations[,notes]` header optional; uses `parse_target_list` on the mutations field), plans via `planning.mutations.validate_targets` + `planner.plan` + `plan_io.create_planned_draft` (db path from `--db` or default engine), writes the protocol JSON via `export_all(..., formats=("json",))` copy to `--out`, prints the plan id + out path, returns 0; errors print to stderr and return 1.
  `cmd_plan_amend(args) -> int` (`--plan-id N --restart LABEL --observed MUTS --out plan.json [--db PATH]`): finds the current version's first failed/partial step; builds candidates via `plan_io.restart_candidates`, selects the candidate whose `label == args.restart` (or key), builds `AmendInput`, runs `planning.amend.amend`, `plan_io.apply_amendment`, writes protocol JSON to `--out`; no failed/partial step → error "no failed or partial step on the current version" exit 1.
  `cmd_plan_export(args) -> int` (`--plan-id N --out DIR [--format ...] [--db PATH]`): `export_all`, prints each path, exit 0.
  `cmd_editor_check(args) -> int` (`path`): loads with `read_genbank`, prints summary (name, length, annotations) exit 0; failure prints error exit 1.
  `cmd_version(args) -> int`: prints `primut.__version__`.
- `main.build_parser` wires only the new subcommands (`plan` with sub-subparsers, `editor check`, `version`, `check-display`); `primut.protocol.export_protocol` is deleted (replaced by `export.export_all`).
- Consumes: `primut_plasmid_editor.io.genbank.read_genbank`, `plan_export`, `export.export_all`, `planning.*`, `io.plan_io`, `io.db.get_engine`.

- [x] **Step 1: Write failing tests** `tests/test_cli.py` (rewrite; remove the old legacy-`export` tests): `main.main(["--cli", "version"])` returns 0 and prints a version; `--cli editor check <tiny gb>` returns 0 and a bad path returns 1; `--cli plan export --plan-id <id> --out <dir> --db <tmpdb>` (after creating a planned draft in the tmp DB) returns 0 and writes files; unknown plan id returns 1 with stderr; `--cli plan create --plasmid <gb> --variants <csv> --out <json> --db <tmpdb>` creates a plan (list_plans has it), writes JSON, exit 0; malformed CSV returns 1 and writes nothing; `--cli plan amend --plan-id <id> --restart K2N --observed K2N --out <json> --db <tmpdb>` on a plan with a partial+sequenced step returns 0 and `plan.version == 2`; on a plan with no failed/partial step returns 1 and stderr mentions failed/partial; `--cli export`/`--cli protocol`/`--cli primer` are rejected (argparse error, exit 2).
- [x] **Step 2: Run to fail** — `uv run pytest tests/test_cli.py -q --no-cov` → FAIL missing commands.
- [x] **Step 3: Implement** `cli.py` + parser wiring in `main.py`. Use a tiny GenBank fixture written in the test (via `primut_plasmid_editor` `PlasmidDocument` or a literal GenBank string) and a variants CSV.
- [x] **Step 4: Run to pass** — `uv run pytest tests/test_cli.py tests/test_main.py -q --no-cov` (run existing main tests too) → PASS.
- [x] **Step 5: Commit** — `git add src/primut/cli.py src/primut/main.py tests/test_cli.py && git commit -m "feat(cli): add plan create, amend, export, editor check, and version commands"`

---

### Task 5: Export tab on the plan detail page

**Files:**
- Modify: `src/primut/gui/pages/plan_detail_page.py`
- Test: `tests/test_export_tab.py`

**Interfaces:**
- Replaces the Export placeholder tab (`_export_label`) with `_export_tab` (`QWidget`): `QCheckBox` `_export_formats: dict[str, QCheckBox]` for `html`, `pdf`, `json`, `csv`, `svg` (all checked); `_export_dir_edit` (`QLineEdit`, default `str(Path(config.output_dir) / protocol_slug)` or config `output_dir`); `_export_button` ("Export", calls `_on_export_clicked`); `_export_results_label` (`QLabel` word-wrap) listing exported paths; `_export_error_label` (`QLabel` with `app.active_palette.error` colour, hidden when empty). `_on_export_clicked`: collect formats (none → error "choose at least one format"); `export_all(engine, plan_id, out_dir, formats=...)`; on success set results text `"Exported:\n" + paths`, reload plan; on `OSError`/`ValueError` show error label (no success text). Export runs inline (the export set is small; no thread needed for Phase 6 — ruling).
- Consumes: `primut.export.export_all`, `plan_export.protocol_slug`, `plan_io.get_plan`.

- [x] **Step 1: Write failing tests** `tests/test_export_tab.py`: planned draft; `app_instance.open_plan(plan.id)`; `page.set_tab("Export")`; assert 5 format checkboxes checked; click `page._export_button` → files exist in the chosen dir, `_export_results_label` contains the html path, `_export_error_label` empty; uncheck all formats → click → `_export_error_label` non-empty, no files; set the dir to a path under `tmp_path`; reload shows outputs; `apply_color_scheme(LIGHT)` does not crash and error label uses the palette error colour.
- [x] **Step 2: Run to fail** — `LD_LIBRARY_PATH="$HOME/.cache/primut-qtdeps" QT_QPA_PLATFORM=offscreen uv run pytest tests/test_export_tab.py -q --no-cov` → FAIL (placeholder has no widgets).
- [x] **Step 3: Implement** the Export tab in `plan_detail_page.py`; keep `tab_names()` unchanged (`Export`).
- [x] **Step 4: Run to pass** — same command (+ `tests/test_plan_detail_page.py`) → PASS.
- [x] **Step 5: Commit** — `git add src/primut/gui/pages/plan_detail_page.py tests/test_export_tab.py && git commit -m "feat(gui): add the export tab to the plan detail page"`

---

### Task 6: Settings author field, DB backup button, Help shortcuts

**Files:**
- Modify: `src/primut/gui/pages/settings_page.py`
- Modify: `src/primut/gui/pages/plan_detail_page.py`? no
- Test: `tests/test_settings_page.py` (extend)

**Interfaces:**
- `SettingsPage` adds: `_author_edit` (`QLineEdit`, initialised from `config.author`), saved on `editingFinished` via `config_manager.save_config` (`config.author = text.strip()`); `_backup_button` ("Back up database") → destination: `db_path.with_name(f"{db_path.stem}.bak-{timestamp}{db_path.suffix}")` or `migrations.backup_database(db_path)` (exists: returns the backup path) — the engine URL's database path via `engine.url.database`; on click calls `backup_database(Path(db_path))` and shows `_backup_label` with the created path (or an error label using the palette error colour). `_shortcuts_label` showing a shortcuts cheat sheet (Esc closes dialogs, Ctrl+Enter confirms dialogs/wizard, editor shortcuts list from the editor page constants if available; plain text list).
- Consumes: `primut.core.config.Config`, `ConfigManager`, `primut.io.migrations.backup_database`.

- [x] **Step 1: Write failing tests** `tests/test_settings_page.py`: `page = app_instance._page("SettingsPage")`; `page._author_edit.setText("Tess"); page._author_edit.editingFinished.emit()` → `app_instance.config_manager.get_config().author == "Tess"`; `default_author(app_instance.config_manager) == "Tess"`; backup: create a file DB under tmp_path and point `app_instance.engine = get_engine(tmp_path/"b.db")`, click `_backup_button` → `_backup_label` text contains `.bak-` and the backup file exists; `_shortcuts_label` text mentions "Esc" and "Ctrl+Enter".
- [x] **Step 2: Run to fail** — `LD_LIBRARY_PATH="$HOME/.cache/primut-qtdeps" QT_QPA_PLATFORM=offscreen uv run pytest tests/test_settings_page.py -q --no-cov` → FAIL.
- [x] **Step 3: Implement** the widgets in `settings_page.py` using `app.active_palette`.
- [x] **Step 4: Run to pass** — same command (+ `tests/test_gui_app.py`) → PASS.
- [x] **Step 5: Commit** — `git add src/primut/gui/pages/settings_page.py tests/test_settings_page.py && git commit -m "feat(gui): add settings author field, database backup, and shortcuts cheat sheet"`

---

### Task 7: Accessibility names, plan warning banner, shortcuts in dialogs

**Files:**
- Modify: `src/primut/gui/pages/plan_detail_page.py`, `src/primut/gui/pages/dashboard_page.py`, `src/primut/gui/pages/review_widget.py`, `src/primut/gui/dialogs.py`, `src/primut/gui/wizard.py`
- Test: `tests/test_accessibility.py`

**Interfaces:**
- Accessible names: `setAccessibleName(...)` on dashboard `_new_button` ("New Plan") and each card Open button ("Open <plan name>"), review `_replan_button` ("Re-plan"), `_pairs_spin` ("Primer pairs per reaction"), detail page Overview buttons (`Record outcome…`, `Amend…`, `Branch…`, `Re-plan`, lifecycle buttons), Rounds `_rounds_outcome_button`, `_rounds_note_button`, dialogs' Save buttons (`OutcomeDialog`/`AmendDialog`/`BranchDialog`/`RePlanDialog` — expose `_save_button` attribute).
- Shortcuts: `Ctrl+Return` (and `Ctrl+Enter` keypad) triggers Save/Finish in `OutcomeDialog`, `AmendDialog`, `BranchDialog`, `RePlanDialog`, `NewPlanWizard` (`QShortcut(QKeySequence("Ctrl+Return"), self)`); `Esc` already closes `QDialog`s (keep).
- Plan warning banner: `PlanDetailPage` Overview `_warning_banner` (`QLabel`, word-wrap, shown when `graph.warnings` non-empty or `graph` is None; text `"Warnings: ..."`, `role="warning"`).
- Consumes: `app.active_palette`.

- [x] **Step 1: Write failing tests** `tests/test_accessibility.py`: after `app_instance.open_plan(plan.id)`, `page._record_outcome_button.accessibleName() == "Record outcome…"`, `_amend_button.accessibleName() == "Amend…"`, `_branch_button.accessibleName() == "Branch…"`; dashboard `_new_button.accessibleName() == "New Plan"`; review `_pairs_spin.accessibleName() == "Primer pairs per reaction"`; an `OutcomeDialog` exposes `_save_button.accessibleName() == "Save"`; a `QShortcut` with key `Ctrl+Return` exists on `AmendDialog` (find via `dialog.findChildren(QShortcut)`) and triggering it calls `save()` (record a step then trigger → step status changes); `_warning_banner` visible with warning text when the graph has a warning (build plan with a manual-design step or inject via `plan_io`? use a plan whose primer design fails: target mutation out of template? simpler: monkeypatch `plan_io.load_plan_graph` to return a graph with a warning, then `show_plan` → banner text contains the warning).
- [x] **Step 2: Run to fail** — `LD_LIBRARY_PATH="$HOME/.cache/primut-qtdeps" QT_QPA_PLATFORM=offscreen uv run pytest tests/test_accessibility.py -q --no-cov` → FAIL.
- [x] **Step 3: Implement** names, shortcuts, banner.
- [x] **Step 4: Run to pass** — same command + `tests/test_dashboard_page.py tests/test_review_widget.py tests/test_outcome_dialog.py tests/test_amend_dialog.py tests/test_branch_dialog.py tests/test_replan_dialog.py tests/test_wizard.py` → PASS.
- [x] **Step 5: Commit** — `git add src/primut/gui tests/test_accessibility.py && git commit -m "feat(gui): add accessible names, dialog shortcuts, and the plan warning banner"`

---

### Task 8: Packaging smoke checks and docs

**Files:**
- Create: `packaging/README.md` (PyInstaller/PyCrucible notes: collect `primut_plasmid_editor` and Qt platform plugins; no QtWebEngine)
- Modify: `docs/usage.md` (export tab, CLI commands, settings author/backup, shortcuts, accessibility)
- Test: `tests/test_packaging_smoke.py`

**Interfaces:**
- `tests/test_packaging_smoke.py`: `python -m primut --cli version` subprocess returns 0 (via `sys.executable`, `-m primut`); `primut` package imports without Qt in a subprocess (`python -c "import primut.planning, primut.export, primut.plan_export"` returns 0); `import primut_plasmid_editor` works; `packaging/README.md` exists and mentions `primut_plasmid_editor`.
- Docs: `docs/usage.md` adds the Export tab (formats, output dir, results, settings_json exports), CLI commands (`plan create/amend/export`, `editor check`, `version`), settings author + backup, shortcuts cheat sheet, accessible names/colour rules; removes references to the legacy `primer`/`protocol`/`export` CLI commands and the `InputPage`/`ProtocolPage`/`SelectionPage` pages (and updates the Home-page retirement note).

- [x] **Step 1: Write failing tests** `tests/test_packaging_smoke.py`: subprocess `[sys.executable, "-m", "primut", "--cli", "version"]` → returncode 0 and stdout non-empty; subprocess `[sys.executable, "-c", "import primut.planning, primut.export, primut.plan_export"]` → 0; `packaging/README.md` exists and contains "primut_plasmid_editor".
- [x] **Step 2: Run to fail** — `uv run pytest tests/test_packaging_smoke.py -q --no-cov` → FAIL (missing `--cli version`/`packaging/README.md`).
- [x] **Step 3: Implement** `packaging/README.md` + `docs/usage.md` section (the `--cli version` command comes from Task 4).
- [x] **Step 4: Run to pass** — same command → PASS.
- [x] **Step 5: Commit** — `git add packaging/README.md docs/usage.md tests/test_packaging_smoke.py && git commit -m "docs(gui): document export, CLI, settings, and add packaging notes"`

---

### Task 9: Legacy page removal (`InputPage`, `ProtocolPage`, `SelectionPage`)

**Files:**
- Delete: `src/primut/gui/pages/input_page.py`, `src/primut/gui/pages/protocol_page.py`, `src/primut/gui/pages/selection_page.py`, `tests/test_selection_page.py`, `src/primut/protocol.py`
- Modify: `src/primut/gui/pages/__init__.py` (drop the exports), `src/primut/gui/app.py` (remove the `("Home", "SelectionPage")`, `("User Input", "InputPage")`, `("Protocol Results", "ProtocolPage")` NAVIGATION entries; update docstrings' example page name), `src/primut/gui/pages/wt_protein_page.py` (remove any `selection_page` import), `docs/usage.md` (remove Home/SelectionPage retirement prose referencing the page as still reachable), `tests/test_gui_app.py` (drop the `InputPage` navigation test and the `test_input_page_*` tests; keep `show_frame` test on a remaining page), `tests/test_gui_smoke.py` (drop `InputPage`/`ProtocolPage` from the page-class lists)
- Test: `tests/test_gui_smoke.py`, `tests/test_gui_app.py` (updated)

**Interfaces:**
- `primut.gui.pages` no longer exports `InputPage`, `ProtocolPage`, `SelectionPage`; `MutagenesisApp.NAVIGATION` has no entries for them (first entry stays `("Dashboard", "DashboardPage")`); `primut.protocol` module is deleted; `import primut.gui.pages.input_page` raises `ModuleNotFoundError`.
- Consumes: `GUI page contract`; nothing else.

- [x] **Step 1: Write failing tests** update `tests/test_gui_smoke.py`: `importlib.import_module("primut.gui.pages.input_page")` raises `ModuleNotFoundError`, same for `protocol_page`/`selection_page`/`primut.protocol`; `not hasattr(primut.gui.pages, "InputPage")` etc.; `MutagenesisApp.NAVIGATION` page names exclude `InputPage`/`ProtocolPage`/`SelectionPage`; update `tests/test_gui_app.py` `test_navigation_switches_pages` to use `("InputPage")`→ a remaining page such as `DatabankPage` and delete the `test_input_page_*` tests (and any `SelectionPage` page test). Run to fail.
- [x] **Step 2: Run to fail** — `LD_LIBRARY_PATH="$HOME/.cache/primut-qtdeps" QT_QPA_PLATFORM=offscreen uv run pytest tests/test_gui_smoke.py tests/test_gui_app.py -q --no-cov` → FAIL.
- [x] **Step 3: Delete the files, remove the exports/NAVIGATION entries, update `docs/usage.md` and tests.
- [x] **Step 4: Run to pass** — same command + `tests/test_startup.py tests/test_dashboard_page.py tests/test_selection_page.py` (the latter deleted) → PASS.
- [x] **Step 5: Commit** — `git rm -q src/primut/gui/pages/input_page.py src/primut/gui/pages/protocol_page.py src/primut/gui/pages/selection_page.py src/primut/protocol.py tests/test_selection_page.py && git add -A src/primut/gui tests docs/usage.md && git commit -m "refactor(gui): remove the retired legacy pages and legacy protocol facade"`

---

### Task 10: Quality gate and full suite

**Files:** none (checks only; fix whatever the gate reports)

- [x] **Step 1: Run the full suite** — `LD_LIBRARY_PATH="$HOME/.cache/primut-qtdeps" QT_QPA_PLATFORM=offscreen uv run pytest -q --no-cov` → all pass.
- [x] **Step 2: Lint, format, type-check** — `uv run ruff check --fix . && uv run ruff format . && uv run ruff check src/primut tests packages/primut-plasmid-editor && uv run ruff format --check src/primut tests packages/primut-plasmid-editor && uv run zuban check src/primut packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests` → clean; commit fixes.

---

## Self-review notes

- **Spec coverage:** §11.1 output set (Task 3: HTML/PDF/JSON/CSV/SVG, labels), §11.2 single model (Task 1/2), §11.3 protocol content (Task 2 + HTML/PDF sections Task 3), §12.2 Settings author + backup (Task 6), §12.4 export tab (Task 5), §12.5/12.6/12.7 accessibility/shortcuts/errors (Task 6, Task 7), §14 error handling (CLI Task 4, dialogs), §15 testing (golden-free smoke tests, full gate Task 9), §16.4 CLI compatibility (Task 4), §17 Phase 6 exit (Tasks 2–8).
- **Type consistency:** `Protocol` extensions (T1) consumed by `build_protocol` (T2) and HTML/PDF/export (T3); `export_all` (T3) used by CLI (T4) and Export tab (T5); `record_exports` (T3) in `plan_io`; `protocol_slug` (T2) used by T3/T5; `config.author`/`default_author` (existing) used by T6; `--cli version` (T4) used by T8 smoke test.
- **Review Focus coverage:** 1 → T1 model/strict-from_dict/legacy-removed tests, T9 page removal tests; 2 → T2/T3 tests (rows, outcomes, notes, amendment, version); 3 → T4 CLI error tests; 4 → T5 export tab tests (error/empty selection/colour scheme); 5 → T6 author/backup/shortcuts tests, T8 smoke.
- **Proportion:** 10 tasks; code blocks only where the test values pin behaviour.
