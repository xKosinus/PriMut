# PriMut Workflow v2 — Phase 4 Planning: Design

**Status:** awaiting approval
**Spec:** `docs/development/PriMut_software_specification.md` §6 (mutations), §7 (plans, planner, reuse, shared intermediates, review screen, plan detail page), §9 (primer design), §10.3 (planning tables), §13 (layering, module map, threading).

## Intent and why

Phase 3 ends with a saved **draft plan** whose plasmid, target CDS, and a free-text mutation wish-list exist in the database (`plan_io.create_draft_plan`). Phase 4 turns that draft into an executable plan: it maps the wish-list into validated **target variants**, runs the pure **planner** (reuse, shared intermediates, rounds, build order), designs **primers** per step against the actual parent sequence, persists the graph as `PlanTarget` / `PlanStep` rows on version 1, and gives the user the **review screen** and the **plan detail page** (all six tabs) with an interactive graph, re-planning controls (exclude a reuse candidate, change primer pairs per reaction, mode, label prefix), and plan lifecycle actions (save draft, activate, pause, complete, abandon, archive). It is the foundation Phase 5 (execution, outcomes, amend, branch) and Phase 6 (export) consume.

User decision (2026-12-21): **full planner with interactive graph editing and all six tabs and re-planning**, "so that all the foundation is prepared".

## Goals

- `primut.planning` pure package (no Qt, no DB, no file I/O): planning-layer dataclasses, planner, primer grouping/batching, reuse + shared-intermediate optimisation, primer design per step, deterministic output, graph layout + SVG, validation warnings.
- `plan_io` mapping: turn a `PlanGraph` into version-1 targets/steps (atomic transaction) and back (load a `PlanGraph` from a saved version), plus the mutations-to-`Variant` mapping needed for targets.
- Wizard integration: parse the wish-list into target variants, validate mutations against the CDS (WT residue, codon, conflicts, duplicates), then plan and save graph + targets + steps in the draft plan.
- Review screen: inputs summary, graph preview, rounds table, reuse summary, warnings, cost estimate, controls for primer pairs per reaction / protocol mode / label prefix / plan note, reuse-candidate exclusion + re-plan, and Save draft / Activate.
- Plan detail page with six tabs (Overview, Graph, Rounds, Variants, History, Export placeholder), interactive graph node selection with a details panel, and quick actions.
- Dashboard: "Open" on a row opens the plan detail page; row shows draft/active status and real progress.

## Non-goals (deferred, per spec phases)

- Phase 5: recording outcomes, notes workflow, restart picker, salvage constructs, amendments, branches (the detail page's action buttons for these are present but disabled with a tooltip until Phase 5), algorithm `planning.amend.py` / `branch.py`.
- Phase 6: HTML/PDF/JSON/CSV/SVG export, labels, CLI, packaging, accessibility audit.
- Editor integration beyond overlays already present; plasmid revision/compare UI beyond a simple banner.
- The old `core/build_order.py` stays as-is for the legacy pages until Phase 5/6 replaces those pages.

## Anti-goals

- No silent replanning that drops history.
- No GUI-domain logic leaks: GUI calls `planning` + `io`; no domain logic in `gui/`.
- No new DB tables or schema changes.
- No non-deterministic planner output (same input → same graph; explicit tie-breakers).

## Constraints

- Python 3.13, type hints, Google docstrings, ruff (line 120, rules B/D/C4/S/F/E/W/UP/I/RUF), zuban clean, pytest, headless Qt (`QT_QPA_PLATFORM=offscreen` with the qtdeps `LD_LIBRARY_PATH`).
- Planner runs on a `QThread` when > 200 ms (spec §13.5); small plans run inline in tests. `plan()` is pure and receives copies.
- Colour-scheme contract: `app.active_palette`, `role` QSS properties, shape + line style + label in addition to colour in the graph.
- Page contract `Page(parent, app)`; pages thin, logic in `planning`/`io`.
- No new persistence tables; existing `PlanTarget`, `PlanStep`, `StepOutcome`, `Amendment`, `Note`, `Primer` rows.

## Approaches considered

1. **Extend `core/build_order.py` in place.** Cheap, but its `Protocol` model is the legacy protocol export and lacks the DAG targets/reuse/rounds invariants and purity boundary; spec §16.1 retires it in favour of `primut.planning`. Not chosen.
2. **Pure `primut.planning` package + `plan_io` mapper + thin GUI pages** (spec §13). Chosen: keeps domain logic testable headlessly, lets Phase 5 amend/branch reuse the planner, and makes the graph SVG pure.
3. **Put planning in `io`/`gui`.** Fastest to write but violates layering and would block Phase 5/6 reuse. Not chosen.

## Design

### 0. Settled questions (from the builder check)

1. **Re-plan of a draft.** Re-plan is allowed only while the plan status is `draft` and replaces version 1's `PlanStep`/`PlanTarget` rows and version-1 variant rows in place (delete + re-insert inside one transaction; any outcome/note pointing at a version-1 step belongs to a draft that has not started, and outcomes are forbidden on draft steps). A re-plan of an `active`/`paused` plan instead creates a **new `PlanVersion`** with `reason="replan"` (spec §10.3 already lists `replan`); the old version is left untouched. `Variant` rows are created/upserted by mutation-set key: for targets, label = `label_prefix + canonical mutation key` unless a variant for the same base plasmid + CDS + mutation set already exists (then it is reused); intermediates are not persisted as `Variant` rows in Phase 4 (they are synthetic planning nodes with no DB identity) unless they coincide with an existing variant — the persisted `PlanStep.child_variant_id` uses the target variant for target-producing steps and a lazily created `planned` variant (origin `"planned"`) for an intermediate child. This keeps `PlanStep` foreign keys satisfiable.
2. **Root.** `PlanGraph.root` is always the base plasmid (`parent_variant_id=None`) unless the plan has a `fork_variant_id` (a branch/restart, Phase 5); then the root is that variant. Reused constructs are nodes that are already available: they are not produced by a step and appear as parents of later steps (with a `ReuseRecord`); their variants are existing DB rows. A target satisfied by a reused variant has a `PlanStep` with `status="satisfied"` and `parent_variant_id=None`, `child_variant_id` = reused target, `mutations_added` = the target's full mutation set, or no step if it equals the root. `PlanGraph` carries an explicit `nodes` list so the layout can draw nodes with no incoming step.
3. **Settings.** Review decisions are stored in `MutagenesisPlan.settings_json` as a JSON object: `{"primer_settings": {...}, "max_primer_groups_per_step": 1, "mode": "standard", "label_prefix": "", "codon_table": "standard", "excluded_reuse": ["label", ...]}`. `create_draft_plan` gains `settings_json` and `description` stays the plan description (wizard passes `""`; the mutation wish-list moves to the target table); the review's "plan note" is a `Note(subject_type="plan")` row created with the plan in the same transaction.
4. **Two primer groups in one step.** `GraphStep.mutations_added` is a merged tuple of canonical mutation strings for the whole step (union of both groups); `GraphStep.primers` is a list of `PrimerPair`s in application order (each pair designed against the sequence mutated by the previous pairs in the step); the child's mutation set is the union and no intermediate node is stored for the intra-step sequence.
5. **Template handling.** `planning.primer_design` (new pure helper) extracts a `flank + CDS + stop + flank` window from the parent plasmid around the target CDS (30 nt flanks clipped at plasmid bounds; for circular plasmids the flanks wrap; for `strand=-1` the window is reverse-complemented and mutation positions mirrored). `PrimerGenerator` keeps its existing convention (CDS offset = `flank_size_bases`); it gains no plasmid-offset knowledge. Coordinates in `PrimerPair` (`binding_start/end`, `overlap_start/end`) are **plasmid-relative** (window start + CDS start + CDS-relative offset; mirrored for minus strand).
6. **Codon overrides.** The planner's `PlanMutation` holds the chosen mutant codon (override if given, else `core.sequence.best_codon`). `core.mutation` gains optional `codon_overrides: dict[int, str] | None` parameters on `_create_mutated_sequence`, `count_nt_changes`, `split_by_max_nt_changes` and `apply_mutations` (default `None` keeps current behaviour); the planner passes overrides through for parent sequences and primer design. `mutations_added` remains the canonical mutation strings; the codon choice is stored in `settings_json`/`primer_set_json` (the `PrimerPair` carries the mutated codons via its sequences).
7. **Primer design failure.** `needs_manual_design` is a `GraphStep` field (bool) plus a warning; the persisted `PlanStep.status` uses the existing allowed value `"planned"` and `primer_set_json` stores `{"primers": [...], "needs_manual_design": true, "warnings": [...]}` — no `STEP_STATUSES` change.
8. **Available constructs.** A variant is reusable when `status == "achieved"` or `verification != "none"` (equivalent to "achieved/verified" in the spec; the DB has no separate `verified` status value and `plan_io.STEP_STATUSES` has no `verified`). "Other plans" are their `PlanStep`/`PlanTarget` variants joined through the same status rule (a `plan_io.list_available_constructs(engine, base_plasmid_id, cds_id)` query).
9. **Dashboard progress.** After Phase 4 the row progress is `(achieved_or_verified_targets, total_targets)` when the plan has targets, falling back to steps for legacy/unplanned plans; the card subtitle shows `x/y targets · a/b steps`.
10. **Legacy/empty plans.** `load_plan_graph` returns `None` (no graph saved) for plans with no steps/targets; the detail page shows "Not planned yet" with a Re-plan/Plan action opening the review screen. Re-plan for an existing draft is a modal `ReviewDialog` (reusing the wizard review widget) opened from the detail page; the wizard embeds the same review widget inline as its final step.
11. **GraphLayout nodes.** `PlanGraph.nodes: list[GraphNode]` (id, kind: root|reuse|intermediate|target, label, mutations, round, status, variant_key) is derived by the planner and is the single source for layout + hit-testing; `layout(graph)` positions nodes by round (columns) with one row per node; long mutation lists wrap to multiple lines and are elided with a tooltip.
12. **Plan note.** The review's plan note is a `Note(subject_type="plan", subject_id=str(plan_id))` row (spec §10.4) written in the same transaction as the plan save; `MutagenesisPlan.description` keeps a short plan description (default `""`). Existing plans whose description holds the wish-list keep it as description text (no migration; the Overview tab shows description + notes).

### 1. `primut.planning.model` — planning-layer dataclasses

Plain frozen dataclasses (no ORM): `VariantRef` (key, label, mutations tuple, status, source, plasmid_id/cds_id refs), `PlasmidRef`, `CDSRef`, `AvailableConstruct`, `TargetVariant` (label, mutations, codon_overrides, note), `PrimerSettings` (defaults from spec §9.1: min length 30, min 3′ extension 15, max 45, target Tm 68, Tm floor 55, max Tm diff 3, merge 21, max nt changes 6, GC bands 40–60/60–70, primer pairs per reaction 1, codon table id), `ProtocolMode` (reuse `protocol_model.ProtocolMode`), `GraphNode`, `GraphStep` (round_number, order_in_round, parent, child, mutations_added, primers, mode, status, needs_manual_design, notes, warnings), `PrimerPair` (forward/reverse sequences, Tms, GCs, plasmid-relative binding/overlap coordinates, covered mutations, warnings, manual), `GraphRound`, `ReuseRecord`, `PlanWarning`, `PlanGraph` (root, nodes, steps, rounds, targets, reuse, warnings, estimated_reactions, estimated_rounds, label_prefix, settings, excluded_reuse), `PlannerInput` per spec §7.3. JSON round-trip helpers (`to_dict`/`from_dict`) for persistence.

### 2. `primut.planning.mutations` — target mapping and validation

Parse/normalise target mutation lists (reuse `core.mutation`), validate against the translated target CDS: WT residue matches, mutant codon encodes the requested residue (codon override validated for the residue), no unexpected stop before the native stop, no conflicts (two mutations in one codon or overlapping codons), duplicate variant sets merged/rejected, variant identical to base rejected unless WT control. Produces `PlanMutation` (mut ref, codon index, wt codon, mutant codon, nt edit, resulting codon). Warnings: close mutations (< 21 nt) will be merged, restriction site change (when Biopython restriction analysis available), already in databank (reuse). Also parses the pasted list (`#` comments, comma/whitespace separated mutations, blank lines ignored) per spec §6.1.

### 3. `primut.planning.planner` — pure planner

`planner.plan(PlannerInput) -> PlanGraph`, deterministic pipeline per spec §7.3 steps 1–10:
1. Normalise/reject target sets.
2. Collect available constructs (base plasmid root, achieved/verified databank + other plans via answer 8, restart point).
3. Find reuse candidates (subset rule §7.5: same base plasmid hash / accepted compatible, same CDS, achieved/verified, subset of target, no unexpected mutations). A construct equal to a target satisfies it. Rejected reuse candidates (`excluded_reuse` in `PlannerInput`) are skipped.
4. Find shared intermediates: greedy subset search that maximises reactions saved (spec §7.4), tie-break by most targets covered, then smallest mutation count, then natural sort of mutation string. Subsets restricted to mutations shared by ≥ 2 unsolved targets; exhaustive for ≤ 12 distinct mutations, largest-saving prefixes otherwise (deterministic).
5. Group mutations into primer groups: merge within 21 nt; split groups with > 6 nt changes (`core.mutation.merge_close_mutations`, `split_by_max_nt_changes`, codon overrides applied per answer 6).
6. Batch groups into steps respecting `max_primer_groups_per_step` (1 or 2) and primer-group constraints.
7. Build the DAG (acyclic; child mutation set = parent ∪ mutations_added; duplicate child sets merged; rounds = topological levels; every target reachable; step parent available in an earlier round or root). Emit `nodes` per answer 11.
8. Design primers per step against the **actual parent sequence** (answer 5 window + `PrimerGenerator`); failure → `needs_manual_design` + warning, plan still valid (answer 7).
9. Score: reactions, then rounds, then manual primers, then warnings.
10. Attach reuse records + warnings; estimate reactions/rounds.

### 4. `primut.planning.graph_svg` — pure SVG + layout

Layered DAG layout from `PlanGraph.nodes` + `steps` (rounds as columns, rows per node); nodes styled with shape + line style + label for root / reuse / intermediate / target / needs-manual; edges labelled with mutations added (wrapped/elided); legend; palette protocol like `core/graph_svg.py`. `layout(graph) -> GraphLayout` returns node boxes and edge paths for GUI hit-testing; `render_svg(graph, layout, palette) -> str` returns the SVG.

### 5. `primut.planning.review` — review summary

Pure function `summarise(graph) -> ReviewSummary`: inputs (base plasmid, CDS, target count, codon table, mode, primer pairs per step), rounds table rows, reuse summary with reactions saved per reuse, satisfied targets, warnings grouped, cost estimate (reactions, rounds, primers, manual steps), re-plan controls values. Used by the review screen and the plan detail Overview tab.

### 6. `primut.io.plan_io` mapping (no schema changes)

- `save_plan_graph(engine, plan_id, graph, *, settings_json=None, plan_note=None, replace_version=True)`: one transaction. For a `draft` plan replaces version-1 `PlanTarget`/`PlanStep` rows and upserts `Variant` rows (origin `"planned"`, label prefix, dedupe by base plasmid + CDS + mutation set); for a non-draft plan creates a new `PlanVersion(reason="replan")` with the graph (via `create_version`) and sets it current. Updates `settings_json`; writes the plan note as a `Note(subject_type="plan")`. Rollback on any failure. Extends `plan_io` validation for step statuses (`satisfied` already allowed).
- `load_plan_graph(engine, plan_id, version=None) -> PlanGraph | None`: rebuild model from version targets/steps (including variant labels/statuses from DB, primer JSON, rounds, reuse records reconstructed from the graph JSON stored in the version's `note`/settings or rebuilt from steps). Plan: store the full `PlanGraph` JSON in a `settings_json` key `"graph"` for lossless reload, while still writing normalised `PlanTarget`/`PlanStep` rows.
- `list_available_constructs(engine, *, base_plasmid_id, cds_id) -> list[AvailableConstruct]` per answer 8.
- `create_draft_plan` gains `settings_json: str = "{}"` and optional `targets`/`graph` handling stays with the wizard calling `save_plan_graph` right after in the same call? Plan: `create_draft_plan` keeps its signature plus `settings_json`; the wizard calls `create_draft_plan` then `save_plan_graph` in one outer transaction? — `create_draft_plan` runs its own session; the wizard's Finish instead calls a new `plan_io.create_planned_draft(..., targets, graph, settings_json, plan_note)` which does everything (plasmid, CDS, plan, version, targets, steps, variants, note) in **one** transaction. `create_draft_plan` remains for the no-graph path (existing tests).
- `plan_progress` (dashboard): targets achieved-or-verified / total when targets exist, plus step counts.

### 7. Wizard integration

`MutationsStep` becomes a real target table (paste list + editable rows with label + mutations; CSV/TSV optional) with validation feedback; `ReviewStep` becomes the review screen (inputs, static SVG graph preview, rounds table, reuse summary, warnings, cost, primer-pairs-per-reaction, mode, label prefix, re-plan on reuse exclusion) and `finish()` runs the planner + `create_planned_draft` atomically (draft plan). `BaseSequenceStep`/`PlasmidStep` unchanged. The review widget lives in `gui/pages/review_widget.py` shared by the wizard and the detail page's re-plan dialog.

### 8. GUI pages

- `src/primut/gui/pages/plan_detail_page.py` (`PlanDetailPage(Page)`): six tabs — Overview (status, progress, inputs, description+notes, quick actions), Graph (interactive SVG via layout hit-testing, node details panel, context menu placeholders for Phase 5), Rounds (table of rounds/steps/primers/status), Variants (target table with status/verification/source), History (versions, placeholder for amendments/branches/events), Export (placeholder for Phase 6). `show_plan(plan_id)` loads the graph.
- `src/primut/gui/pages/dashboard_page.py`: `openPlanRequested` connected via app to open the detail page; rows show real progress.
- `src/primut/gui/pages/review_widget.py` + `gui/dialogs.py` `RePlanDialog`: re-plan controls for an existing draft.
- `src/primut/gui/app.py`: `open_plan(plan_id)` shows `PlanDetailPage` and loads the plan; add a nav entry ("Plan", "PlanDetailPage") after Dashboard; register `PlanDetailPage` in `pages/__init__.py`.

### 9. Threading

Planner + primer design run through `app._run_in_background` when called from the review screen for large inputs (targets × mutations > threshold, default 50) and inline otherwise; tests use inline.

## What is left to the builder

Exact names of dataclass fields beyond those in the spec, tie-break details of the greedy intermediate search for > 12 mutations, the exact QSS properties for the new pages, and the QWidget class names for the tab widgets. The implementation plan will pin these.
