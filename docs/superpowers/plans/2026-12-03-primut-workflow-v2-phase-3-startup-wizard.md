# PriMut Workflow v2 — Phase 3 Startup, Dashboard, and New Plan Wizard

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the static task-selection home page with a real dashboard and open the New Plan wizard when no plan exists, so a new user can get from launch to a saved draft plan.

**Spec:** `docs/development/PriMut_software_specification.md` v2.0 — §5.4 (startup), §16.1 (the old Home / task-selection page is retired), §17 phase 3 ("New user reaches a saved draft plan"), and acceptance scenarios 1–3 (§17.1).

**Prerequisite:** Phase 0 data model (done: `Plasmid`, `CodingSequence`, `Variant`, `MutagenesisPlan`, `PlanVersion`, `PlanTarget`, `PlanStep`, `StepOutcome`, `Amendment`, `Note`) and `plan_io`/`plasmid_io` APIs. Phase 1–2 editor is done and embedded as `EditorPage`.

**Scope boundary:** This phase builds the *shell and the draft-plan path*. Reuse planning, primer design, rounds, and the graph are Phase 4. Execution/amend is Phase 5. No new persistence tables; use the existing `plan_io` APIs.

## Global Constraints

- Python **3.13**; type hints; Google-style docstrings; ruff line width **120**; zuban clean.
- All Qt tests run headless with `QT_QPA_PLATFORM=offscreen` and the `qapp` fixture.
- Pages follow the existing contract: `Page(parent, app)` where `app` is `MutagenesisApp`; thin pages, logic in `core`/`io`.
- No new database tables; no schema changes.
- The dashboard must not block the UI thread on database work.
- Keep the existing colour-scheme system; use `app.active_palette` and the `role` QSS properties.

---

### Task 1: Dashboard page

**Files:**
- Create: `src/primut/gui/pages/dashboard_page.py`
- Modify: `src/primut/gui/pages/__init__.py`
- Modify: `src/primut/gui/app.py`
- Test: `tests/test_dashboard_page.py`

**Interfaces:**
- Produces: `DashboardPage(ScrollableFrame)` with `refresh()`, `plan_rows() -> list[dict]` (id, name, status, updated, progress), and signals `newPlanRequested` and `openPlanRequested(int)`.
- Consumes: `plan_io.recent_plans(engine, limit)`, `plan_io.list_plans(engine, status=...)`, `plan_io.list_steps(version_id)` for progress.

**Rules:**
- Show the most recently updated plans with name, status, a progress bar (achieved / total steps), and an "Open" button.
- Empty database: show a short welcome panel with a "New Plan" button (the wizard opens from here).
- `refresh()` re-reads the database; the page never caches stale rows.
- A "New Plan" action is always available in the header.

- [x] **Step 1: Write the failing tests**

```python
def test_dashboard_lists_recent_plans(qapp, app_instance) -> None:
    from primut.gui.pages.dashboard_page import DashboardPage
    page = app_instance._page("DashboardPage")
    assert isinstance(page, DashboardPage)
    assert page.plan_rows() == []  # empty database
    assert page.empty_visible() is True


def _create_plan(engine, name: str = "Demo"):
    """Create a plasmid + target CDS + draft plan, returning the plan."""
    from primut.io import plasmid_io, plan_io
    plasmid = plasmid_io.create_plasmid(engine, name="p", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, plasmid.id, name="cds", start=0, end=9, is_target=True)
    return plan_io.create_plan(engine, name=name, base_plasmid_id=plasmid.id, target_cds_id=cds.id)


def test_dashboard_shows_a_created_plan(qapp, app_instance) -> None:
    _create_plan(app_instance.engine, "Demo")
    page = app_instance._page("DashboardPage")
    page.refresh()
    rows = page.plan_rows()
    assert len(rows) == 1
    assert rows[0]["name"] == "Demo"
    assert page.empty_visible() is False
```

- [x] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_dashboard_page.py -q`
Expected: FAIL with missing `dashboard_page`.

- [x] **Step 3: Implement the page and register it**

- Add `("Dashboard", "DashboardPage")` as the first navigation entry and show it at startup.
- Keep `SelectionPage` registered (it is still referenced by existing tests and help content) but not the startup page.
- Emit `newPlanRequested` from the header and empty-state buttons.

- [x] **Step 4: Run the tests**

Run: `uv run pytest tests/test_dashboard_page.py tests/test_gui_app.py -q`
Expected: PASS (update any navigation-count expectations that assume the old list).

- [x] **Step 5: Commit**

```bash
git add src/primut/gui/pages/dashboard_page.py src/primut/gui/pages/__init__.py src/primut/gui/app.py tests/test_dashboard_page.py
git commit -m "feat(gui): add plans dashboard"
```

---

### Task 2: New Plan wizard shell and step navigation

**Files:**
- Create: `src/primut/gui/wizard.py`
- Create: `src/primut/gui/pages/wizard_pages.py` (or one module per step)
- Modify: `src/primut/gui/app.py`
- Test: `tests/test_wizard.py`

**Interfaces:**
- Produces: `NewPlanWizard(QDialog)` with `steps` (a list of step widgets), `current_step`, `next()`, `back()`, `finish()`, `draft_name`, and signal `planSaved(int)`.
- Produces: step widgets `BaseSequenceStep`, `PlasmidStep`, `MutationsStep`, `ReviewStep`, each with `is_valid() -> bool` and `summary() -> str`.
- Consumes: `plan_io.create_plan`, `plasmid_io.create_plasmid`, `variant_io`.

**Rules:**
- Steps validate before Next/Finish is enabled; Back never loses entered data.
- Finish creates a `MutagenesisPlan` with status `draft` plus version 1, then emits `planSaved(plan_id)` and closes.
- Cancel leaves no partial plan.
- The wizard is modal but must be constructible and testable without `exec()`.

- [x] **Step 1: Write the failing tests**

```python
def test_wizard_requires_base_sequence(qapp, app_instance) -> None:
    from primut.gui.wizard import NewPlanWizard
    wizard = NewPlanWizard(app_instance)
    assert wizard.current_step == 0
    assert wizard.can_go_next() is False
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    assert wizard.can_go_next() is True


def test_wizard_finish_saves_draft_plan(qapp, app_instance) -> None:
    from primut.gui.wizard import NewPlanWizard
    from primut.io import plan_io
    wizard = NewPlanWizard(app_instance)
    wizard.set_name("Draft 1")
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.go_to_step(wizard.last_index)
    wizard.finish()
    plans = plan_io.list_plans(app_instance.engine)
    assert [p.name for p in plans] == ["Draft 1"]
    assert plans[0].status == "draft"
```

- [x] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_wizard.py -q`
Expected: FAIL with missing `primut.gui.wizard`.

- [x] **Step 3: Implement the shell and steps**

- `QStackedWidget` for steps plus a Back/Next/Finish button row.
- `ReviewStep` shows the collected summary.
- Persist only on Finish.

- [x] **Step 4: Run the tests**

Run: `uv run pytest tests/test_wizard.py -q`
Expected: PASS.

- [x] **Step 5: Commit**

```bash
git add src/primut/gui/wizard.py src/primut/gui/pages/wizard_pages.py tests/test_wizard.py
git commit -m "feat(gui): add new plan wizard shell"
```

---

### Task 3: Startup behaviour — wizard on an empty database

**Files:**
- Modify: `src/primut/gui/app.py`
- Test: `tests/test_startup.py`

**Interfaces:**
- Produces: `MutagenesisApp.startup()` returning `"dashboard"` or `"wizard"`, and a `New Plan` action wired from the dashboard to the wizard.
- Consumes: `plan_io.list_plans(engine, limit=1)`.

**Rules:**
- If there are no plans, open the wizard at the base-sequence step after the window is shown; cancelling lands on the dashboard's empty state.
- If plans exist, show the dashboard with the most recent highlighted.
- Never open the wizard twice (guard against re-entry).

- [x] **Step 1: Write the failing tests**

```python
def test_startup_opens_wizard_without_plans(qapp, app_instance, monkeypatch) -> None:
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    app_instance.startup()
    assert opened == [1]
    assert app_instance._current_page_name() == "DashboardPage"


def test_startup_shows_dashboard_with_plans(qapp, app_instance, monkeypatch) -> None:
    _create_plan(app_instance.engine, "Existing")
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    app_instance.startup()
    assert opened == []
    assert app_instance._current_page_name() == "DashboardPage"
```

- [x] **Step 2: Run the tests to verify they fail**

Run: `uv run pytest tests/test_startup.py -q`
Expected: FAIL with missing `startup`.

- [x] **Step 3: Implement startup dispatch and wire the dashboard**

- `open_new_plan_wizard()` constructs the wizard, connects `planSaved` to dashboard refresh + navigation, and shows it.
- Call `startup()` at the end of `__init__` instead of `show_frame("SelectionPage")`.

- [x] **Step 4: Run the tests**

Run: `uv run pytest tests/test_startup.py tests/test_gui_app.py -q`
Expected: PASS.

- [x] **Step 5: Commit**

```bash
git add src/primut/gui/app.py tests/test_startup.py
git commit -m "feat(gui): open the new plan wizard on an empty database"
```

---

### Task 4: Quality gate and documentation

**Files:**
- Modify: `packages/primut-plasmid-editor/README.md`? (no — editor unchanged)
- Modify: `docs/usage.md`
- Modify: `CHANGELOG.md` (via the project's existing tooling only if applicable)

**Rules:**
- Document the dashboard, the wizard steps, and the empty-database behaviour.
- Record that `SelectionPage` is no longer the startup page.

- [x] **Step 1: Update docs**

- [x] **Step 2: Run the full gate**

```bash
uv run pytest -q
uv run ruff check src/primut tests packages/primut-plasmid-editor
uv run ruff format --check src/primut tests packages/primut-plasmid-editor
uv run zuban check src/primut packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests
```

- [x] **Step 3: Commit**

```bash
git add docs/usage.md
git commit -m "docs(gui): document the dashboard and new plan wizard"
```

---

## Self-review notes

- **Spec coverage:** §5.4/§16.1 startup and retirement of the static home (Tasks 1, 3); §17 phase-3 exit criterion "new user reaches a saved draft plan" (Tasks 2–3); acceptance scenarios 1 and 2 (Task 3).
- **Deferred to Phase 4:** reuse planning, shared intermediates, rounds, primer design, review, graph. Phase 4 consumes the draft plan created here.
- **Risk:** existing tests assume `SelectionPage` is the startup page; Task 1 and Task 3 update those expectations rather than preserving stale behaviour.
