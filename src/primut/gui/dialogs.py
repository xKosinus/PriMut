"""
Qt dialogs for the PriMut GUI.

Each dialog is a ``QDialog`` that takes the parent widget and the main
application in its constructor, and an optional callback for when it is closed
with a result.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
)


def _engine(app: object) -> Any:
    """Return the application's SQLModel engine (or ``None`` if unavailable)."""
    return getattr(app, "engine", None)


def _make_shortcut(parent: Any, slot: Callable[[], Any]) -> QShortcut:
    """Create ``Ctrl+Return`` and keypad ``Ctrl+Enter`` shortcuts on ``parent`` wired to ``slot``."""
    shortcut = QShortcut(QKeySequence("Ctrl+Return"), parent)
    shortcut.activated.connect(slot)
    keypad = QShortcut(QKeySequence("Ctrl+Enter"), parent)
    keypad.activated.connect(slot)
    return shortcut


class SequenceManagementDialog(QDialog):
    """Load or delete saved wild-type sequences."""

    def __init__(self, parent: Any, app: object, on_load: Callable[[str, str], None] | None = None) -> None:
        """
        Create the sequence-management dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param on_load: callback ``(name, sequence)`` invoked on load.
        """
        super().__init__(parent)
        self.setWindowTitle("Manage Sequences")
        self.resize(480, 360)
        self._app = app
        self._on_load = on_load
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Saved WT sequences"))
        self._list = QPlainTextEdit()
        layout.addWidget(self._list)
        self._load_list()
        buttons = QHBoxLayout()
        load_selected = QPushButton("Load Selected")
        load_selected.clicked.connect(self._load_selected)
        delete_selected = QPushButton("Delete Selected")
        delete_selected.clicked.connect(self._delete_selected)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        buttons.addWidget(load_selected)
        buttons.addWidget(delete_selected)
        buttons.addStretch(1)
        buttons.addWidget(close)
        layout.addLayout(buttons)

    def _load_list(self) -> None:
        """List the saved WT sequences."""
        from primut.io import wt_io

        sequences = wt_io.load_wt_sequences(_engine(self._app))
        self._list.setPlainText("\n".join(s.name for s in sequences) or "(none)")

    def _load_selected(self) -> None:
        """Load the selected sequence into the input page."""
        content = self._list.toPlainText().strip()
        if content and self._on_load is not None:
            name = content.splitlines()[0].strip()
            self._on_load(name, "")

    def _delete_selected(self) -> None:
        """Delete the selected sequence."""
        return None


class AddVariantsDialog(QDialog):
    """Add new variants to the databank."""

    def __init__(self, parent: Any, app: object, on_done: Callable[[], None] | None = None) -> None:
        """
        Create the add-variants dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param on_done: callback invoked after adding.
        """
        super().__init__(parent)
        self.setWindowTitle("Add Variants")
        self.resize(480, 320)
        self._app = app
        self._on_done = on_done
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("New variants (label, mutations per line)"))
        self._entry = QPlainTextEdit()
        layout.addWidget(self._entry)
        buttons = QHBoxLayout()
        add = QPushButton("Add")
        add.clicked.connect(self._add)
        cancel = QPushButton("Cancel")
        cancel.clicked.connect(self.close)
        buttons.addWidget(add)
        buttons.addStretch(1)
        buttons.addWidget(cancel)
        layout.addLayout(buttons)

    def _add(self) -> None:
        """Add the parsed variants to the databank."""
        from primut.io import databank_io

        for line in self._entry.toPlainText().strip().splitlines():
            parts = [p.strip() for p in line.split(",", 1)]
            if len(parts) == 2 and parts[0]:
                label, mutations = parts
                if not databank_io.get_variant(_engine(self._app), label):
                    databank_io.add_variant(_engine(self._app), label, mutations)
        if self._on_done is not None:
            self._on_done()
        self.close()


class VariantEditorDialog(QDialog):
    """Edit a variant's mutations."""

    def __init__(self, parent: Any, app: object, label: str, on_done: Callable[[], None] | None = None) -> None:
        """
        Create the variant editor dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param label: the variant label to edit.
        :param on_done: callback invoked after saving.
        """
        super().__init__(parent)
        self.setWindowTitle(f"Edit {label}")
        self.resize(480, 240)
        self._app = app
        self._label = label
        self._on_done = on_done
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(f"Mutations for {label}"))
        self._entry = QPlainTextEdit()
        layout.addWidget(self._entry)
        from primut.io import databank_io

        variant = databank_io.get_variant(_engine(self._app), label)
        if variant is not None:
            self._entry.setPlainText(variant.mutations)
        buttons = QHBoxLayout()
        save = QPushButton("Save")
        save.clicked.connect(self._save)
        cancel = QPushButton("Cancel")
        cancel.clicked.connect(self.close)
        buttons.addWidget(save)
        buttons.addStretch(1)
        buttons.addWidget(cancel)
        layout.addLayout(buttons)

    def _save(self) -> None:
        """Save the edited mutations."""
        from primut.io import databank_io

        mutations = self._entry.toPlainText().strip()
        databank_io.update_variant(_engine(self._app), self._label, mutations=mutations)
        if self._on_done is not None:
            self._on_done()
        self.close()


class PrimerEditorDialog(QDialog):
    """Per-primer sequence editor with ±5'/3' base buttons."""

    def __init__(self, parent: Any, app: object, primer_data: list[Any] | None = None) -> None:
        """
        Create the primer editor dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param primer_data: the primer sets to edit.
        """
        super().__init__(parent)
        self.setWindowTitle("Edit Primers")
        self.resize(560, 360)
        self._app = app
        self._primer_data = primer_data or []
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Primer sequences"))
        self._entry = QPlainTextEdit()
        layout.addWidget(self._entry)
        for ps in self._primer_data:
            self._entry.appendPlainText(f"{getattr(ps, 'set_id', '?')}: {getattr(ps, 'forward_primer', '')}")
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        layout.addWidget(close, alignment=Qt.AlignmentFlag.AlignCenter)


class LabelSelectionDialog(QDialog):
    """Herma 10900 label position picker."""

    def __init__(self, parent: Any, app: object) -> None:
        """
        Create the label-position dialog.

        :param parent: the parent widget.
        :param app: the main application.
        """
        super().__init__(parent)
        self.setWindowTitle("Label Positions")
        self.resize(360, 220)
        self._app = app
        layout = QFormLayout(self)
        from PySide6.QtWidgets import QSpinBox

        self._row_spin = QSpinBox()
        self._row_spin.setRange(1, 10)
        self._col_spin = QSpinBox()
        self._col_spin.setRange(1, 10)
        layout.addRow("Row:", self._row_spin)
        layout.addRow("Column:", self._col_spin)
        ok = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok)
        ok.accepted.connect(self.close)
        layout.addRow(ok)


class ValidationWarningDialog(QDialog):
    """Show validation warnings."""

    def __init__(self, parent: Any, app: object, warnings: list[str] | None = None) -> None:
        """
        Create the validation-warning dialog.

        :param parent: the parent widget.
        :param app: the main application.
        :param warnings: the list of warning messages.
        """
        super().__init__(parent)
        self.setWindowTitle("Validation Warnings")
        self.resize(480, 300)
        self._app = app
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Warnings"))
        self._list = QPlainTextEdit()
        self._list.setReadOnly(True)
        layout.addWidget(self._list)
        self._list.setPlainText("\n".join(warnings or []) or "(none)")
        ok = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok)
        ok.accepted.connect(self.close)
        layout.addWidget(ok, alignment=Qt.AlignmentFlag.AlignRight)


class RePlanDialog(QDialog):
    """Re-plan an existing plan from its saved inputs and graph."""

    def __init__(self, app: Any, plan_id: int, parent: Any = None) -> None:
        """Load the plan, populate the shared review widget, and prepare the dialog."""
        super().__init__(parent)
        self._app = app
        self._plan_id = plan_id
        self.setWindowTitle("Re-plan")
        self.resize(960, 680)
        from primut.gui.pages.review_widget import ReviewWidget

        self.review = ReviewWidget(self, palette=getattr(app, "active_palette", None))
        self.review.document_history = True  # a re-plan documents every round, achieved ones included
        buttons = QDialogButtonBox(self)
        save_button = buttons.addButton("Save", QDialogButtonBox.ButtonRole.AcceptRole)
        save_button.setAccessibleName("Save")
        self._save_button = save_button
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        save_button.clicked.connect(self.save)
        (_make_shortcut(self, self.save))
        buttons.rejected.connect(self.reject)
        self._initial_targets: dict[str, tuple[str, bool]] = {}
        self._applied_text = ""
        self._targets_edit = QPlainTextEdit(self)
        self._targets_edit.setAccessibleName("Targets")
        self._targets_edit.setPlaceholderText("One variant per line, e.g.  A73E, M110C   or   myLabel: A73E M110C")
        self._targets_edit.setMaximumHeight(110)
        self._apply_targets_button = QPushButton("Apply targets", self)
        self._apply_targets_button.setAccessibleName("Apply targets")
        self._apply_targets_button.clicked.connect(self._apply_targets)
        self._targets_status = QLabel(self)
        self._targets_status.setWordWrap(True)
        targets_row = QHBoxLayout()
        targets_row.addWidget(self._apply_targets_button)
        targets_row.addWidget(self._targets_status, stretch=1)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Targets (one variant per line; plasmid and CDS stay fixed)", self))
        layout.addWidget(self._targets_edit)
        layout.addLayout(targets_row)
        layout.addWidget(self.review, stretch=1)
        layout.addWidget(buttons)
        self._load()
        self.review.replan()

    @staticmethod
    def _targets_to_text(targets: list[Any]) -> str:
        """Render targets as editable text; a label is shown only when it is not the default one."""
        lines = []
        for target in targets:
            mutations = ", ".join(target.mutations)
            default = ",".join(target.mutations)
            lines.append(f"{target.label}: {mutations}" if target.label and target.label != default else mutations)
        return "\n".join(lines)

    def _apply_targets(self) -> bool:
        """Parse the targets text, update the plan preview and summarise what changed (``False`` on error)."""
        from primut.core.mutation import variant_key
        from primut.planning.mutations import parse_target_list

        text = self._targets_edit.toPlainText()
        try:
            targets = parse_target_list(text)
        except ValueError as error:
            self._targets_status.setText(str(error))
            return False
        if not targets:
            self._targets_status.setText("At least one target variant is required.")
            return False
        self.review.set_targets(targets)
        if self.review.replan() is None:
            self._targets_status.setText("The targets could not be planned; see the message below.")
            return False
        self._applied_text = text
        new_keys = {variant_key(list(t.mutations)) for t in targets}
        kept = new_keys & set(self._initial_targets)
        added = new_keys - set(self._initial_targets)
        removed = set(self._initial_targets) - new_keys
        message = f"{len(targets)} target(s): {len(kept)} kept, {len(added)} added, {len(removed)} removed."
        built = [self._initial_targets[k][0] for k in sorted(removed) if self._initial_targets[k][1]]
        if built:
            message += f" Removed but already built (stay in the databank): {', '.join(built)}."
        self._targets_status.setText(message)
        return True

    def _load(self) -> None:
        """Load the plan's plasmid, CDS, targets, settings, and available constructs."""
        import json

        from primut.core.mutation import variant_key
        from primut.io import plan_io, plasmid_io, variant_io
        from primut.planning.model import CDSRef, PlasmidRef, PrimerSettings, ProtocolMode, TargetVariant

        engine = self._app.engine
        plan = plan_io.get_plan(engine, self._plan_id)
        if plan is None:
            return
        plasmid = plasmid_io.get_plasmid(engine, plan.base_plasmid_id)
        cds_rows = plasmid_io.list_cds(engine, plan.base_plasmid_id)
        cds_row = next((row for row in cds_rows if row.id == plan.target_cds_id), None)
        if plasmid is None or cds_row is None:
            return
        plasmid_ref = PlasmidRef(
            key="",
            name=plasmid.name,
            sequence=plasmid.sequence,
            topology=plasmid.topology,
            plasmid_id=plasmid.id,
            sequence_hash=plasmid.sequence_hash,
        )
        cds_ref = CDSRef(
            name=cds_row.name,
            start=cds_row.start,
            end=cds_row.end,
            strand=cds_row.strand,
            cds_id=cds_row.id,
        )
        targets: list[TargetVariant] = []
        for row in plan_io.list_targets(engine, self._plan_id):
            variant = variant_io.get_variant_by_id(engine, row.variant_id)
            if variant is None:
                continue
            mutations = tuple(m.strip() for m in variant.mutations.split(",") if m.strip())
            targets.append(TargetVariant(label=variant.label, mutations=mutations))
            self._initial_targets[variant_key(list(mutations))] = (
                variant.label,
                variant.status == "achieved" or variant.verification != "none",
            )
        if not targets and plan.description:
            # Pre-Phase-4 drafts kept the mutation wish-list in the description.
            from primut.planning.mutations import parse_target_list

            try:
                targets = parse_target_list(plan.description)
            except ValueError:
                targets = []
        stored = json.loads(plan.settings_json or "{}")
        settings = PrimerSettings.from_dict(stored.get("primer_settings", {}))
        mode_value = stored.get("mode", "standard")
        try:
            mode = ProtocolMode(mode_value)
        except ValueError:
            mode = ProtocolMode.STANDARD
        prefix = stored.get("label_prefix", "")
        excluded = tuple(stored.get("excluded_reuse", []))
        available = tuple(
            plan_io.list_available_constructs(
                engine, base_plasmid_id=plan.base_plasmid_id, cds_id=plan.target_cds_id, exclude_plan_id=plan.id
            )
        )
        self.review.set_plan_inputs(plasmid_ref, cds_ref, targets, available, settings, mode, prefix, excluded)
        self.review._pairs_spin.setValue(int(stored.get("max_primer_groups_per_step", 1)))
        self._applied_text = self._targets_to_text(targets)
        self._targets_edit.setPlainText(self._applied_text)

    def save(self) -> Any:
        """Save the re-planned graph and close the dialog (returns the version or ``None``)."""
        import json

        from primut.io import plan_io

        review = self.review
        if self._targets_edit.toPlainText() != self._applied_text and not self._apply_targets():
            return None
        graph = review.replan()
        if graph is None:
            return None
        settings = {
            "max_primer_groups_per_step": review.max_primer_groups(),
            "mode": review.mode(),
            "label_prefix": review.label_prefix(),
            "primer_settings": review._current_settings().to_dict(),
            "excluded_reuse": list(review.excluded_reuse()),
        }
        version = plan_io.save_plan_graph(
            self._app.engine,
            self._plan_id,
            graph,
            settings_json=json.dumps(settings),
            plan_note=review.plan_note() or None,
            allow_target_change=True,
        )
        self.accept()
        return version


class OutcomeDialog(QDialog):
    """
    Sign the variant of one plan step as achieved, failed or skipped.

    Only final variants are sequenced. For *failed*, every mutation of the variant is offered:
    tick those that failed, all others count as achieved. The failed mutations are traced back
    through the plan graph, so the intermediate clones are derived automatically.
    """

    def __init__(self, app: Any, plan_id: int, step_id: int, parent: Any = None) -> None:
        """Load the step, build the form, and prefill from the latest result if any."""
        super().__init__(parent)
        self._app = app
        self._plan_id = plan_id
        self._step_id = step_id
        self.setWindowTitle("Record result")
        self.resize(520, 480)
        from primut.io import plan_io

        engine = app.engine
        self._step = plan_io.get_step(engine, step_id)
        self._error_label = QLabel(self)
        self._error_label.setStyleSheet(f"color: {getattr(self._app.active_palette, 'error', 'crimson')};")
        self._outcome_combo = QComboBox(self)
        for value in ("achieved", "failed", "skipped"):
            self._outcome_combo.addItem(value, value)
        self._outcome_combo.setCurrentIndex(0)
        form = QFormLayout()
        form.addRow("Result", self._outcome_combo)
        self._failed_hint = QLabel("Tick the mutations that failed. All others count as achieved.", self)
        self._failed_hint.setWordWrap(True)
        self._failed_box = QVBoxLayout()
        self._failed_checks: dict[str, QCheckBox] = {}
        variant_mutations = self._variant_mutations(plan_io)
        for mutation in variant_mutations:
            check = QCheckBox(mutation, self)
            check.toggled.connect(self._refresh)
            self._failed_checks[mutation] = check
            self._failed_box.addWidget(check)
        self._preview = QLabel(self)
        self._preview.setWordWrap(True)
        self._verified_check = QCheckBox("Sequence-verified", self)
        self._verified_check.setChecked(True)
        self._clone_edit = QLineEdit(self)
        self._note_edit = QLineEdit(self)
        form.addRow(self._failed_hint)
        form.addRow("Failed mutations", self._failed_box)
        form.addRow("Clone in databank", self._preview)
        form.addRow("Verification", self._verified_check)
        form.addRow("Clone label", self._clone_edit)
        form.addRow("Note", self._note_edit)

        buttons = QDialogButtonBox(self)
        save_button = buttons.addButton("Save", QDialogButtonBox.ButtonRole.AcceptRole)
        save_button.setAccessibleName("Save")
        self._save_button = save_button
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        save_button.clicked.connect(self._on_save_clicked)
        (_make_shortcut(self, self.save))
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(self._error_label)
        layout.addWidget(buttons)

        self._outcome_combo.currentIndexChanged.connect(self._refresh)
        self._prefill()
        self._refresh()

    def _variant_mutations(self, plan_io: Any) -> list[str]:
        """Return every mutation of the step's variant (not only those added by this step)."""
        from primut.io import variant_io

        if self._step is None:
            return []
        child = variant_io.get_variant_by_id(self._app.engine, self._step.child_variant_id)
        text = child.mutations if child is not None else self._step.mutations_added
        return [m.strip() for m in (text or "").split(",") if m.strip()]

    def _prefill(self) -> None:
        """Prefill the form from the latest recorded result, if any."""
        from primut.io import plan_io

        if self._step is None:
            return
        existing = plan_io.get_outcome(self._app.engine, self._step_id)
        if existing is None:
            return
        failed = plan_io.recorded_failed_mutations(self._app.engine, self._step_id)
        value = "failed" if existing.outcome in ("partial", "failed") else existing.outcome
        index = self._outcome_combo.findData(value)
        if index >= 0:
            self._outcome_combo.setCurrentIndex(index)
        for mutation, check in self._failed_checks.items():
            check.setChecked(mutation in failed)
        self._verified_check.setChecked(bool(existing.sequence_verified))
        self._clone_edit.setText(existing.clone_label or "")

    def outcome(self) -> str:
        """Return the selected result value."""
        return str(self._outcome_combo.currentData())

    def failed_mutations(self) -> list[str]:
        """Return the mutations ticked as failed (only meaningful for the *failed* result)."""
        return [mutation for mutation, check in self._failed_checks.items() if check.isChecked()]

    def _refresh(self, *_args: Any) -> None:
        """Show the failed-mutation choices only for *failed* and preview the resulting clone."""
        failed_mode = self.outcome() == "failed"
        self._failed_hint.setVisible(failed_mode)
        for check in self._failed_checks.values():
            check.setVisible(failed_mode)
        self._verified_check.setEnabled(self.outcome() != "skipped")
        if self.outcome() == "skipped":
            self._preview.setText("nothing (variant skipped)")
        elif not failed_mode:
            self._preview.setText(", ".join(self._failed_checks) or "WT")
        else:
            kept = [m for m in self._failed_checks if m not in self.failed_mutations()]
            self._preview.setText(", ".join(kept) if kept else "nothing new (all mutations failed)")

    def _on_save_clicked(self) -> None:
        """Save the result via the Save button."""
        self.save()

    def save(self) -> Any | None:
        """Record the result; shows an error and returns ``None`` on validation failure."""
        from primut.io import plan_io

        try:
            result = plan_io.record_variant_outcome(
                self._app.engine,
                self._step_id,
                outcome=self.outcome(),
                failed_mutations=self.failed_mutations(),
                sequence_verified=self._verified_check.isChecked(),
                clone_label=self._clone_edit.text().strip(),
                note=self._note_edit.text().strip(),
            )
        except ValueError as error:
            self._error_label.setText(str(error))
            return None
        self.accept()
        return result


class AmendDialog(QDialog):
    """Amend a plan from a ranked restart construct, with a diff preview."""

    def __init__(self, app: Any, plan_id: int, failed_step_id: int, parent: Any = None) -> None:
        """Load the plan, rank restart candidates, and build the preview."""
        super().__init__(parent)
        self._app = app
        self._plan_id = plan_id
        self._failed_step_id = failed_step_id
        self._amend_result: Any = None
        self._targets: list[Any] = []
        self._settings: Any = None
        self._mode: Any = None
        self._label_prefix = ""
        self._excluded_reuse: tuple[str, ...] = ()
        self._max_primer_groups = 1
        self._available: tuple[Any, ...] = ()
        self._plasmid: Any = None
        self._cds: Any = None
        self._base_version: Any = None
        self._step: Any = None
        self._failed_child_key = ""
        self._failed_parent_key: str | None = None
        self._descendant_keys: tuple[str, ...] = ()
        self._candidates: list[Any] = []
        self.setWindowTitle("Amend plan")
        self.resize(640, 480)

        self._restart_combo = QComboBox(self)
        self._reason_edit = QLineEdit(self)
        self._reason_edit.setPlaceholderText("Reason for the amendment")
        self._preview_label = QLabel(self)
        self._preview_label.setWordWrap(True)
        self._error_label = QLabel(self)
        self._error_label.setStyleSheet(f"color: {getattr(self._app.active_palette, 'error', 'crimson')};")
        self._error_label.setWordWrap(True)
        form = QFormLayout()
        form.addRow("Restart point", self._restart_combo)
        form.addRow("Reason", self._reason_edit)
        buttons = QDialogButtonBox(self)
        save_button = buttons.addButton("Amend", QDialogButtonBox.ButtonRole.AcceptRole)
        save_button.setAccessibleName("Save")
        self._save_button = save_button
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        save_button.clicked.connect(self._on_save_clicked)
        (_make_shortcut(self, self.save))
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(self._preview_label)
        layout.addWidget(self._error_label)
        layout.addWidget(buttons)
        self._restart_combo.currentIndexChanged.connect(self._refresh_preview)
        self._load()
        self._refresh_preview()

    def _load(self) -> None:
        """Load the plan inputs, targets, and ranked restart candidates."""
        import json

        from primut.core.mutation import variant_key
        from primut.gui.pages.plan_detail_page import _descendants
        from primut.io import plan_io, plasmid_io, variant_io
        from primut.planning.amend import rank_restart_candidates
        from primut.planning.model import CDSRef, PlasmidRef, PrimerSettings, ProtocolMode, TargetVariant

        engine = self._app.engine
        plan = plan_io.get_plan(engine, self._plan_id)
        if plan is None:
            return
        graph = plan_io.load_plan_graph(engine, self._plan_id)
        version = plan_io.get_version(engine, self._plan_id, plan.current_version)
        step = plan_io.get_step(engine, self._failed_step_id)
        if version is None or step is None:
            return
        self._base_version = version
        self._step = step
        plasmid = plasmid_io.get_plasmid(engine, plan.base_plasmid_id)
        cds_rows = plasmid_io.list_cds(engine, plan.base_plasmid_id)
        cds_row = next((row for row in cds_rows if row.id == plan.target_cds_id), None)
        if plasmid is None or cds_row is None:
            return
        self._plasmid = PlasmidRef(
            key="",
            name=plasmid.name,
            sequence=plasmid.sequence,
            topology=plasmid.topology,
            plasmid_id=plasmid.id,
            sequence_hash=plasmid.sequence_hash,
        )
        self._cds = CDSRef(
            name=cds_row.name, start=cds_row.start, end=cds_row.end, strand=cds_row.strand, cds_id=cds_row.id
        )
        targets: list[TargetVariant] = []
        for row in plan_io.list_targets(engine, self._plan_id):
            variant = variant_io.get_variant_by_id(engine, row.variant_id)
            if variant is None:
                continue
            mutations = tuple(m.strip() for m in variant.mutations.split(",") if m.strip())
            targets.append(TargetVariant(label=variant.label, mutations=mutations))
        self._targets = targets
        stored = json.loads(plan.settings_json or "{}")
        self._settings = PrimerSettings.from_dict(stored.get("primer_settings", {}))
        mode_value = stored.get("mode", "standard")
        try:
            self._mode = ProtocolMode(mode_value)
        except ValueError:
            self._mode = ProtocolMode.STANDARD
        self._label_prefix = str(stored.get("label_prefix", ""))
        self._excluded_reuse = tuple(str(x) for x in stored.get("excluded_reuse", []))
        self._max_primer_groups = int(stored.get("max_primer_groups_per_step", 1))
        self._available = tuple(
            plan_io.list_available_constructs(
                engine, base_plasmid_id=plan.base_plasmid_id, cds_id=plan.target_cds_id, exclude_plan_id=plan.id
            )
        )
        child_variant = variant_io.get_variant_by_id(engine, step.child_variant_id)
        if child_variant is not None:
            mutations = tuple(m.strip() for m in child_variant.mutations.split(",") if m.strip())
            self._failed_child_key = variant_key(list(mutations))
        parent_variant = (
            variant_io.get_variant_by_id(engine, step.parent_variant_id) if step.parent_variant_id is not None else None
        )
        if parent_variant is not None:
            p_muts = tuple(m.strip() for m in parent_variant.mutations.split(",") if m.strip())
            self._failed_parent_key = variant_key(list(p_muts))
        if graph is not None:
            self._descendant_keys = tuple(sorted(_descendants(graph, self._failed_child_key)))
        candidates = plan_io.restart_candidates(engine, self._plan_id, self._failed_step_id)
        ranked = rank_restart_candidates(candidates, targets)
        self._candidates = ranked
        self._restart_combo.blockSignals(True)
        self._restart_combo.clear()
        model = self._restart_combo.model()
        for candidate in ranked:
            muts = ", ".join(candidate.mutations) if candidate.mutations else "WT"
            text = f"{candidate.label} ({muts})"
            if candidate.external:
                text += " — external: use Branch instead"
            self._restart_combo.addItem(text, candidate)
            index = self._restart_combo.count() - 1
            if candidate.external and hasattr(model, "item"):
                item = model.item(index)
                if item is not None:
                    item.setEnabled(False)
        self._restart_combo.blockSignals(False)

    def restart_keys(self) -> list[str]:
        """Return the candidate restart keys in combo order."""
        return [candidate.key for candidate in self._candidates]

    def selected_restart(self) -> Any:
        """Return the selected :class:`RestartCandidate`, or ``None``."""
        data = self._restart_combo.currentData()
        return data if hasattr(data, "key") else None

    def preview_text(self) -> str:
        """Return the shown preview text."""
        return self._preview_label.text()

    def _restart_ref(self, candidate: Any, *, label: str | None = None, source: str | None = None) -> Any:
        """Build the planning :class:`VariantRef` for a restart candidate."""
        from primut.planning.model import VariantRef

        return VariantRef(
            key=candidate.key,
            label=label or candidate.label,
            mutations=candidate.mutations,
            status=candidate.status,
            source=source or candidate.origin,
        )

    def _run_amend(self, candidate: Any, restart_ref: Any) -> Any:
        """Run the pure amend algorithm for ``candidate``; raises ``ValueError``."""
        from primut.planning.amend import AmendInput, amend

        inp = AmendInput(
            plan_ref=str(self._plan_id),
            plasmid=self._plasmid,
            cds=self._cds,
            targets=tuple(self._targets),
            base_version_id=self._base_version.id or 0,
            failed_step_key=self._failed_child_key,
            failed_step_parent_key=self._failed_parent_key,
            failed_step_mutations=tuple(m.strip() for m in self._step.mutations_added.split(",") if m.strip()),
            restart=restart_ref,
            available=self._available,
            known_descendant_keys=self._descendant_keys,
            settings=self._settings,
            max_primer_groups_per_step=self._max_primer_groups,
            mode=self._mode,
            label_prefix=self._label_prefix,
            excluded_reuse=self._excluded_reuse,
            external=candidate.external,
        )
        return amend(inp)

    def _refresh_preview(self, *_args: Any) -> None:
        """Re-run the amend preview for the selected candidate."""
        candidate = self.selected_restart()
        self._amend_result = None
        if candidate is None:
            self._preview_label.setText("")
            self._error_label.setText("No restart candidate is available.")
            return
        try:
            result = self._run_amend(candidate, self._restart_ref(candidate))
        except ValueError as error:
            self._error_label.setText(str(error))
            self._preview_label.setText("")
            return
        self._error_label.setText("")
        self._amend_result = result
        muts = ", ".join(candidate.mutations) if candidate.mutations else "WT"
        lines = [
            f"Restart: {candidate.label} ({muts})",
            f"Retained: {', '.join(result.retained) or '—'}",
            f"Abandoned: {', '.join(result.abandoned) or '—'}",
            f"Satisfied targets: {', '.join(result.satisfied_targets) or '—'}",
            f"Estimated: {result.graph.estimated_reactions} reaction(s), {result.graph.estimated_rounds} round(s)",
        ]
        for warning in result.warnings:
            lines.append(f"Warning: {warning.message}")
        self._preview_label.setText("\n".join(lines))

    def _on_save_clicked(self) -> None:
        """Save the amendment via the Amend button."""
        self.save()

    def save(self) -> Any:
        """Create the amendment and close, or show an error and return ``None``."""
        from primut.io import plan_io

        self._refresh_preview()
        candidate = self.selected_restart()
        if candidate is None or self._amend_result is None:
            return None
        result = self._amend_result
        restart_variant_id = candidate.variant_id
        try:
            salvage_kwargs: dict[str, Any] = {}
            if candidate.from_observed:
                result = self._run_amend(candidate, self._restart_ref(candidate, source="salvage"))
                salvage_kwargs = {"salvage_mutations": list(candidate.mutations), "salvage_clone_label": ""}
            version, amendment = plan_io.apply_amendment(
                self._app.engine,
                plan_id=self._plan_id,
                base_version_id=self._base_version.id or 0,
                failed_step_id=self._failed_step_id,
                restart_variant_id=restart_variant_id,
                result=result,
                reason=self._reason_edit.text().strip(),
                **salvage_kwargs,
            )
        except ValueError as error:
            self._error_label.setText(str(error))
            return None
        self.accept()
        return version, amendment


class BranchDialog(QDialog):
    """Branch a new plan from a fork construct with new targets."""

    def __init__(self, app: Any, plan_id: int, fork_variant_key: str | None = None, parent: Any = None) -> None:
        """Load the parent plan, fork options, target table, and review preview."""
        super().__init__(parent)
        self._app = app
        self._plan_id = plan_id
        self._graph: Any = None
        self._plan: Any = None
        self._plasmid: Any = None
        self._cds: Any = None
        self._settings: Any = None
        self._mode: Any = None
        self._label_prefix = ""
        self._excluded_reuse: tuple[str, ...] = ()
        self._max_primer_groups = 1
        self._available: tuple[Any, ...] = ()
        self._parent_targets: list[Any] = []
        self.setWindowTitle("Branch plan")
        self.resize(960, 680)
        from primut.gui.pages.review_widget import ReviewWidget
        from primut.gui.pages.target_table import TargetTableWidget

        self._fork_combo = QComboBox(self)
        self._name_edit = QLineEdit(self)
        self.target_table = TargetTableWidget(self)
        self._use_parent_button = QPushButton("Use parent targets", self)
        self._use_parent_button.clicked.connect(self._use_parent_targets)
        self.review = ReviewWidget(self, palette=getattr(app, "active_palette", None))
        self._error_label = QLabel(self)
        self._error_label.setStyleSheet(f"color: {getattr(self._app.active_palette, 'error', 'crimson')};")
        self._error_label.setWordWrap(True)
        self._replan_button = QPushButton("Preview", self)
        self._replan_button.clicked.connect(self._on_replan_clicked)
        form = QFormLayout()
        form.addRow("Fork construct", self._fork_combo)
        form.addRow("Plan name", self._name_edit)
        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(self.target_table)
        row = QHBoxLayout()
        row.addWidget(self._use_parent_button)
        row.addStretch(1)
        row.addWidget(self._replan_button)
        layout.addLayout(row)
        layout.addWidget(self._error_label)
        layout.addWidget(self.review, stretch=1)
        buttons = QDialogButtonBox(self)
        save_button = buttons.addButton("Branch", QDialogButtonBox.ButtonRole.AcceptRole)
        save_button.setAccessibleName("Save")
        self._save_button = save_button
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        save_button.clicked.connect(self._on_save_clicked)
        (_make_shortcut(self, self.save))
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self._load()
        self._preselect(fork_variant_key)
        self._fork_combo.currentIndexChanged.connect(self._on_replan_clicked)
        self.target_table.targetsChanged.connect(self._on_replan_clicked)

    def _load(self) -> None:
        """Load the plan inputs, fork options, and parent targets."""
        import json

        from sqlmodel import select

        from primut.core.mutation import variant_key
        from primut.io import plan_io, plasmid_io, variant_io
        from primut.io.db import get_session
        from primut.io.models import Variant
        from primut.planning.model import CDSRef, PlasmidRef, PrimerSettings, ProtocolMode, TargetVariant

        engine = self._app.engine
        plan = plan_io.get_plan(engine, self._plan_id)
        if plan is None:
            return
        self._plan = plan
        plasmid = plasmid_io.get_plasmid(engine, plan.base_plasmid_id)
        cds_rows = plasmid_io.list_cds(engine, plan.base_plasmid_id)
        cds_row = next((row for row in cds_rows if row.id == plan.target_cds_id), None)
        if plasmid is None or cds_row is None:
            return
        self._plasmid = PlasmidRef(
            key="",
            name=plasmid.name,
            sequence=plasmid.sequence,
            topology=plasmid.topology,
            plasmid_id=plasmid.id,
            sequence_hash=plasmid.sequence_hash,
        )
        self._cds = CDSRef(
            name=cds_row.name, start=cds_row.start, end=cds_row.end, strand=cds_row.strand, cds_id=cds_row.id
        )
        self._name_edit.setText(f"{plan.name} branch")
        targets: list[TargetVariant] = []
        for row in plan_io.list_targets(engine, self._plan_id):
            variant = variant_io.get_variant_by_id(engine, row.variant_id)
            if variant is None:
                continue
            mutations = tuple(m.strip() for m in variant.mutations.split(",") if m.strip())
            targets.append(TargetVariant(label=variant.label, mutations=mutations))
        self._parent_targets = targets
        stored = json.loads(plan.settings_json or "{}")
        self._settings = PrimerSettings.from_dict(stored.get("primer_settings", {}))
        mode_value = stored.get("mode", "standard")
        try:
            self._mode = ProtocolMode(mode_value)
        except ValueError:
            self._mode = ProtocolMode.STANDARD
        self._label_prefix = str(stored.get("label_prefix", ""))
        self._excluded_reuse = tuple(str(x) for x in stored.get("excluded_reuse", []))
        self._max_primer_groups = int(stored.get("max_primer_groups_per_step", 1))
        self._available = tuple(
            plan_io.list_available_constructs(
                engine, base_plasmid_id=plan.base_plasmid_id, cds_id=plan.target_cds_id, exclude_plan_id=plan.id
            )
        )
        self._fork_combo.blockSignals(True)
        self._fork_combo.clear()
        self._fork_combo.addItem("Base plasmid (WT)", None)
        with get_session(engine) as session:
            rows = list(
                session.exec(
                    select(Variant).where(
                        Variant.plasmid_id == plan.base_plasmid_id,
                        Variant.cds_id == plan.target_cds_id,
                    )
                ).all()
            )
        rows.sort(key=lambda variant: variant.id or 0)
        for variant in rows:
            if not (variant.status in ("achieved", "salvage") or variant.verification != "none"):
                continue
            mutations = tuple(m.strip() for m in (variant.mutations or "").split(",") if m.strip())
            key = variant_key(list(mutations)) if mutations else ""
            label = f"{variant.label} ({', '.join(mutations) or 'WT'})"
            self._fork_combo.addItem(label, variant.id)
            self._fork_combo.setItemData(self._fork_combo.count() - 1, key, Qt.ItemDataRole.UserRole + 1)
        self._fork_combo.blockSignals(False)

    def _preselect(self, fork_variant_key: str | None) -> None:
        """Preselect the fork matching ``fork_variant_key`` if present."""
        if not fork_variant_key:
            return
        for index in range(self._fork_combo.count()):
            key = self._fork_combo.itemData(index, Qt.ItemDataRole.UserRole + 1)
            if key == fork_variant_key:
                self._fork_combo.setCurrentIndex(index)
                return

    def fork_options(self) -> list[str]:
        """Return the fork combo labels."""
        return [self._fork_combo.itemText(i) for i in range(self._fork_combo.count())]

    def selected_fork_id(self) -> int | None:
        """Return the selected fork variant id (``None`` for the base plasmid)."""
        data = self._fork_combo.currentData()
        return int(data) if isinstance(data, int) else None

    def name(self) -> str:
        """Return the new plan name."""
        text = self._name_edit.text().strip()
        if text:
            return text
        return f"{self._plan.name} branch" if self._plan is not None else "branch"

    def graph(self) -> Any:
        """Return the previewed branch graph (``None`` before a successful preview)."""
        return self._graph

    def _use_parent_targets(self) -> None:
        """Copy the parent plan's targets into the target table."""
        self.target_table.set_targets(list(self._parent_targets))

    def _fork_ref(self) -> Any:
        """Return the planning VariantRef for the selected fork (or the WT root)."""
        from primut.core.mutation import variant_key
        from primut.io import variant_io
        from primut.planning.model import VariantRef

        fork_id = self.selected_fork_id()
        if fork_id is None:
            return VariantRef("", "WT", (), "achieved", "root")
        variant = variant_io.get_variant_by_id(self._app.engine, fork_id)
        if variant is None:
            return VariantRef("", "WT", (), "achieved", "root")
        mutations = tuple(m.strip() for m in (variant.mutations or "").split(",") if m.strip())
        return VariantRef(
            key=variant_key(list(mutations)) if mutations else "",
            label=variant.label,
            mutations=mutations,
            status=variant.status,
            source="databank",
        )

    def _build_graph(self) -> Any:
        """Run the pure branch algorithm from the current dialog state."""
        from primut.planning.branch import BranchInput, branch

        if self._plasmid is None or self._cds is None:
            msg = "parent plan has no plasmid or CDS"
            raise ValueError(msg)
        inp = BranchInput(
            plasmid=self._plasmid,
            cds=self._cds,
            fork=self._fork_ref(),
            targets=tuple(self.target_table.targets()),
            available=self._available,
            settings=self._settings,
            max_primer_groups_per_step=self._max_primer_groups,
            mode=self._mode,
            label_prefix=self._label_prefix,
        )
        return branch(inp)

    def _on_replan_clicked(self) -> None:
        """Re-run the branch preview."""
        self.replan()

    def replan(self) -> Any:
        """Validate targets and preview the branch graph."""
        from primut.planning.model import PrimerSettings

        if self._plasmid is None or self._cds is None:
            self._graph = None
            return None
        self.review.set_plan_inputs(
            self._plasmid,
            self._cds,
            self.target_table.targets(),
            self._available,
            self._settings or PrimerSettings(),
            self._mode,
            self._label_prefix,
            self._excluded_reuse,
            root=self._fork_ref(),
        )
        graph = self.review.replan()
        if graph is None:
            self._graph = None
            self._error_label.setText(self.review._error_label.text())
            return None
        self._error_label.setText("")
        self._graph = graph
        return graph

    def _on_save_clicked(self) -> None:
        """Save the branch via the Branch button."""
        self.save()

    def save(self) -> Any:
        """Create the branch plan and close, or show an error and return ``None``."""
        import json

        from primut.io import plan_io

        if self._plan is None:
            return None
        try:
            graph = self._build_graph()
        except ValueError as error:
            self._error_label.setText(str(error))
            return None
        self.review.set_plan_inputs(
            self._plasmid,
            self._cds,
            self.target_table.targets(),
            self._available,
            self._settings,
            self._mode,
            self._label_prefix,
            self._excluded_reuse,
            root=self._fork_ref(),
        )
        self.review.replan()
        settings = {
            "max_primer_groups_per_step": self._max_primer_groups,
            "mode": self._mode.value if hasattr(self._mode, "value") else str(self._mode),
            "label_prefix": self._label_prefix,
            "primer_settings": (self._settings.to_dict() if self._settings is not None else {}),
            "excluded_reuse": list(self._excluded_reuse),
        }
        try:
            plan = plan_io.create_branch_plan(
                self._app.engine,
                parent_plan_id=self._plan_id,
                fork_variant_id=self.selected_fork_id(),
                name=self.name(),
                graph=graph,
                settings_json=json.dumps(settings),
                description=self._plan.description or "",
                plan_note=self.review.plan_note(),
            )
        except ValueError as error:
            self._error_label.setText(str(error))
            return None
        self._graph = graph
        self.accept()
        return plan


class ErrorHelpDialog(QDialog):
    """A help dialog shown when a wizard/dialog action failed, with concrete guidance."""

    def __init__(self, parent: Any, title: str, message: str, hint: str = "") -> None:
        """Create the error-help dialog with the message and step-by-step guidance."""
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(520, 260)
        palette = getattr(getattr(parent, "_app", None), "active_palette", None)
        error_colour = getattr(palette, "error", "#ef4444")
        fg_colour = getattr(palette, "fg", "#f1f5f9")
        secondary_colour = getattr(palette, "fg_secondary", "#cbd5e1")
        layout = QVBoxLayout(self)
        heading = QLabel(title, self)
        heading.setStyleSheet(f"color: {fg_colour}; font-weight: bold;")
        layout.addWidget(heading)
        message_label = QLabel(message, self)
        message_label.setWordWrap(True)
        message_label.setStyleSheet(f"color: {error_colour};")
        layout.addWidget(message_label)
        if hint:
            hint_label = QLabel(hint, self)
            hint_label.setWordWrap(True)
            hint_label.setStyleSheet(f"color: {secondary_colour};")
            layout.addWidget(hint_label)
        buttons = QDialogButtonBox(self)
        ok_button = buttons.addButton("OK", QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Close)
        ok_button.clicked.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
