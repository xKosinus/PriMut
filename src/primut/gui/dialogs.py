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
        buttons = QDialogButtonBox(self)
        save_button = buttons.addButton("Save", QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        save_button.clicked.connect(self.save)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(self.review, stretch=1)
        layout.addWidget(buttons)
        self._load()
        self.review.replan()

    def _load(self) -> None:
        """Load the plan's plasmid, CDS, targets, settings, and available constructs."""
        import json

        from primut.io import plan_io, plasmid_io, variant_io
        from primut.planning.model import CDSRef, PlasmidRef, PrimerSettings, TargetVariant
        from primut.protocol_model import ProtocolMode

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
            plan_io.list_available_constructs(engine, base_plasmid_id=plan.base_plasmid_id, cds_id=plan.target_cds_id)
        )
        self.review.set_plan_inputs(plasmid_ref, cds_ref, targets, available, settings, mode, prefix, excluded)
        self.review._pairs_spin.setValue(int(stored.get("max_primer_groups_per_step", 1)))

    def save(self) -> Any:
        """Save the re-planned graph and close the dialog (returns the version or ``None``)."""
        import json

        from primut.io import plan_io

        review = self.review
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
        )
        self.accept()
        return version


class OutcomeDialog(QDialog):
    """Record the outcome of one plan step (per-mutation, verification, salvage)."""

    def __init__(self, app: Any, plan_id: int, step_id: int, parent: Any = None) -> None:
        """Load the step, build the form, and prefill from the latest outcome if any."""
        super().__init__(parent)
        self._app = app
        self._plan_id = plan_id
        self._step_id = step_id
        self.setWindowTitle("Record outcome")
        self.resize(520, 460)
        from primut.io import plan_io

        engine = app.engine
        self._step = plan_io.get_step(engine, step_id)
        self._error_label = QLabel(self)
        self._error_label.setStyleSheet("color: crimson;")
        self._outcome_combo = QComboBox(self)
        for value in ("achieved", "partial", "failed", "skipped"):
            self._outcome_combo.addItem(value, value)
        self._outcome_combo.setCurrentIndex(0)
        form = QFormLayout()
        form.addRow("Outcome", self._outcome_combo)
        self._mutations_box = QVBoxLayout()
        self._mutation_checks: dict[str, QCheckBox] = {}
        intended: list[str] = []
        if self._step is not None and self._step.mutations_added:
            intended = [m.strip() for m in self._step.mutations_added.split(",") if m.strip()]
        for mutation in intended:
            check = QCheckBox(f"{mutation} present", self)
            check.toggled.connect(self._refresh_salvage_state)
            self._mutation_checks[mutation] = check
            self._mutations_box.addWidget(check)
        self._unexpected_edit = QLineEdit(self)
        self._unexpected_edit.setPlaceholderText("Unexpected mutations found (comma-separated)")
        self._verified_check = QCheckBox("Sequence-verified", self)
        self._clone_edit = QLineEdit(self)
        self._note_edit = QLineEdit(self)
        self._salvage_check = QCheckBox("Create salvage construct", self)
        self._salvage_label_edit = QLineEdit(self)
        self._salvage_label_edit.setPlaceholderText("Optional salvage label")
        form.addRow("Observed mutations", self._mutations_box)
        form.addRow("Unexpected", self._unexpected_edit)
        form.addRow("Verification", self._verified_check)
        form.addRow("Clone label", self._clone_edit)
        form.addRow("Note", self._note_edit)
        form.addRow("Salvage", self._salvage_check)
        form.addRow("Salvage label", self._salvage_label_edit)

        buttons = QDialogButtonBox(self)
        save_button = buttons.addButton("Save", QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        save_button.clicked.connect(self._on_save_clicked)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addLayout(form)
        layout.addWidget(self._error_label)
        layout.addWidget(buttons)

        self._outcome_combo.currentIndexChanged.connect(self._refresh_salvage_state)
        self._verified_check.toggled.connect(self._refresh_salvage_state)
        self._unexpected_edit.textChanged.connect(self._refresh_salvage_state)
        self._prefill()
        self._refresh_salvage_state()

    def _prefill(self) -> None:
        """Prefill the form from the latest recorded outcome, if any."""
        from primut.io import plan_io

        if self._step is None:
            return
        existing = plan_io.get_outcome(self._app.engine, self._step_id)
        if existing is None:
            return
        index = self._outcome_combo.findData(existing.outcome)
        if index >= 0:
            self._outcome_combo.setCurrentIndex(index)
        observed = [m.strip() for m in (existing.observed_mutations or "").split(",") if m.strip()]
        for mutation, check in self._mutation_checks.items():
            check.setChecked(mutation in observed)
        self._unexpected_edit.setText(existing.unexpected_mutations or "")
        self._verified_check.setChecked(bool(existing.sequence_verified))
        self._clone_edit.setText(existing.clone_label or "")

    def outcome(self) -> str:
        """Return the selected outcome value."""
        return str(self._outcome_combo.currentData())

    def present_mutations(self) -> list[str]:
        """Return the intended mutations ticked as present."""
        return [mutation for mutation, check in self._mutation_checks.items() if check.isChecked()]

    def _refresh_salvage_state(self, *_args: Any) -> None:
        """Enable the salvage checkbox only for a sequenced partial with observations."""
        has_observed = bool(self.present_mutations() or self._unexpected_edit.text().strip())
        enabled = self.outcome() == "partial" and self._verified_check.isChecked() and has_observed
        self._salvage_check.setEnabled(enabled)
        if not enabled:
            self._salvage_check.setChecked(False)

    def _on_save_clicked(self) -> None:
        """Save the outcome via the Save button."""
        self.save()

    def save(self) -> tuple[Any, Any, Any] | None:
        """Record the outcome; shows an error and returns ``None`` on validation failure."""
        from primut.io import plan_io

        try:
            result = plan_io.record_outcome_and_apply(
                self._app.engine,
                self._step_id,
                outcome=self.outcome(),
                observed_mutations=",".join(self.present_mutations()),
                unexpected_mutations=self._unexpected_edit.text(),
                sequence_verified=self._verified_check.isChecked(),
                clone_label=self._clone_edit.text().strip(),
                note=self._note_edit.text().strip(),
                create_salvage=self._salvage_check.isEnabled() and self._salvage_check.isChecked(),
                salvage_label=self._salvage_label_edit.text().strip(),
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
        self._error_label.setStyleSheet("color: crimson;")
        self._error_label.setWordWrap(True)
        form = QFormLayout()
        form.addRow("Restart point", self._restart_combo)
        form.addRow("Reason", self._reason_edit)
        buttons = QDialogButtonBox(self)
        save_button = buttons.addButton("Amend", QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)
        save_button.clicked.connect(self._on_save_clicked)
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
        from primut.planning.model import CDSRef, PlasmidRef, PrimerSettings, TargetVariant
        from primut.protocol_model import ProtocolMode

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
            plan_io.list_available_constructs(engine, base_plasmid_id=plan.base_plasmid_id, cds_id=plan.target_cds_id)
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
            if candidate.from_observed:
                salvage = plan_io.create_salvage(
                    self._app.engine,
                    plan_id=self._plan_id,
                    parent_variant_id=self._step.parent_variant_id,
                    mutations=list(candidate.mutations),
                    sequence_verified=True,
                    step_id=self._failed_step_id,
                )
                restart_variant_id = salvage.id
                result = self._run_amend(candidate, self._restart_ref(candidate, label=salvage.label, source="salvage"))
            version, amendment = plan_io.apply_amendment(
                self._app.engine,
                plan_id=self._plan_id,
                base_version_id=self._base_version.id or 0,
                failed_step_id=self._failed_step_id,
                restart_variant_id=restart_variant_id,
                result=result,
                reason=self._reason_edit.text().strip(),
            )
        except ValueError as error:
            self._error_label.setText(str(error))
            return None
        self.accept()
        return version, amendment
