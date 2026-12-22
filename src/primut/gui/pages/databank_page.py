"""Variant Databank page: browse, search, edit, and manage saved variants (Qt)."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from primut.core.mutation import variant_key
from primut.gui.widgets import ScrollableFrame, StatusBadge

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class VariantRow(QFrame):
    """A clickable databank row that emits ``clicked(label)`` on a left click."""

    clicked = Signal(str)
    """Emitted with the variant label when the row is clicked."""

    def __init__(self, label: str, parent: QWidget | None = None) -> None:
        """Create the row for ``label``."""
        super().__init__(parent)
        self._label = label
        self.setCursor(Qt.CursorShape.PointingHandCursor)

    def mousePressEvent(self, event: object) -> None:
        """Emit ``clicked`` on a left click."""
        if event.button() == Qt.MouseButton.LeftButton:  # type: ignore[attr-defined]
            self.clicked.emit(self._label)
            event.accept()  # type: ignore[attr-defined]
            return
        super().mousePressEvent(event)  # type: ignore[arg-type]


class DatabankPage(ScrollableFrame):
    """List, search, filter, and manage the variant databank."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the databank page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._rows: list[VariantRow] = []
        self._selection: dict[str, bool] = {}
        self._detail_variant_id: int | None = None
        self._detail_plan_id: int | None = None
        self._detail_failed_step_id: int | None = None
        self._build()
        self._refresh()

    def _build(self) -> None:
        """Build the databank widgets."""
        layout = self.layout()
        palette = self._app.active_palette

        heading = QLabel("Variant Databank")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        # Search row
        search = QWidget()
        search_layout = QHBoxLayout(search)
        search_layout.setContentsMargins(0, 0, 0, 0)
        self._search_edit = QLineEdit()
        self._search_edit.setPlaceholderText("Search label…")
        self._search_edit.returnPressed.connect(self._refresh)
        search_button = QPushButton("Search")
        search_button.clicked.connect(self._refresh)
        self._count_combo = QComboBox()
        self._count_combo.addItems(["all", "1", "2", "3+"])
        self._count_combo.currentIndexChanged.connect(self._refresh)
        search_layout.addWidget(self._search_edit, 1)
        search_layout.addWidget(search_button)
        search_layout.addWidget(self._count_combo)
        self._search_widget = search
        layout.addWidget(search)

        # Actions
        actions = QWidget()
        actions_layout = QHBoxLayout(actions)
        actions_layout.setContentsMargins(0, 0, 0, 0)
        for text, command in [
            ("Select All", self._select_all),
            ("Deselect All", self._deselect_all),
            ("Delete Selection", self._delete_selection),
            ("Undo Delete", self._undo_delete),
            ("Print Labels", self._print_labels),
            ("Add Variants", self._add_variants),
            ("Edit Variants", self._edit_variants),
            ("Add Note", self._add_note),
        ]:
            button = QPushButton(text)
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            button.clicked.connect(command)
            if text == "Add Note":
                self._add_note_button = button
            actions_layout.addWidget(button)
        actions_layout.addStretch(1)
        self._actions_widget = actions
        layout.addWidget(actions)

        # Variant detail panel (shown when a row is clicked).
        self._detail_frame = QFrame()
        detail_layout = QVBoxLayout(self._detail_frame)
        detail_layout.setContentsMargins(8, 8, 8, 8)
        self._detail_label = QLabel()
        self._detail_label.setWordWrap(True)
        self._detail_label.setStyleSheet(f"color: {palette.fg};")
        self._detail_notes_label = QLabel()
        self._detail_notes_label.setWordWrap(True)
        self._detail_notes_label.setStyleSheet(f"color: {palette.fg_secondary};")
        self._detail_plans_label = QLabel()
        self._detail_plans_label.setWordWrap(True)
        self._detail_plans_label.setStyleSheet(f"color: {palette.fg_secondary};")
        detail_layout.addWidget(self._detail_label)
        detail_layout.addWidget(self._detail_notes_label)
        detail_layout.addWidget(self._detail_plans_label)
        detail_buttons = QHBoxLayout()
        self._detail_note_button = QPushButton("Add note")
        self._detail_note_button.clicked.connect(self._on_detail_add_note)
        self._detail_edit_button = QPushButton("Edit…")
        self._detail_edit_button.clicked.connect(self._on_detail_edit)
        self._detail_fork_button = QPushButton("Fork plan…")
        self._detail_fork_button.clicked.connect(self._on_detail_fork)
        self._detail_amend_button = QPushButton("Amend plan…")
        self._detail_amend_button.clicked.connect(self._on_detail_amend)
        for button in (
            self._detail_note_button,
            self._detail_edit_button,
            self._detail_fork_button,
            self._detail_amend_button,
        ):
            detail_buttons.addWidget(button)
        detail_buttons.addStretch(1)
        detail_layout.addLayout(detail_buttons)
        self._detail_frame.setVisible(False)
        layout.addWidget(self._detail_frame)

        # Variant list container
        self._list_frame = QFrame()
        self._list_layout = QVBoxLayout(self._list_frame)
        self._list_layout.setContentsMargins(0, 0, 0, 0)
        self._list_layout.setSpacing(2)
        layout.addWidget(self._list_frame)

    def _refresh(self) -> None:
        """Re-query the databank and rebuild the list."""
        for row in self._rows:
            row.setParent(None)
        self._rows = []
        self._selection = {}
        query = self._search_edit.text().strip()
        from primut.io import databank_io

        variants = databank_io.search_variants(self._app.engine, query)
        from primut.core.mutation import variant_key

        for variant in variants:
            row = VariantRow(variant.label)
            key = (
                variant_key([m.strip() for m in (variant.mutations or "").split(",") if m.strip()])
                if variant.mutations
                else ""
            )
            row.clicked.connect(lambda _label, k=key: self._show_variant_detail(k))
            row_layout = QHBoxLayout(row)
            row_layout.setContentsMargins(4, 2, 4, 2)
            check = QCheckBox()
            check.toggled.connect(lambda _c, v=variant.label: self._toggle(v, _c))
            label_widget = QLabel(variant.label)
            label_widget.setStyleSheet(f"color: {self._app.active_palette.fg};")
            mut_label = QLabel(variant.mutations or "(none)")
            mut_label.setStyleSheet(f"color: {self._app.active_palette.fg_secondary};")
            badge = StatusBadge(self._app.active_palette)
            if self._app.is_variant_repair(variant.label):
                badge.set_kind("repair")
            elif self._app.is_variant_modified(variant.label):
                badge.set_kind("modified")
            row_layout.addWidget(check)
            from primut.io import note_io

            variant_notes = note_io.list_notes(self._app.engine, "variant", str(variant.id)) if variant.id else []
            notes_text = variant_notes[0].body if variant_notes else ""
            notes_label = QLabel(f"Notes: {notes_text}" if notes_text else "Notes: —")
            notes_label.setStyleSheet(f"color: {self._app.active_palette.fg_secondary};")
            row_layout.addWidget(label_widget, 1)
            row_layout.addWidget(mut_label)
            row_layout.addWidget(notes_label)
            row_layout.addWidget(badge)
            self._list_layout.addWidget(row)
            self._rows.append(row)
        self.update()

    def _show_variant_detail(self, mutation_key: str) -> None:
        """Show the detail panel for the variant with ``mutation_key`` and enable its actions."""
        from primut.io import note_io, plan_io, plasmid_io, variant_io

        engine = self._app.engine
        variants = variant_io.search_variants(engine)
        variant = next(
            (
                v
                for v in variants
                if variant_key([m.strip() for m in (v.mutations or "").split(",") if m.strip()]) == mutation_key
            ),
            None,
        )
        if variant is None:
            return
        self._detail_variant_id = variant.id
        plasmid = plasmid_io.get_plasmid(engine, variant.plasmid_id) if variant.plasmid_id else None
        cds_rows = plasmid_io.list_cds(engine, variant.plasmid_id) if variant.plasmid_id else []
        cds = next((row for row in cds_rows if row.id == variant.cds_id), None)
        info_lines = [
            f"{variant.label} · {variant.mutations or '(none)'}",
            f"Status: {variant.status} · Verification: {variant.verification} · Origin: {variant.origin}",
        ]
        if plasmid is not None:
            info_lines.append(f"Plasmid: {plasmid.name}")
        if cds is not None:
            info_lines.append(f"CDS: {cds.name} ({cds.start}..{cds.end})")
        if variant.dna:
            info_lines.append(f"DNA: {len(variant.dna)} bp")
        self._detail_label.setText("\n".join(info_lines))
        notes = note_io.list_notes(engine, "variant", str(variant.id)) if variant.id else []
        self._detail_notes_label.setText(
            "Notes:\n" + "\n".join(f"• {n.body}" for n in notes) if notes else "Notes: none"
        )
        plan_id, failed_step_id = self._find_referencing_plan(variant.id)
        self._detail_plan_id = plan_id
        self._detail_failed_step_id = failed_step_id
        if plan_id is None:
            self._detail_plans_label.setText("No plans reference this variant yet.")
        else:
            plan = plan_io.get_plan(engine, plan_id)
            self._detail_plans_label.setText(f"Referenced in plan: {plan.name if plan else plan_id}")
        self._detail_fork_button.setEnabled(plan_id is not None)
        self._detail_amend_button.setEnabled(failed_step_id is not None)
        self._detail_note_button.setEnabled(variant.id is not None)
        self._detail_edit_button.setEnabled(variant.id is not None)
        self._detail_frame.setVisible(True)

    def _find_referencing_plan(self, variant_id: int | None) -> tuple[int | None, int | None]:
        """Return ``(plan_id, failed_step_id)`` for a plan referencing ``variant_id``."""
        if variant_id is None:
            return None, None
        from primut.io import plan_io

        engine = self._app.engine
        for plan in plan_io.list_plans(engine):
            if plan.id is None:
                continue
            version = plan_io.get_version(engine, plan.id, plan.current_version)
            if version is None or version.id is None:
                continue
            steps = plan_io.list_steps(engine, version.id)
            if any(step.child_variant_id == variant_id or step.parent_variant_id == variant_id for step in steps):
                failed = next(
                    (step.id for step in steps if step.status in ("failed", "partial") and step.id is not None),
                    None,
                )
                return plan.id, failed
        return None, None

    def _on_detail_add_note(self) -> None:
        """Add a note to the variant shown in the detail panel."""
        from PySide6.QtWidgets import QInputDialog

        if self._detail_variant_id is None:
            return
        from primut.core import config as config_module
        from primut.io import note_io

        body, ok = QInputDialog.getText(self, "Add note", "Variant note:")
        if not ok or not body.strip():
            return
        note_io.add_note(
            self._app.engine,
            subject_type="variant",
            subject_id=str(self._detail_variant_id),
            body=body.strip(),
            author=config_module.default_author(self._app.config_manager),
        )
        self._refresh()

    def _on_detail_edit(self) -> None:
        """Open the variant editor for the variant shown in the detail panel."""
        if self._detail_variant_id is None:
            return
        from primut.gui.dialogs import VariantEditorDialog
        from primut.io import variant_io

        variant = variant_io.get_variant_by_id(self._app.engine, self._detail_variant_id)
        if variant is not None:
            VariantEditorDialog(self, self._app, variant.label, self._refresh)

    def _on_detail_fork(self) -> None:
        """Open the branch dialog using the detail variant as the fork construct."""
        if self._detail_plan_id is None:
            return
        from primut.gui.dialogs import BranchDialog

        dialog = BranchDialog(self._app, self._detail_plan_id, fork_variant_key=None, parent=self)
        dialog.accepted.connect(self._refresh)
        dialog.show()

    def _on_detail_amend(self) -> None:
        """Open the amend dialog for the failed/partial step of the referencing plan."""
        if self._detail_plan_id is None or self._detail_failed_step_id is None:
            return
        from primut.gui.dialogs import AmendDialog

        dialog = AmendDialog(self._app, self._detail_plan_id, self._detail_failed_step_id, self)
        dialog.accepted.connect(self._refresh)
        dialog.show()

    def _toggle(self, label: str, checked: bool) -> None:
        """Update the selection state for a variant."""
        self._selection[label] = checked

    def _selected_labels(self) -> list[str]:
        """Return the currently selected variant labels."""
        return [label for label, selected in self._selection.items() if selected]

    def _select_all(self) -> None:
        """Select all listed variants."""
        from primut.io import databank_io

        for variant in databank_io.search_variants(self._app.engine, self._search_edit.text().strip()):
            self._selection[variant.label] = True
        self._refresh()

    def _deselect_all(self) -> None:
        """Deselect all listed variants."""
        self._selection = {}
        self._refresh()

    def _delete_selection(self) -> None:
        """Delete the selected variants (with an undo snapshot)."""
        labels = self._selected_labels()
        if not labels:
            return
        from primut.io import databank_io

        self._app.undo_stack.append(databank_io.load_databank(self._app.engine))
        databank_io.delete_variants(self._app.engine, labels)
        self._refresh()

    def _undo_delete(self) -> None:
        """Restore the last deleted databank snapshot."""
        if self._app.undo_stack:
            from primut.io import databank_io

            state = self._app.undo_stack.pop()
            databank_io.apply_undo(self._app.engine)
            for label, mutations in state.items():
                if not databank_io.get_variant(self._app.engine, label):
                    databank_io.add_variant(self._app.engine, label, mutations)
            self._refresh()

    def _print_labels(self) -> None:
        """Generate a Herma 10900 barcode-label PDF for the selection."""
        from primut.labels import LabelPrintingSystem

        labels = self._selected_labels()
        if not labels:
            return
        LabelPrintingSystem().generate_labels_pdf(labels, 1, 1, "labels.pdf")

    def _add_variants(self) -> None:
        """Open the add-variants dialog."""
        from primut.gui.dialogs import AddVariantsDialog

        AddVariantsDialog(self, self._app, self._refresh)

    def _add_note(self) -> None:
        """Add a note to the first selected variant."""
        from PySide6.QtWidgets import QInputDialog

        labels = self._selected_labels()
        if not labels:
            return
        from primut.core import config as config_module
        from primut.io import note_io, variant_io

        variant = variant_io.get_variant(self._app.engine, labels[0])
        if variant is None or variant.id is None:
            return
        body, ok = QInputDialog.getText(self, "Add note", f"Note for {variant.label}:")
        if not ok or not body.strip():
            return
        note_io.add_note(
            self._app.engine,
            subject_type="variant",
            subject_id=str(variant.id),
            body=body.strip(),
            author=config_module.default_author(self._app.config_manager),
        )
        self._refresh()

    def _edit_variants(self) -> None:
        """Open the variant editor dialog for the first selected variant."""
        labels = self._selected_labels()
        if not labels:
            return
        from primut.gui.dialogs import VariantEditorDialog

        VariantEditorDialog(self, self._app, labels[0], self._refresh)
