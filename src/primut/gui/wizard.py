"""
The New Plan wizard.

A modal dialog that walks the user through the base sequence, the target CDS,
the desired mutations, and a review, then creates a draft plan in one
transaction. Steps are plain widgets with ``is_valid()`` so the flow can be
tested without showing the dialog.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QLabel,
    QLineEdit,
    QPushButton,
    QStackedWidget,
    QVBoxLayout,
    QWidget,
)

from primut.gui.pages.wizard_pages import (
    BaseSequenceStep,
    MutationsStep,
    PlasmidStep,
    ReviewStep,
    WizardStep,
)
from primut.io import plan_io

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp


class NewPlanWizard(QDialog):
    """Create a draft plan: base sequence, target CDS, mutations, review."""

    planSaved = Signal(int)
    """Emitted with the new plan id after a successful save."""

    def __init__(self, app: MutagenesisApp, parent: QWidget | None = None) -> None:
        """Create the wizard and its four steps."""
        super().__init__(parent)
        self._app = app
        self.setWindowTitle("New Plan")
        self.resize(640, 520)

        self._name = QLineEdit(self)
        self._name.setPlaceholderText("Plan name")
        self.base_sequence_step = BaseSequenceStep(self)
        self.plasmid_step = PlasmidStep(self)
        self.mutations_step = MutationsStep(self)
        self.review_step = ReviewStep(self)
        self._steps: list[WizardStep] = [
            self.base_sequence_step,
            self.plasmid_step,
            self.mutations_step,
            self.review_step,
        ]
        self._stack = QStackedWidget(self)
        for step in self._steps:
            self._stack.addWidget(step)

        self._title = QLabel(self)
        self._back = QPushButton("Back", self)
        self._next = QPushButton("Next", self)
        self._finish = QPushButton("Finish", self)
        buttons = QDialogButtonBox(self)
        buttons.addButton(self._back, QDialogButtonBox.ButtonRole.ActionRole)
        buttons.addButton(self._next, QDialogButtonBox.ButtonRole.ActionRole)
        buttons.addButton(self._finish, QDialogButtonBox.ButtonRole.AcceptRole)
        buttons.addButton(QDialogButtonBox.StandardButton.Cancel)

        layout = QVBoxLayout(self)
        layout.addWidget(self._title)
        layout.addWidget(self._name)
        layout.addWidget(self._stack, stretch=1)
        layout.addWidget(buttons)

        self._back.clicked.connect(self.back)
        self._next.clicked.connect(self.next)
        self._finish.clicked.connect(self.finish)
        buttons.rejected.connect(self.reject)

        self.base_sequence_step._sequence.textChanged.connect(self._on_sequence_changed)
        self.base_sequence_step._plasmid_name.textChanged.connect(self._refresh)
        self.plasmid_step._cds_name.textChanged.connect(self._refresh)
        self.plasmid_step._start.valueChanged.connect(self._refresh)
        self.plasmid_step._end.valueChanged.connect(self._refresh)
        self._name.textChanged.connect(self._refresh)

        self._go_to(0)

    # ------------------------------------------------------------- readback

    @property
    def steps(self) -> list[WizardStep]:
        """Return a copy of the wizard's step widgets in order."""
        return list(self._steps)

    @property
    def current_step(self) -> int:
        """Return the index of the step currently shown."""
        return self._stack.currentIndex()

    @property
    def last_index(self) -> int:
        """Return the index of the final (review) step."""
        return len(self._steps) - 1

    def set_name(self, name: str) -> None:
        """Set the plan name."""
        self._name.setText(name)

    def name(self) -> str:
        """Return the plan name (falling back to the plasmid name)."""
        return self._name.text().strip() or self.base_sequence_step.plasmid_name()

    @property
    def draft_name(self) -> str:
        """Return the plan name that will be saved as the draft."""
        return self.name()

    # ----------------------------------------------------------- navigation

    def can_go_next(self) -> bool:
        """Return ``True`` when the current step is valid and not the last."""
        return self.current_step < self.last_index and self._steps[self.current_step].is_valid()

    def next(self) -> None:
        """Advance one step when allowed."""
        if self.can_go_next():
            self._go_to(self.current_step + 1)

    def back(self) -> None:
        """Go back one step when possible."""
        if self.current_step > 0:
            self._go_to(self.current_step - 1)

    def go_to_step(self, index: int) -> None:
        """Jump to a step index (used by tests and the review action)."""
        self._go_to(index)

    def _go_to(self, index: int) -> None:
        """Show step ``index`` and refresh the buttons and title."""
        index = min(max(index, 0), self.last_index)
        self._stack.setCurrentIndex(index)
        if index == self.last_index:
            self.review_step.set_lines(
                [
                    f"Name: {self.name()}",
                    f"Base: {self.base_sequence_step.summary()}",
                    f"CDS: {self.plasmid_step.summary()}",
                    f"Mutations: {self.mutations_step.summary()}",
                ]
            )
        self._title.setText(f"Step {index + 1} of {len(self._steps)}")
        self._refresh()

    def _on_sequence_changed(self) -> None:
        """Keep the CDS bounds in sync with the sequence length."""
        self.plasmid_step.set_sequence_length(len(self.base_sequence_step.sequence()))
        self._refresh()

    def _refresh(self) -> None:
        """Enable/disable the navigation buttons for the current step."""
        step = self._steps[self.current_step]
        self._back.setEnabled(self.current_step > 0)
        self._next.setEnabled(self.can_go_next())
        self._finish.setEnabled(self.current_step == self.last_index and step.is_valid())

    # --------------------------------------------------------------- finish

    def finish(self) -> None:
        """
        Create the plasmid, CDS, and draft plan in one transaction.

        Every step must be valid. The save is atomic: a failure leaves no
        partial plasmid, CDS, or plan behind, and ``planSaved`` is emitted
        only after the transaction commits.
        """
        if not all(step.is_valid() for step in self._steps):
            return
        plan = plan_io.create_draft_plan(
            self._app.engine,
            name=self.name(),
            plasmid_name=self.base_sequence_step.plasmid_name(),
            sequence=self.base_sequence_step.sequence(),
            topology=self.plasmid_step.topology(),
            cds_name=self.plasmid_step.cds_name(),
            cds_start=self.plasmid_step.start(),
            cds_end=self.plasmid_step.end(),
            description="\n".join(self.mutations_step.mutations()),
        )
        if plan.id is None:
            return
        self.planSaved.emit(plan.id)
        self.accept()
