"""
Dashboard page: the startup screen listing recent mutagenesis plans.

Shows the most recently modified plans with their status and step progress,
plus a "New Plan" action. With an empty database it shows a short welcome
panel whose button starts the New Plan wizard.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QProgressBar, QPushButton, QVBoxLayout, QWidget

from primut.gui.widgets import ScrollableFrame, WrappingLabel
from primut.io import plan_io

if TYPE_CHECKING:
    from sqlalchemy.engine import Engine

    from primut.gui.app import MutagenesisApp

#: How many recent plans the dashboard lists.
RECENT_LIMIT = 10


def plan_progress(engine: Engine, plan: Any) -> tuple[int, int]:
    """
    Return the progress pair for a plan: achieved-or-verified targets when planned, else steps.

    :param engine: the database engine.
    :param plan: the :class:`MutagenesisPlan` row.
    :return: ``(done_targets, total_targets)`` for planned plans, else
        ``(achieved_steps, total_steps)`` (both 0 when the version has none).
    """
    done_targets, total_targets = plan_io.plan_targets_progress(engine, plan.id)
    if total_targets > 0:
        return (done_targets, total_targets)
    version = plan_io.get_version(engine, plan.id, plan.current_version or 1)
    if version is None or version.id is None:
        return (0, 0)
    steps = plan_io.list_steps(engine, version.id)
    return (sum(1 for step in steps if step.status == "achieved"), len(steps))


def _step_counts(engine: Engine, plan: Any) -> tuple[int, int]:
    """Return ``(achieved_steps, total_steps)`` for the plan's current version."""
    version = plan_io.get_version(engine, plan.id, plan.current_version or 1)
    if version is None or version.id is None:
        return (0, 0)
    steps = plan_io.list_steps(engine, version.id)
    return (sum(1 for step in steps if step.status == "achieved"), len(steps))


class _PlanCard(QFrame):
    """A plan card that emits ``doubleClicked(plan_id)`` on a double-click."""

    doubleClicked = Signal(int)
    """Emitted with the plan id when the card is double-clicked."""

    def __init__(self, plan_id: int, parent: QWidget | None = None) -> None:
        """Create the card for ``plan_id``."""
        super().__init__(parent)
        self._plan_id = plan_id

    def mouseDoubleClickEvent(self, event: Any) -> None:
        """Open the plan on a left-button double-click."""
        if event.button() == Qt.MouseButton.LeftButton:
            self.doubleClicked.emit(self._plan_id)
            event.accept()
            return
        super().mouseDoubleClickEvent(event)


class DashboardPage(ScrollableFrame):
    """The startup dashboard listing recent plans."""

    newPlanRequested = Signal()
    """Emitted when the user asks for the New Plan wizard."""

    openPlanRequested = Signal(int)
    """Emitted with the plan id when the user opens a plan."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """Create the dashboard and populate it from the database."""
        super().__init__(parent)
        self._app = app
        self._rows: list[dict[str, Any]] = []
        self._build()
        self.refresh()

    # ---------------------------------------------------------------- layout

    def _build(self) -> None:
        """Build the static header and the container for plan cards."""
        layout = self.layout()

        header = QHBoxLayout()
        self._title = QLabel("Plans")
        self._title.setProperty("role", "heading")
        header.addWidget(self._title)
        header.addStretch(1)
        self._new_button = QPushButton("New Plan")
        self._new_button.setAccessibleName("New Plan")
        self._new_button.clicked.connect(self.newPlanRequested)
        header.addWidget(self._new_button)
        layout.addLayout(header)

        self._empty = QWidget()
        empty_layout = QVBoxLayout(self._empty)
        empty_layout.setContentsMargins(0, 24, 0, 0)
        self._welcome = QLabel("No plans yet")
        empty_layout.addWidget(self._welcome)
        self._hint = WrappingLabel(
            "Start a new mutagenesis plan: choose a base plasmid, pick the target CDS, "
            "and add the mutations you want to build."
        )
        empty_layout.addWidget(self._hint)
        start = QPushButton("Start a new plan")
        start.clicked.connect(self.newPlanRequested)
        empty_layout.addWidget(start, alignment=Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(self._empty)
        self._style_static()

        self._cards = QWidget()
        self._cards_layout = QVBoxLayout(self._cards)
        self._cards_layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self._cards)
        layout.addStretch(1)

    def _style_static(self) -> None:
        """Apply the current palette colours to the static header and empty panel."""
        palette = self._app.active_palette
        self._title.setStyleSheet(f"color: {palette.fg};")
        self._welcome.setStyleSheet(f"color: {palette.fg};")
        self._hint.setStyleSheet(f"color: {palette.fg_secondary};")

    def apply_palette(self) -> None:
        """Restyle the page for the app's current colour scheme and reload plans."""
        self._style_static()
        self.refresh()

    # --------------------------------------------------------------- readback

    def plan_rows(self) -> list[dict[str, Any]]:
        """Return the currently displayed plan rows (id, name, status, progress)."""
        return list(self._rows)

    def empty_visible(self) -> bool:
        """Return ``True`` when the welcome panel is shown (no plans)."""
        return not self._empty.isHidden()

    # ---------------------------------------------------------------- update

    def refresh(self) -> None:
        """Reload the recent plans from the database and rebuild the cards."""
        plans = plan_io.recent_plans(self._app.engine, limit=RECENT_LIMIT)
        self._style_static()
        self._rows = []
        while self._cards_layout.count():
            item = self._cards_layout.takeAt(0)
            widget = item.widget() if item is not None else None
            if widget is not None:
                widget.deleteLater()
        for index, plan in enumerate(plans):
            plan_id = plan.id or 0
            targets_done, targets_total = plan_io.plan_targets_progress(self._app.engine, plan_id)
            step_achieved, step_total = _step_counts(self._app.engine, plan)
            progress = (targets_done, targets_total) if targets_total > 0 else (step_achieved, step_total)
            achieved, total = progress
            updated = plan.modified_at or plan.created_at
            highlighted = index == 0
            self._rows.append(
                {
                    "id": plan.id,
                    "name": plan.name,
                    "status": plan.status,
                    "updated": updated.isoformat() if updated is not None else "",
                    "achieved": step_achieved,
                    "total": step_total,
                    "targets_progress": (targets_done, targets_total),
                    "progress": progress,
                    "highlighted": highlighted,
                }
            )
            if plan.id is not None:
                if targets_total > 0:
                    subtitle = (
                        f"{plan.status}  ·  {targets_done}/{targets_total} targets  ·  "
                        f"{step_achieved}/{step_total} steps"
                    )
                else:
                    subtitle = f"{plan.status}  ·  {achieved}/{total} steps"
                if plan.parent_plan_id is not None:
                    parent = plan_io.get_plan(self._app.engine, plan.parent_plan_id)
                    if parent is not None:
                        subtitle += f"  ·  branch of {parent.name}"
                self._rows[-1]["subtitle"] = subtitle
                self._cards_layout.addWidget(
                    self._build_card(
                        plan.name,
                        subtitle,
                        achieved,
                        total,
                        plan.id,
                        highlighted=highlighted,
                    )
                )
        self._empty.setVisible(not plans)
        self._cards.setVisible(bool(plans))

    def _build_card(
        self, name: str, subtitle_text: str, achieved: int, total: int, plan_id: int, *, highlighted: bool = False
    ) -> QWidget:
        """Return one plan card widget, accent-bordered when it is the most recent plan."""
        palette = self._app.active_palette
        card = _PlanCard(plan_id)
        card.setProperty("highlighted", highlighted)
        card.doubleClicked.connect(lambda pid: self.openPlanRequested.emit(pid))
        border = palette.accent if highlighted else palette.border
        card.setStyleSheet(f"QFrame {{ border: 2px solid {border}; border-radius: 8px; padding: 10px; }}")
        row = QHBoxLayout(card)

        text = QVBoxLayout()
        title = QLabel(name)
        title.setStyleSheet(f"color: {palette.fg};")
        text.addWidget(title)
        subtitle = QLabel(subtitle_text)
        subtitle.setStyleSheet(f"color: {palette.fg_secondary};")
        text.addWidget(subtitle)
        row.addLayout(text, stretch=1)

        progress = QProgressBar()
        progress.setRange(0, max(total, 1))
        progress.setValue(achieved)
        progress.setTextVisible(False)
        progress.setMaximumWidth(180)
        row.addWidget(progress)

        open_button = QPushButton("Open")
        open_button.setAccessibleName(f"Open {name}")
        open_button.clicked.connect(lambda: self.openPlanRequested.emit(plan_id))
        row.addWidget(open_button)
        return card
