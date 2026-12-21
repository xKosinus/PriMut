"""
Main PriMut application window (PySide6 / Qt 6).

A ``QMainWindow`` with a left navigation sidebar, a ``QStackedWidget`` page
container, and a bottom status bar. A SQLModel-backed databank is shared across
pages. Colour schemes are applied at runtime via ``QPalette`` + QSS and
persisted in the config. Background work runs on ``QThread``s and reports
through Qt signals, so the main thread never blocks.
"""

from __future__ import annotations

import importlib
from typing import Any

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QFrame,
    QHBoxLayout,
    QLabel,
    QMainWindow,
    QPushButton,
    QStackedWidget,
    QStatusBar,
    QVBoxLayout,
    QWidget,
)
from sqlalchemy.engine import Engine

from primut.core.config import ConfigManager
from primut.gui.theme import (
    ColorScheme,
    apply_palette,
    get_palette,
    scheme_display_name,
)
from primut.io import databank_io, plan_io
from primut.io.db import get_engine


class MutagenesisApp(QMainWindow):
    """The main PriMut application window."""

    #: (display name, page class name) for the sidebar navigation.
    NAVIGATION: tuple[tuple[str, str], ...] = (
        ("Dashboard", "DashboardPage"),
        ("Plan", "PlanDetailPage"),
        ("Home", "SelectionPage"),
        ("User Input", "InputPage"),
        ("Variant Databank", "DatabankPage"),
        ("Wildtype Protein", "WtProteinPage"),
        ("Variant Proteins", "VariantProteinPage"),
        ("Protocol Results", "ProtocolPage"),
        ("Primer", "PrimerPage"),
        ("Mutation Extractor", "MutationExtractorPage"),
        ("Mutation Eraser", "MutationFailurePage"),
        ("SLiCE Designer", "SlicePage"),
        ("Plasmid Editor", "EditorPage"),
        ("Settings", "SettingsPage"),
    )

    def __init__(self) -> None:
        """Create and build the application window."""
        super().__init__()
        self.setWindowTitle("PriMut — Site-Directed Mutagenesis Planner")
        self.resize(1280, 780)
        # A lower floor so the window fits smaller screens; the layout stays
        # reactive (wrapping text, scaled fonts) down to this size.
        self.setMinimumSize(820, 560)

        self.config_manager = ConfigManager()
        self.engine: Engine = get_engine()
        self.output_dir: str = "."
        self.undo_stack: list[Any] = []
        self.modified_variants: set[str] = set()
        self.repair_variants: set[str] = set()
        # Background worker/thread pairs kept alive until their thread finishes.
        self._active_workers: list[Any] = []
        self._wizard_open = False

        config = self.config_manager.get_config()
        scheme_name = config.color_scheme or ColorScheme.DARK.value
        self.color_scheme: ColorScheme = ColorScheme(scheme_name)
        self.active_palette = get_palette(self.color_scheme)
        apply_palette(self, self.color_scheme)

        self._build_layout()
        self.startup()

    def _build_layout(self) -> None:
        """Build the sidebar, page container, and status bar."""
        central = QWidget()
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        # Resolution scale factor for fixed pixel dimensions.
        from primut.gui.theme import base_font_size, scale_factor

        self._ui_scale = scale_factor()
        self._base_font = base_font_size()

        # body is a horizontal arrangement: [sidebar | page stack]. The stack
        # takes all remaining width so the content fills the window (no void
        # to the right of the content).
        body = QWidget()
        body_layout = QHBoxLayout(body)
        body_layout.setContentsMargins(0, 0, 0, 0)
        body_layout.setSpacing(0)

        # Sidebar (narrow, so the content area is wide for the diagrams).
        # Width scales with the resolution.
        self._sidebar = QFrame()
        self._sidebar.setFixedWidth(round(190 * self._ui_scale))
        self._sidebar.setObjectName("Sidebar")
        self._sidebar.setStyleSheet(f"QFrame#Sidebar {{ background: {self.active_palette.bg_secondary}; }}")
        side_pad = round(14 * self._ui_scale)
        side_layout = QVBoxLayout(self._sidebar)
        side_layout.setContentsMargins(side_pad, round(20 * self._ui_scale), side_pad, round(20 * self._ui_scale))
        side_layout.setSpacing(round(4 * self._ui_scale))

        title_font = round(self._base_font * 1.6)
        title = QLabel("PriMut")
        title.setStyleSheet(f"color: {self.active_palette.fg}; font-size: {title_font}px; font-weight: bold;")
        subtitle_font = max(10, round(self._base_font * 0.8))
        subtitle = QLabel("SDM Planner")
        subtitle.setStyleSheet(f"color: {self.active_palette.fg_secondary}; font-size: {subtitle_font}px;")
        side_layout.addWidget(title)
        side_layout.addWidget(subtitle)
        side_layout.addSpacing(round(16 * self._ui_scale))

        self._nav_buttons: dict[str, QPushButton] = {}
        for label, page_name in self.NAVIGATION:
            button = QPushButton(label)
            button.setProperty("role", "nav")
            button.setCursor(Qt.CursorShape.PointingHandCursor)
            button.clicked.connect(lambda _checked=False, name=page_name: self.show_frame(name))
            side_layout.addWidget(button)
            self._nav_buttons[page_name] = button
        side_layout.addStretch(1)

        # Page container
        self._stack = QStackedWidget()
        for _label, page_name in self.NAVIGATION:
            self._stack.addWidget(self._instantiate_page(page_name))

        body_layout.addWidget(self._sidebar, 0)
        body_layout.addWidget(self._stack, 1)
        root.addWidget(body, 1)

        # Status bar
        self._status_bar = QStatusBar()
        self._status_bar.setStyleSheet(
            f"QStatusBar {{ background: {self.active_palette.bg_secondary}; color: {self.active_palette.fg}; }}"
        )
        self.setStatusBar(self._status_bar)

    def startup(self) -> str:
        """
        Show the dashboard and open the New Plan wizard when no plan exists.

        This replaces the retired static home page: a first-time user is taken
        straight into the wizard, while a returning user lands on the dashboard.

        :return: ``"wizard"`` when the wizard was opened, else ``"dashboard"``.
        """
        self.show_frame("DashboardPage")
        if not plan_io.list_plans(self.engine, limit=1):
            self.open_new_plan_wizard()
            return "wizard"
        return "dashboard"

    def open_new_plan_wizard(self) -> None:
        """Show the New Plan wizard and refresh the dashboard after a save."""
        from primut.gui.wizard import NewPlanWizard

        if self._wizard_open:
            return
        self._wizard_open = True
        try:
            wizard = NewPlanWizard(self, self)
            wizard.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
            wizard.setModal(True)
            wizard.planSaved.connect(self._on_plan_saved)
            wizard.finished.connect(lambda _result: self._clear_wizard_flag())
            wizard.show()
        except Exception:
            self._clear_wizard_flag()
            raise

    def close_new_plan_wizards(self) -> None:
        """Close and discard any open New Plan wizard and reset the re-entry guard."""
        from primut.gui.wizard import NewPlanWizard

        for wizard in self.findChildren(NewPlanWizard):
            wizard.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, False)
            wizard.close()
            wizard.deleteLater()
        self._wizard_open = False

    def _clear_wizard_flag(self) -> None:
        """Allow a new wizard once the previous one has closed."""
        self._wizard_open = False

    def _on_plan_saved(self, _plan_id: int) -> None:
        """Refresh the dashboard after the wizard creates a plan."""
        self.show_frame("DashboardPage")
        page = self._page("DashboardPage")
        refresh = getattr(page, "refresh", None)
        if callable(refresh):
            refresh()

    def show_frame(self, page_class_name: str) -> None:
        """
        Show the given page by its class name.

        :param page_class_name: the page class name (e.g. ``"InputPage"``).
        """
        self._stack.setCurrentIndex(self._page_index(page_class_name))
        for name, button in self._nav_buttons.items():
            button.setStyleSheet(self._nav_button_style(name == page_class_name))
        self._status_bar.showMessage(page_class_name)

    def _page_index(self, page_class_name: str) -> int:
        """Return the stack index for a page class name."""
        for i in range(self._stack.count()):
            widget = self._stack.widget(i)
            if widget is not None and type(widget).__name__ == page_class_name:
                return i
        raise ValueError(f"unknown page: {page_class_name}")

    def _nav_button_style(self, selected: bool) -> str:
        """Return the stylesheet for a nav button."""
        bg = self.active_palette.accent if selected else "transparent"
        return (
            f"QPushButton[role='nav'] {{ background: {bg}; border: none; text-align: left; "
            f"padding: 8px; color: {self.active_palette.fg}; border-radius: 6px; }}"
        )

    def _instantiate_page(self, page_class_name: str) -> QWidget:
        """Import and instantiate a page class."""
        module = importlib.import_module("primut.gui.pages")
        page_class = getattr(module, page_class_name)
        page = page_class(self, self)
        if page_class_name == "DashboardPage":
            page.newPlanRequested.connect(self.open_new_plan_wizard)
            page.openPlanRequested.connect(lambda plan_id: self.open_plan(plan_id))
        return page

    def open_plan(self, plan_id: int) -> None:
        """Show the plan detail page for ``plan_id``."""
        self.show_frame("PlanDetailPage")
        page: Any = self._page("PlanDetailPage")
        page.show_plan(plan_id)

    # ------------------------------------------------------------------
    # Databank access (shared SQLModel engine)
    # ------------------------------------------------------------------

    def get_databank(self) -> dict[str, str]:
        """Return the current databank as a label → mutations mapping."""
        return databank_io.load_databank(self.engine)

    def save_databank(self, databank: dict[str, str]) -> None:
        """
        Persist a databank mapping to the SQLModel database.

        :param databank: the label → mutations mapping to save.
        """
        databank_io.delete_variants(self.engine, list(self.get_databank()))
        for label, mutations in databank.items():
            databank_io.add_variant(self.engine, label, mutations)

    # ------------------------------------------------------------------
    # Variant highlighting (border style + badge, not colour alone)
    # ------------------------------------------------------------------

    def mark_variants_modified(self, updated_ids: set[str], new_repair_ids: set[str]) -> None:
        """
        Record modified and repair variant ids for highlighting.

        :param updated_ids: the set of modified variant labels.
        :param new_repair_ids: the set of the repair variant labels.
        """
        self.modified_variants |= updated_ids
        self.repair_variants |= new_repair_ids

    def is_variant_modified(self, variant_id: str) -> bool:
        """
        Return whether a variant is modified.

        :param variant_id: the variant label.
        :return: whether the variant is in the modified set.
        """
        return variant_id in self.modified_variants

    def is_variant_repair(self, variant_id: str) -> bool:
        """
        Return whether a variant is a repair variant.

        :param variant_id: the variant label.
        :return: whether the variant is in the repair set.
        """
        return variant_id in self.repair_variants

    # ------------------------------------------------------------------
    # Colour scheme
    # ------------------------------------------------------------------

    def apply_color_scheme(self, scheme: ColorScheme) -> None:
        """
        Apply a colour scheme at runtime and persist it.

        :param scheme: the colour scheme to apply.
        """
        self.color_scheme = scheme
        self.active_palette = get_palette(scheme)
        apply_palette(self, scheme)
        # Re-style the sidebar + status bar with the new palette.
        self._sidebar.setStyleSheet(f"QFrame#Sidebar {{ background: {self.active_palette.bg_secondary}; }}")
        self._status_bar.setStyleSheet(
            f"QStatusBar {{ background: {self.active_palette.bg_secondary}; color: {self.active_palette.fg}; }}"
        )
        for name, button in self._nav_buttons.items():
            button.setStyleSheet(self._nav_button_style(name == self._current_page_name()))
        for _label, page_name in self.NAVIGATION:
            page = self._page(page_name)
            restyle = getattr(page, "apply_palette", None)
            if callable(restyle):
                restyle()
        # Persist to the config.
        config = self.config_manager.get_config()
        config.color_scheme = scheme.value
        self.config_manager.save_config(config)

    def _current_page_name(self) -> str:
        """Return the class name of the currently shown page."""
        widget = self._stack.currentWidget()
        return type(widget).__name__ if widget is not None else ""

    def _output_dir(self) -> str:
        """Return the current output directory."""
        return self.output_dir

    def _page(self, page_class_name: str) -> QWidget:
        """
        Return the page widget for a page class name.

        :param page_class_name: the page class name (e.g. ``"InputPage"``).
        :return: the page widget.
        :raises ValueError: if the page is not found.
        """
        index = self._page_index(page_class_name)
        widget = self._stack.widget(index)
        if widget is None:
            raise ValueError(f"page not found at index {index}: {page_class_name}")
        return widget

    def get_scheme_display_name(self) -> str:
        """Return the display name of the current scheme."""
        return scheme_display_name(self.color_scheme)

    # ------------------------------------------------------------------
    # Background task execution
    # ------------------------------------------------------------------

    def _run_in_background(self, func: Any, on_done: Any, on_error: Any, *args: Any, **kwargs: Any) -> None:
        """
        Run ``func`` in a background ``QThread``.

        :param func: the callable to run in the worker thread.
        :param on_done: callback receiving the result.
        :param on_error: callback receiving the exception.
        :param args: positional arguments for ``func``.
        :param kwargs: keyword arguments for ``func``.
        """
        from primut.gui.widgets import run_in_background

        self._status_bar.showMessage("Working…")
        self.update()
        worker, thread = run_in_background(self, func, on_done, on_error, *args, **kwargs)
        # Keep the worker + thread alive until the thread finishes; otherwise the
        # pair is garbage-collected while the thread is still running, which
        # crashes with "QThread: Destroyed while thread is still running".
        self._active_workers.append((worker, thread))
        thread.finished.connect(lambda: self._drop_finished(worker, thread))

    def _drop_finished(self, worker: Any, thread: Any) -> None:
        """
        Remove a finished worker/thread pair from the keep-alive list.

        :param worker: the worker object.
        :param thread: the thread object.
        """
        try:
            self._active_workers.remove((worker, thread))
        except ValueError:
            pass
        # Let Qt fully tear down the thread before the C++ object is released.
        thread.deleteLater()

    def _on_task_done(self, _result: Any) -> None:
        """Handle a successful background task."""
        self._status_bar.showMessage("Done")

    def _on_task_error(self, error: Exception) -> None:
        """Handle a failed background task."""
        self._status_bar.showMessage(f"Error: {error}")

    def closeEvent(self, event: Any) -> None:
        """
        Stop any in-flight background threads before the window is destroyed.

        Without this, closing the app while a fetch/workflow is still running
        destroys the ``QThread`` while it is running (crash). We quit each
        active thread and wait a bounded time for it to finish.

        :param event: the close event (accepted or ignored).
        """
        for _worker, thread in list(self._active_workers):
            if thread.isRunning():
                thread.quit()
                thread.wait(2000)
        self._active_workers.clear()
        event.accept()
