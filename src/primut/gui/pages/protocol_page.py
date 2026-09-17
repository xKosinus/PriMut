"""Protocol Results page: display the planned mutagenesis protocol (Qt)."""

from __future__ import annotations

import webbrowser
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QFileDialog, QHBoxLayout, QLabel, QPushButton, QWidget

from primut.gui.widgets import PlaceholderTextEdit, ScrollableFrame

if TYPE_CHECKING:
    from primut.gui.app import MutagenesisApp
    from primut.protocol_model import Protocol


class ProtocolPage(ScrollableFrame):
    """Display the step-by-step protocol from the last run."""

    def __init__(self, parent: QWidget, app: MutagenesisApp) -> None:
        """
        Create the protocol page.

        :param parent: the parent container (unused; kept for API symmetry).
        :param app: the main application.
        """
        super().__init__(parent)
        del parent
        self._app = app
        self._protocol: Protocol | None = None
        layout = self.layout()
        palette = app.active_palette

        heading = QLabel("Protocol Results")
        heading.setProperty("role", "heading")
        heading.setStyleSheet(f"color: {palette.fg};")
        layout.addWidget(heading, alignment=Qt.AlignmentFlag.AlignLeft)

        controls = QWidget()
        ctrl = QHBoxLayout(controls)
        ctrl.setContentsMargins(0, 0, 0, 0)
        load = QPushButton("Load from JSON")
        load.clicked.connect(self._load_json)
        refresh = QPushButton("Refresh")
        refresh.clicked.connect(self._refresh)
        open_html = QPushButton("Open HTML")
        open_html.clicked.connect(self._open_html)
        ctrl.addWidget(load)
        ctrl.addWidget(refresh)
        ctrl.addWidget(open_html)
        ctrl.addStretch(1)
        layout.addWidget(controls)

        placeholder = "Run the workflow on the User Input page to generate a protocol."
        self._display = PlaceholderTextEdit(placeholder=placeholder)
        layout.addWidget(self._display)

        self._refresh()

    def _load_json(self) -> None:
        """Load a protocol from a JSON file."""
        import json

        from primut.protocol_model import from_dict

        path, _ = QFileDialog.getOpenFileName(self, "Load Protocol", "", "JSON (*.json)")
        if path:
            data = json.loads(Path(path).read_text(encoding="utf-8"))
            self._protocol = from_dict(data)
            self._render()

    def _open_html(self) -> None:
        """Open the last exported HTML protocol in the default browser."""
        html_path = Path(self._app._output_dir() or ".") / "mutagenesis_protocol.html"
        if html_path.exists():
            webbrowser.open(f"file://{html_path}")

    def _refresh(self) -> None:
        """Render the current protocol (or a placeholder)."""
        if self._protocol is None:
            self._display.set_content("Run the workflow on the User Input page to generate a protocol.")
            return
        self._render()

    def _render(self) -> None:
        """Render the protocol as text."""
        protocol = self._protocol
        if protocol is None:
            return
        lines: list[str] = [protocol.title, "=" * len(protocol.title), ""]
        if protocol.existing_variants:
            lines.append("Pre-existing variants:")
            for ev in protocol.existing_variants:
                lines.append(f"  {ev.existing_label}  →  {ev.target_mutations}")
            lines.append("")
        for rnd in sorted(protocol.rounds, key=lambda r: r.round_number):
            lines.append(f"Round {rnd.round_number} ({len(rnd.steps)} step(s))")
            for step in rnd.steps:
                lines.append(f"  {step.new_variant}  ←  {step.parent_variant}  +  {', '.join(step.mutations_added)}")
            lines.append("")
        if protocol.final_variants:
            lines.append("Final variants:")
            for variant in sorted(protocol.final_variants, key=lambda v: v.label):
                lines.append(f"  {variant.label}  →  {variant.mutations_str()}")
        self._display.set_content("\n".join(lines))
