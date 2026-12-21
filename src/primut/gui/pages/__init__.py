"""
PriMut GUI pages.

Each page is a ``PySide6`` (Qt 6) widget that takes ``(parent, app)`` in its
constructor, where ``app`` is the main :class:`~primut.gui.app.MutagenesisApp`.
The pages are thin: all business logic lives in the ``primut.core`` and
``primut.io`` modules.
"""

from __future__ import annotations

from primut.gui.pages.dashboard_page import DashboardPage
from primut.gui.pages.databank_page import DatabankPage
from primut.gui.pages.editor_page import EditorPage
from primut.gui.pages.input_page import InputPage
from primut.gui.pages.mutation_extractor_page import MutationExtractorPage
from primut.gui.pages.mutation_failure_page import MutationFailurePage
from primut.gui.pages.plan_detail_page import PlanDetailPage
from primut.gui.pages.primer_page import PrimerPage
from primut.gui.pages.protocol_page import ProtocolPage
from primut.gui.pages.selection_page import SelectionPage
from primut.gui.pages.settings_page import SettingsPage
from primut.gui.pages.slice_page import SlicePage
from primut.gui.pages.variant_protein_page import VariantProteinPage
from primut.gui.pages.wt_protein_page import WtProteinPage

__all__ = [
    "DashboardPage",
    "DatabankPage",
    "EditorPage",
    "InputPage",
    "MutationExtractorPage",
    "MutationFailurePage",
    "PlanDetailPage",
    "PrimerPage",
    "ProtocolPage",
    "SelectionPage",
    "SettingsPage",
    "SlicePage",
    "VariantProteinPage",
    "WtProteinPage",
]
