"""PriMut — site-directed mutagenesis experiment planning."""

from importlib.metadata import version as get_version

__version__ = get_version(__package__ or "primut")

__author__ = """mark doerr"""
__email__ = "mark.doerr@uni-greifswald.de"

from primut.protocol import (
    HTML_FILENAME,
    JSON_FILENAME,
    PDF_FILENAME,
    ExportResult,
    export_protocol,
)
from primut.protocol_html import render_html
from primut.protocol_model import (
    ExistingVariant,
    Protocol,
    ProtocolRound,
    ProtocolStep,
    Variant,
)
from primut.protocol_pdf import render_pdf

__all__ = [
    "HTML_FILENAME",
    "JSON_FILENAME",
    "PDF_FILENAME",
    "ExistingVariant",
    "ExportResult",
    "Protocol",
    "ProtocolRound",
    "ProtocolStep",
    "Variant",
    "export_protocol",
    "render_html",
    "render_pdf",
]
