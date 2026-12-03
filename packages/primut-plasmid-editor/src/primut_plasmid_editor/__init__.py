"""Standalone Qt6 plasmid editor for PriMut."""

from primut_plasmid_editor.io import open_document, save_document
from primut_plasmid_editor.io.genbank import read_genbank, write_genbank
from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark, NoteMark, PrimerMark
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget

__all__ = [
    "Annotation",
    "CDSAnnotation",
    "EditorOverlay",
    "EditorTheme",
    "MutationMark",
    "NoteMark",
    "PlasmidDocument",
    "PlasmidEditorWidget",
    "PrimerAnnotation",
    "PrimerMark",
    "Segment",
    "open_document",
    "read_genbank",
    "save_document",
    "write_genbank",
]

__version__ = "0.1.0"
