from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation
from primut_plasmid_editor.widgets.annotation_dialogs import CDSDialog, FeatureDialog, PrimerDialog
from PySide6.QtWidgets import QApplication


def test_feature_dialog_builds_annotation(qapp: QApplication) -> None:
    dialog = FeatureDialog()
    dialog.set_values(name="GFP", start=1, end=5, strand=-1, color="#00ff00", notes="marker")
    feature = dialog.annotation()
    assert isinstance(feature, Annotation)
    assert feature.kind == "feature"
    assert feature.name == "GFP"
    assert feature.strand == -1
    assert feature.color == "#00ff00"
    assert feature.notes == "marker"
    assert feature.segments[0].start == 1
    assert feature.segments[0].end == 5


def test_primer_dialog_builds_annotation(qapp: QApplication) -> None:
    dialog = PrimerDialog()
    dialog.set_values(name="fwd", sequence="ATGC", start=0, end=4, strand=1)
    primer = dialog.annotation()
    assert isinstance(primer, PrimerAnnotation)
    assert primer.name == "fwd"
    assert primer.sequence == "ATGC"
    assert primer.binding_site.start == 0
    assert primer.binding_site.end == 4


def test_cds_dialog_builds_annotation(qapp: QApplication) -> None:
    dialog = CDSDialog()
    dialog.set_values(name="cds", start=0, end=9, strand=1, frame=0)
    cds = dialog.annotation()
    assert isinstance(cds, CDSAnnotation)
    assert cds.frame == 0
    assert cds.segments[0].start == 0
    assert cds.segments[0].end == 9


def test_dialog_invalid_values_raise(qapp: QApplication) -> None:
    import pytest

    dialog = PrimerDialog()
    # Sequence length must match the binding site length.
    dialog.set_values(name="bad", sequence="ATG", start=0, end=5, strand=1)
    with pytest.raises(ValueError):
        dialog.annotation()


def test_feature_dialog_assigns_annotation_id(qapp: QApplication) -> None:
    dialog = FeatureDialog()
    dialog.set_values(name="GFP", start=1, end=5)
    first = dialog.annotation(annotation_id="feat-1")
    assert first.id == "feat-1"
