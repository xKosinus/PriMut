from primut_plasmid_editor.model.enzymes import Cutsite, find_cutsites


def test_find_ecori_cutsite() -> None:
    cuts = find_cutsites("AAAGAATTCAAA", enzymes=["EcoRI"], circular=False)
    # Biopython reports the 1-based cut coordinate; Cutsite.position is 0-based.
    assert cuts == [Cutsite(enzyme="EcoRI", position=4, strand=1, recognition="GAATTC")]


def test_circular_cutsite_near_origin() -> None:
    cuts = find_cutsites("GAATTCAAAAA", enzymes=["EcoRI"], circular=True)
    assert any(c.position == 1 for c in cuts)


def test_unknown_enzyme_raises() -> None:
    import pytest

    with pytest.raises(ValueError, match="enzyme"):
        find_cutsites("GAATTC", enzymes=["NotAnEnzyme"])


def test_enzyme_dialog_select_and_read(qapp) -> None:
    from primut_plasmid_editor.widgets.enzyme_dialog import EnzymeDialog

    dialog = EnzymeDialog()
    assert dialog.selected_enzymes() == []
    dialog.set_selected(["EcoRI", "BamHI"])
    assert dialog.selected_enzymes() == ["EcoRI", "BamHI"]
    dialog.set_selected([])
    assert dialog.selected_enzymes() == []


def test_circular_view_cutsites(qapp) -> None:
    from primut_plasmid_editor.view.circular import CircularMapView

    view = CircularMapView()
    view.resize(400, 400)
    cuts = find_cutsites("AAAGAATTCAAA", enzymes=["EcoRI"], circular=True)
    view.set_cutsites(cuts)
    assert view.cutsites == cuts
    view.set_show_cutsites(True)
    assert view._show_cutsites is True
    view.set_show_cutsites(False)
    assert view._show_cutsites is False


def test_linear_view_cutsites(qapp) -> None:
    from primut_plasmid_editor.view.linear import LinearMapView

    view = LinearMapView()
    view.resize(600, 200)
    cuts = find_cutsites("AAAGAATTCAAA", enzymes=["EcoRI"], circular=False)
    view.set_cutsites(cuts)
    assert view.cutsites == cuts
    view.set_show_cutsites(True)
    assert view._show_cutsites is True
    view.set_show_cutsites(False)
    assert view._show_cutsites is False
