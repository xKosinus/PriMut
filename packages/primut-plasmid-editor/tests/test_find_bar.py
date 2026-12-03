from primut_plasmid_editor.model.search import SearchMatch
from primut_plasmid_editor.widgets.find_bar import FindBar
from PySide6.QtWidgets import QApplication


def test_find_bar_next_previous(qapp: QApplication) -> None:
    bar = FindBar()
    matches = [
        SearchMatch(0, 2, "sequence", "AA"),
        SearchMatch(4, 6, "sequence", "AA"),
    ]
    selected: list[object] = []
    bar.matchSelected.connect(selected.append)
    bar.set_matches(matches)
    bar.next_match()
    bar.next_match()
    bar.previous_match()
    assert selected == [matches[0], matches[1], matches[0]]


def test_find_bar_match_count(qapp: QApplication) -> None:
    bar = FindBar()
    bar.set_matches([SearchMatch(0, 2, "sequence", "AA"), SearchMatch(4, 6, "sequence", "AA")])
    assert bar.match_count == 2
    assert "2" in bar.count_text()


def test_find_bar_empty_matches(qapp: QApplication) -> None:
    bar = FindBar()
    selected: list[object] = []
    bar.matchSelected.connect(selected.append)
    bar.set_matches([])
    bar.next_match()
    bar.previous_match()
    assert bar.match_count == 0
    assert selected == []
