from primut_plasmid_editor.model.orfs import ORF, find_orfs
from primut_plasmid_editor.widgets.orf_dialog import ORFDialog
from PySide6.QtWidgets import QApplication


def test_find_simple_orf() -> None:
    orfs = find_orfs("ATGAAATAG", min_aa=1, circular=False, both_strands=False)
    assert ORF(start=0, end=9, strand=1, frame=0, protein="MK*") in orfs


def test_min_length_filters() -> None:
    assert find_orfs("ATGAAATAG", min_aa=10, both_strands=False) == []


def test_reverse_strand_orf() -> None:
    orfs = find_orfs("CTATTTCAT", min_aa=1, both_strands=True)
    assert any(o.strand == -1 for o in orfs)


def test_orf_requires_start_codon() -> None:
    orfs = find_orfs("AAATAGAAA", min_aa=1, both_strands=False)
    assert orfs == []


def test_stop_is_included_in_end() -> None:
    orfs = find_orfs("ATGAAATAG", min_aa=1, both_strands=False)
    orf = next(o for o in orfs if o.frame == 0)
    assert orf.end == 9
    assert orf.protein == "MK*"


def test_reverse_strand_coordinates_are_plus_strand() -> None:
    # Reverse complement of ATGAAATAG is CTATTTCAT (positions 0..8 on the plus strand).
    orfs = find_orfs("CTATTTCAT", min_aa=1, both_strands=True)
    reverse = next(o for o in orfs if o.strand == -1)
    assert (reverse.start, reverse.end) == (0, 9)


def test_unterminated_orf_runs_to_sequence_end() -> None:
    orfs = find_orfs("ATGAAA", min_aa=1, both_strands=False)
    assert ORF(start=0, end=6, strand=1, frame=0, protein="MK") in orfs


def test_orf_to_annotation() -> None:
    orf = find_orfs("ATGAAATAG", min_aa=1, both_strands=False)[0]
    annotation = orf.to_annotation("orf-1")
    assert annotation.kind == "orf"
    assert annotation.segments[0].start == orf.start
    assert annotation.segments[0].end == orf.end
    assert annotation.strand == orf.strand
    assert annotation.qualifiers["protein"] == orf.protein


def test_orf_dialog_select_and_read(qapp: QApplication) -> None:
    orfs = find_orfs("ATGAAATAG", min_aa=1, both_strands=False)
    dialog = ORFDialog(orfs)
    assert dialog.selected_orfs() == orfs
    dialog.set_selected([])
    assert dialog.selected_orfs() == []
    dialog.set_selected([orfs[0]])
    assert dialog.selected_orfs() == [orfs[0]]
