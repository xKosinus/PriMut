from primut_plasmid_editor.model.translation import (
    six_frame_translation,
    translate_frame,
    translation_row_entries,
)


def test_translate_frame() -> None:
    assert translate_frame("ATGAAATAG", 0) == "MK*"
    assert translate_frame("ATGAAATAG", 1) == "*N"
    assert translate_frame("ATGAAATAG", 2) == "EI"


def test_six_frame_translation() -> None:
    frames = six_frame_translation("ATGAAATAG")
    assert frames[0] == "MK*"
    assert frames[-1] == "LFH"
    assert set(frames) == {0, 1, 2, -1, -2, -3}


def test_translation_row_entries_frame_zero() -> None:
    assert translation_row_entries("ATGAAATAG", 0, 0) == [(0, "M"), (3, "K"), (6, "*")]


def test_translation_row_entries_frames_one_and_two() -> None:
    assert translation_row_entries("ATGAAATAG", 1, 0) == [(1, "*"), (4, "N")]
    assert translation_row_entries("ATGAAATAG", 2, 0) == [(2, "E"), (5, "I")]


def test_translation_row_entries_negative_frame() -> None:
    assert translation_row_entries("ATGAAATAG", -1, 0) == [(0, "H"), (3, "F"), (6, "L")]


def test_translation_row_entries_row_break_with_frame_offset() -> None:
    sequence = "ATGAAATAG" * 14
    assert len(sequence) == 126
    entries = translation_row_entries(sequence, 1, 60)
    # First codon starting in [60, 120) in frame 1 begins at base 61.
    assert entries[0] == (1, translate_frame(sequence, 1)[20])
    row_zero = translation_row_entries(sequence, 1, 0)
    # Row 0 holds codons starting at 1, 4, ..., 58 (20 entries); row 1 continues at 61.
    assert len(row_zero) == 20
    assert entries[0][0] == row_zero[-1][0] + 3 - 60
