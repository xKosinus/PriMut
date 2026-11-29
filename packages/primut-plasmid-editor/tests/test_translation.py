from primut_plasmid_editor.model.translation import six_frame_translation, translate_frame


def test_translate_frame() -> None:
    assert translate_frame("ATGAAATAG", 0) == "MK*"
    assert translate_frame("ATGAAATAG", 1) == "*N"
    assert translate_frame("ATGAAATAG", 2) == "EI"


def test_six_frame_translation() -> None:
    frames = six_frame_translation("ATGAAATAG")
    assert frames[0] == "MK*"
    assert frames[-1] == "LFH"
    assert set(frames) == {0, 1, 2, -1, -2, -3}
