from pathlib import Path

from primut_plasmid_editor.io.native_json import read_native, write_native
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument


def test_native_json_is_lossless(tmp_path: Path) -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAG").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(1, 4)], strand=-1)
    )
    out = write_native(doc, tmp_path / "p.primut.json")
    reopened = read_native(out)
    assert reopened == doc
