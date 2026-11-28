from pathlib import Path

from primut_plasmid_editor.io.fasta import read_fasta, write_fasta
from primut_plasmid_editor.model.document import PlasmidDocument


def test_fasta_round_trip(tmp_path: Path) -> None:
    doc = PlasmidDocument.from_sequence("p", "atgaaatag", topology="linear")
    out = write_fasta(doc, tmp_path / "p.fa")
    reopened = read_fasta(out)
    assert reopened.sequence == "ATGAAATAG"
    assert reopened.name == "p"
    assert reopened.annotations == []
    assert reopened.topology == "linear"
