"""Tests for primut.io.primer_io."""

from __future__ import annotations

from pathlib import Path

from primut.core.primer_design import PrimerSet
from primut.io import primer_io


def _sample_primer_set() -> PrimerSet:
    return PrimerSet(
        set_id="A1B",
        depends_on=[],
        mutations=["A1B"],
        all_covered_mutations=["A1B"],
        overlap_sequence="ATGCATGC",
        overlap_tm=60.0,
        forward_primer="ATGCATGCATGC",
        reverse_primer="GCAATGCATGCA",
        forward_tm=66.0,
        reverse_tm=66.5,
        forward_length=12,
        reverse_length=12,
        overlap_length=8,
        tm_difference=0.5,
        forward_gc_content=58.3,
        forward_gc_status="optimal",
        reverse_gc_content=58.3,
        reverse_gc_status="optimal",
        overlap_gc_content=62.5,
        overlap_gc_status="acceptable",
    )


class TestPrimerIo:
    def test_json_roundtrip(self, tmp_path: Path) -> None:
        path = tmp_path / "primers.json"
        primer_io.primer_sets_to_json([_sample_primer_set()], path)
        loaded = primer_io.primer_sets_from_json(path)
        assert len(loaded) == 1
        assert loaded[0].set_id == "A1B"
        assert loaded[0].forward_primer == "ATGCATGCATGC"
        assert loaded[0].forward_gc_status == "optimal"

    def test_json_old_format(self, tmp_path: Path) -> None:
        # Old format: a plain list instead of {"primer_sets": [...]}.
        import json

        path = tmp_path / "old.json"
        path.write_text(json.dumps([_sample_primer_set().__dict__]), encoding="utf-8")  # type: ignore[attr-defined]
        loaded = primer_io.primer_sets_from_json(path)
        assert len(loaded) == 1
        assert loaded[0].set_id == "A1B"

    def test_csv_export(self, tmp_path: Path) -> None:
        path = tmp_path / "primers.csv"
        primer_io.primer_sets_to_csv([_sample_primer_set()], path)
        content = path.read_text(encoding="utf-8")
        assert "set_id" in content
        assert "A1B" in content
        assert "ATGCATGCATGC" in content

    def test_empty_roundtrip(self, tmp_path: Path) -> None:
        path = tmp_path / "empty.json"
        primer_io.primer_sets_to_json([], path)
        assert primer_io.primer_sets_from_json(path) == []
