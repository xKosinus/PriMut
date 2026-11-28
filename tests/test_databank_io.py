"""Tests for primut.io.databank_io."""

from __future__ import annotations

from sqlalchemy.engine import Engine

from primut.io import databank_io


class TestDatabank:
    def test_add_and_load(self, engine: Engine) -> None:
        databank_io.add_variant(engine, "3FCR-4M-01", "N123G,L58A")
        databank = databank_io.load_databank(engine)
        # v2 canonicalizes mutations by position (Task 5).
        assert databank["3FCR-4M-01"] == "L58A,N123G"

    def test_get_variant(self, engine: Engine) -> None:
        databank_io.add_variant(engine, "v1", "A1B")
        variant = databank_io.get_variant(engine, "v1")
        assert variant is not None
        assert variant.mutations == "A1B"
        assert databank_io.get_variant(engine, "missing") is None

    def test_search(self, engine: Engine) -> None:
        databank_io.add_variant(engine, "3FCR-4M-01", "N123G")
        databank_io.add_variant(engine, "3FCR-4M-02", "L58A")
        databank_io.add_variant(engine, "other-01", "X1Y")
        results = databank_io.search_variants(engine, "3FCR")
        assert len(results) == 2

    def test_search_by_count(self, engine: Engine) -> None:
        databank_io.add_variant(engine, "v1", "A1B")
        databank_io.add_variant(engine, "v2", "A1B,C2D")
        results = databank_io.search_variants(engine, "", mutation_count=2)
        assert len(results) == 1
        assert results[0].label == "v2"

    def test_update(self, engine: Engine) -> None:
        databank_io.add_variant(engine, "v1", "A1B")
        updated = databank_io.update_variant(engine, "v1", mutations="C2D")
        assert updated is not None
        assert updated.mutations == "C2D"
        assert databank_io.update_variant(engine, "missing", mutations="X") is None

    def test_delete(self, engine: Engine) -> None:
        databank_io.add_variant(engine, "v1", "A1B")
        databank_io.add_variant(engine, "v2", "C2D")
        deleted = databank_io.delete_variants(engine, ["v1"])
        assert deleted == 1
        assert databank_io.get_variant(engine, "v1") is None
        assert databank_io.get_variant(engine, "v2") is not None

    def test_undo(self, engine: Engine) -> None:
        databank_io.add_variant(engine, "v1", "A1B")
        databank_io.push_undo(engine, {"v1": "A1B", "v2": "C2D"})
        state = databank_io.apply_undo(engine)
        assert state == {"v1": "A1B", "v2": "C2D"}
        assert databank_io.get_variant(engine, "v2") is not None

    def test_undo_empty_stack(self, engine: Engine) -> None:
        assert databank_io.apply_undo(engine) is None
