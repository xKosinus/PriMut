"""Tests for primut.io.db."""

from __future__ import annotations

from pathlib import Path

from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io.db import Variant, WildtypeSequence, get_engine, get_session


class TestEngine:
    def test_creates_file(self, tmp_path: Path) -> None:
        path = tmp_path / "sub" / "test.db"
        engine = get_engine(path)
        assert path.exists()
        assert isinstance(engine, Engine)

    def test_creates_tables(self, engine: Engine) -> None:
        with get_session(engine) as session:
            # Tables exist if we can query them.
            rows = session.exec(select(Variant)).all()
            assert rows == []

    def test_default_path_parent(self, tmp_path: Path) -> None:
        # get_engine with a nested path creates the parent directory.
        path = tmp_path / "deep" / "nested" / "test.db"
        get_engine(path)
        assert path.parent.exists()


class TestModels:
    def test_variant_fields(self, engine: Engine) -> None:
        with get_session(engine) as session:
            variant = Variant(label="v1", mutations="A1B", dna="ATGAAATAG", wt_label="wt1")
            session.add(variant)
            session.flush()
            assert variant.label == "v1"
            assert variant.created_at is not None

    def test_wt_fields(self, engine: Engine) -> None:
        with get_session(engine) as session:
            wt = WildtypeSequence(name="wt1", dna="ATGAAATAG", protein="MK*")
            session.add(wt)
            session.flush()
            assert wt.name == "wt1"
            assert wt.protein == "MK*"


class TestGetSession:
    def test_commits_on_success(self, engine: Engine) -> None:
        with get_session(engine) as session:
            session.add(Variant(label="committed", mutations="A1B"))
        with get_session(engine) as session:
            assert session.exec(select(Variant).where(Variant.label == "committed")).first() is not None

    def test_rolls_back_on_error(self, engine: Engine) -> None:
        from sqlmodel import select as _select

        try:
            with get_session(engine) as session:
                session.add(Variant(label="rolled_back", mutations="A1B"))
                raise RuntimeError("forced failure")
        except RuntimeError:
            pass
        with get_session(engine) as session:
            assert session.exec(_select(Variant).where(Variant.label == "rolled_back")).first() is None
