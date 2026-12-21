"""Shared pytest fixtures for the PriMut test suite."""

from __future__ import annotations

import os
from pathlib import Path

import pytest
from sqlalchemy.engine import Engine

from primut.core.sequence import GENETIC_CODE
from primut.io.db import get_engine


def pytest_configure() -> None:
    """Force Qt onto the offscreen platform so GUI tests run headless."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def _make_template(flank: str = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG") -> str:
    """Build a valid template: flank + ATG + sense codons + stop + flank."""
    sense = ["AAG", "CTT", "CTA", "CGA", "GTT", "GAG", "AGC"]
    cds = "ATG" + "".join(sense) + "TAA"
    return flank + cds + flank


@pytest.fixture(scope="session")
def template_dna() -> str:
    """A valid WT template sequence (30 bp flanks + CDS + stop)."""
    return _make_template()


@pytest.fixture
def engine(tmp_path: Path) -> Engine:
    """A fresh SQLite engine (isolated per test)."""
    return get_engine(tmp_path / "test.db")


@pytest.fixture
def sample_mutations() -> list[str]:
    """A small list of mutation strings for the session template."""
    return ["K2N", "L3A"]


def codon_at(template: str, position: int, flank_size: int = 30) -> str:
    """Return the codon at a 1-based coding position."""
    start = (position - 1 + flank_size // 3) * 3
    return template[start : start + 3]


def aa_at(template: str, position: int, flank_size: int = 30) -> str:
    """Return the wild-type amino acid at a 1-based coding position."""
    return GENETIC_CODE.get(codon_at(template, position, flank_size), "X")


@pytest.fixture(scope="session")
def qapp():
    """Create (or reuse) a single offscreen QApplication for GUI tests."""
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


@pytest.fixture
def app_instance(qapp, tmp_path: Path):
    """Create a MutagenesisApp with an isolated temp config and database."""
    from primut.core.config import ConfigManager
    from primut.gui.app import MutagenesisApp

    window = MutagenesisApp()
    # The constructor dispatched startup() against the default engine; drop
    # the startup wizard and re-dispatch against the isolated database.
    window.close_new_plan_wizards()
    window.config_manager = ConfigManager(tmp_path / "config")
    window.engine = get_engine(tmp_path / "primut.db")
    window.show_frame("DashboardPage")
    yield window
    window.close_new_plan_wizards()
    window.close()
    window.deleteLater()
