"""Smoke tests for the standalone plasmid-editor package."""

from __future__ import annotations

import primut_plasmid_editor


def test_package_version() -> None:
    assert primut_plasmid_editor.__version__ == "0.1.0"
