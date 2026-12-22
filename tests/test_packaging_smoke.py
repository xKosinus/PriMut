"""Packaging smoke checks: CLI entry point, Qt-free imports, packaging notes."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_cli_version_subprocess() -> None:
    result = subprocess.run([sys.executable, "-m", "primut", "--cli", "version"], capture_output=True, text=True)
    assert result.returncode == 0
    assert result.stdout.strip()


def test_pure_modules_import_without_qt() -> None:
    code = "import primut.planning, primut.export, primut.plan_export, primut_plasmid_editor; print('ok')"
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=False)  # noqa: S603
    assert result.returncode == 0, result.stderr


def test_packaging_readme_exists() -> None:
    readme = ROOT / "packaging" / "README.md"
    assert readme.exists()
    assert "primut_plasmid_editor" in readme.read_text(encoding="utf-8")
