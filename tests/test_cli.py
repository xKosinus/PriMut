"""Tests for the PriMut CLI (``primut --cli ...``) — parser basics (plan commands tested in Task 4)."""

from __future__ import annotations

from primut.main import build_parser, main


class TestParser:
    def test_build_parser(self) -> None:
        parser = build_parser()
        assert parser is not None

    def test_no_cli_command_returns_1(self) -> None:
        # ``primut --cli`` with no subcommand prints help and returns 1.
        assert main(["--cli"]) == 1
