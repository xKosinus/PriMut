"""Tests for the colony-based protocol mode and Protocol refinements."""

from __future__ import annotations

from primut.protocol_html import render_html
from primut.protocol_model import (
    Protocol,
    ProtocolMode,
    ProtocolRound,
    ProtocolStep,
    Variant,
)
from primut.protocol_pdf import render_pdf


class TestColonyMode:
    def test_mode_enum(self) -> None:
        assert ProtocolMode.STANDARD.value == "standard"
        assert ProtocolMode.COLONY_BASED.value == "colony_based"
        # StrEnum: value equality with plain strings.
        assert ProtocolMode.COLONY_BASED == "colony_based"

    def test_html_colony_note(self) -> None:
        protocol = Protocol(
            mode=ProtocolMode.COLONY_BASED.value, rounds=[ProtocolRound(1, [ProtocolStep("v1", "wt", ["A1B"])])]
        )
        html = render_html(protocol)
        assert "Colony-based" in html
        assert "Q5" in html

    def test_html_standard_note(self) -> None:
        protocol = Protocol(
            mode=ProtocolMode.STANDARD.value, rounds=[ProtocolRound(1, [ProtocolStep("v1", "wt", ["A1B"])])]
        )
        html = render_html(protocol)
        assert "Standard protocol" in html

    def test_pdf_colony_note(self) -> None:
        protocol = Protocol(
            mode=ProtocolMode.COLONY_BASED.value, rounds=[ProtocolRound(1, [ProtocolStep("v1", "wt", ["A1B"])])]
        )
        pdf = render_pdf(protocol)
        assert b"Colony-based" in pdf


class TestProtocolRefinements:
    def test_reaction_count_property(self) -> None:
        protocol = Protocol(
            rounds=[
                ProtocolRound(1, [ProtocolStep("v1", "wt", ["A1B"])]),
                ProtocolRound(2, [ProtocolStep("v2", "v1", ["C2D"]), ProtocolStep("v3", "v1", ["E3F"])]),
            ]
        )
        assert protocol.reaction_count == 3

    def test_round_summary_helper(self) -> None:
        protocol = Protocol(
            rounds=[
                ProtocolRound(1, [ProtocolStep("v1", "wt", ["A1B"])]),
                ProtocolRound(2, [ProtocolStep("v2", "v1", ["C2D"]), ProtocolStep("v3", "v1", ["E3F"])]),
            ]
        )
        assert protocol.round_summary() == {1: 1, 2: 2}

    def test_mode_default_standard(self) -> None:
        protocol = Protocol()
        assert protocol.mode == "standard"

    def test_all_variants(self) -> None:
        protocol = Protocol(all_variants=[Variant("v1", ["A1B"]), Variant("v2", ["A1B", "C2D"])])
        assert len(protocol.all_variants) == 2
