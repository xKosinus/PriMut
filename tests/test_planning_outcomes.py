"""Tests for pure outcome evaluation and round status."""

from __future__ import annotations

import pytest


def test_achieved_sets_child_achieved() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    result = evaluate_outcome(OutcomeInput("achieved", ("K2N",), ("K2N",)))
    assert result.step_status == "achieved"
    assert result.child_status == "achieved"
    assert result.child_verification == "none"
    assert result.salvage_mutations == ()
    assert result.warnings == ()


def test_achieved_sequenced_sets_verified() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    result = evaluate_outcome(OutcomeInput("achieved", ("K2N",), ("K2N",), sequence_verified=True))
    assert result.child_status == "verified"
    assert result.child_verification == "sequenced"


def test_achieved_with_empty_observed_assumes_all_intended() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    result = evaluate_outcome(OutcomeInput("achieved", ("K2N", "M4G"), ()))
    assert result.step_status == "achieved"
    assert result.child_status == "achieved"


def test_achieved_requires_all_intended_observed() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    with pytest.raises(ValueError, match="achieved requires"):
        evaluate_outcome(OutcomeInput("achieved", ("K2N",), ("M4G",)))


def test_partial_not_sequenced_still_offers_salvage_with_warning() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome, salvage_available

    result = evaluate_outcome(OutcomeInput("partial", ("K2N", "M4G"), ("K2N",)))
    assert result.step_status == "partial"
    assert result.child_status == "planned"
    assert result.child_verification == "none"
    assert result.salvage_mutations == ("K2N",)  # the clone exists, only without the failed mutation
    assert any(w.code == "partial_not_sequenced" for w in result.warnings)
    assert salvage_available(result) is True


def test_partial_sequenced_salvage_available() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome, salvage_available

    result = evaluate_outcome(OutcomeInput("partial", ("K2N", "M4G"), ("K2N",), sequence_verified=True))
    assert result.salvage_mutations == ("K2N",)
    assert salvage_available(result) is True
    assert not any(w.code == "partial_not_sequenced" for w in result.warnings)


def test_partial_with_unexpected_in_salvage_and_warning() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    result = evaluate_outcome(
        OutcomeInput("partial", ("K2N", "M4G"), ("K2N",), unexpected=("R5A",), sequence_verified=True)
    )
    assert result.salvage_mutations == ("K2N", "R5A")
    assert result.unexpected == ("R5A",)
    assert any(w.code == "unexpected_mutations" for w in result.warnings)


def test_observed_not_intended_moves_to_unexpected() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    result = evaluate_outcome(OutcomeInput("partial", ("K2N", "M4G"), ("K2N", "R5A"), sequence_verified=True))
    assert result.unexpected == ("R5A",)
    assert any(w.code == "observed_not_intended" for w in result.warnings)
    assert result.salvage_mutations == ("K2N", "R5A")


def test_partial_with_all_intended_raises() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    with pytest.raises(ValueError):
        evaluate_outcome(OutcomeInput("partial", ("K2N",), ("K2N",)))


def test_achieved_with_unexpected_warns() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    result = evaluate_outcome(OutcomeInput("achieved", ("K2N",), ("K2N",), unexpected=("R5A",), sequence_verified=True))
    assert result.child_status == "verified"
    assert result.unexpected == ("R5A",)
    assert any(w.code == "unexpected_mutations" for w in result.warnings)


def test_failed_with_observed_raises() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    with pytest.raises(ValueError):
        evaluate_outcome(OutcomeInput("failed", ("K2N",), ("K2N",)))


def test_failed_and_skipped() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    failed = evaluate_outcome(OutcomeInput("failed", ("K2N",), ()))
    assert failed.step_status == "failed"
    assert failed.child_status == "planned"
    skipped = evaluate_outcome(OutcomeInput("skipped", ("K2N",), ()))
    assert skipped.step_status == "skipped"
    assert skipped.child_status == "planned"


def test_invalid_outcome_raises() -> None:
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    with pytest.raises(ValueError, match="invalid outcome"):
        evaluate_outcome(OutcomeInput("done", ("K2N",), ()))


@pytest.mark.parametrize(
    ("statuses", "expected"),
    [
        (["achieved", "satisfied"], "completed"),
        (["achieved", "failed"], "partially_completed"),
        (["failed", "partial"], "failed"),
        (["planned", "achieved"], "planned"),
        ([], "planned"),
        (["running", "planned"], "running"),
    ],
)
def test_round_status(statuses: list[str], expected: str) -> None:
    from primut.planning.outcomes import round_status

    assert round_status(statuses) == expected
