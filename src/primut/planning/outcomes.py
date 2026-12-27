"""
Pure outcome evaluation for a recorded plan step.

:func:`evaluate_outcome` turns the user's per-mutation observation of a step
into the step status, the child variant status/verification, an optional
salvage mutation set, and warnings. :func:`round_status` derives the status of
one round from its steps. No Qt, no database.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from primut.core.mutation import natural_sort_key, parse_mutation
from primut.planning.model import PlanWarning

#: The outcome values accepted by :func:`evaluate_outcome`.
OUTCOMES: tuple[str, ...] = ("achieved", "partial", "failed", "skipped")


@dataclass(frozen=True)
class OutcomeInput:
    """What the user observed for one plan step."""

    outcome: str
    intended: tuple[str, ...]
    observed: tuple[str, ...]
    unexpected: tuple[str, ...] = ()
    sequence_verified: bool = False


@dataclass(frozen=True)
class OutcomeResult:
    """The evaluated effect of an outcome on the step, child variant, and salvage."""

    step_status: str
    child_status: str
    child_verification: str
    salvage_mutations: tuple[str, ...] = ()
    unexpected: tuple[str, ...] = ()
    warnings: tuple[PlanWarning, ...] = ()


def _canonical(mutations: Sequence[str]) -> tuple[str, ...]:
    """Return position-sorted, deduplicated, parsed-and-rendered mutation strings."""
    cleaned = [parse_mutation(m) for m in (m.strip() for m in mutations) if m and m.strip()]
    rendered = {f"{aa}{pos}{new}" for aa, pos, new in cleaned}
    return tuple(sorted(rendered, key=natural_sort_key))


def evaluate_outcome(inp: OutcomeInput) -> OutcomeResult:
    """
    Evaluate a step outcome against its intended mutations.

    :param inp: the outcome input (outcome, intended, observed, unexpected, verified).
    :return: the :class:`OutcomeResult`.
    :raises ValueError: for an invalid outcome or an observation inconsistent
        with the outcome (e.g. achieved without all intended mutations observed).
    """
    if inp.outcome not in OUTCOMES:
        msg = f"invalid outcome {inp.outcome!r}; expected one of {OUTCOMES}"
        raise ValueError(msg)
    intended = _canonical(inp.intended)
    intended_set = set(intended)
    observed = _canonical(inp.observed)
    unexpected = list(_canonical(inp.unexpected))
    warnings: list[PlanWarning] = []
    observed_outside = [m for m in observed if m not in intended_set]
    if observed_outside:
        warnings.append(
            PlanWarning(
                code="observed_not_intended",
                message=f"observed mutations not intended for this step: {', '.join(observed_outside)}",
                subject="",
            )
        )
        unexpected = sorted(set(unexpected) | set(observed_outside), key=natural_sort_key)
        observed = tuple(m for m in observed if m in intended_set)
    if unexpected:
        warnings.append(
            PlanWarning(
                code="unexpected_mutations",
                message=f"unexpected mutations observed: {', '.join(unexpected)}",
                subject="",
            )
        )
    unexpected_tuple = tuple(unexpected)
    if inp.outcome == "achieved":
        provided_observed = any(str(m).strip() for m in inp.observed)
        effective_observed = observed if provided_observed else intended
        if set(effective_observed) != intended_set:
            msg = "achieved requires all intended mutations observed"
            raise ValueError(msg)
        child_status = "verified" if inp.sequence_verified else "achieved"
        child_verification = "sequenced" if inp.sequence_verified else "none"
        return OutcomeResult(
            step_status="achieved",
            child_status=child_status,
            child_verification=child_verification,
            salvage_mutations=(),
            unexpected=unexpected_tuple,
            warnings=tuple(warnings),
        )
    if inp.outcome == "partial":
        observed_set = set(observed)
        if observed_set == intended_set and not unexpected_tuple:
            msg = "partial outcome must leave at least one intended mutation absent or list unexpected mutations"
            raise ValueError(msg)
        if not observed and not unexpected_tuple:
            msg = "partial outcome requires at least one observed or unexpected mutation"
            raise ValueError(msg)
        # The clone exists physically: it is kept with the failed mutations removed.
        salvage = tuple(sorted(observed_set | set(unexpected_tuple), key=natural_sort_key))
        if not inp.sequence_verified:
            warnings.append(
                PlanWarning(
                    code="partial_not_sequenced",
                    message="partial outcome is not sequenced; the salvage construct is stored unverified",
                    subject="",
                )
            )
        return OutcomeResult(
            step_status="partial",
            child_status="planned",
            child_verification="none",
            salvage_mutations=salvage,
            unexpected=unexpected_tuple,
            warnings=tuple(warnings),
        )
    if inp.outcome == "failed":
        if observed:
            msg = "failed outcome must not list observed mutations"
            raise ValueError(msg)
        return OutcomeResult(
            step_status="failed",
            child_status="planned",
            child_verification="none",
            unexpected=unexpected_tuple,
            warnings=tuple(warnings),
        )
    # skipped
    return OutcomeResult(
        step_status="skipped",
        child_status="planned",
        child_verification="none",
        unexpected=unexpected_tuple,
        warnings=tuple(warnings),
    )


def salvage_available(result: OutcomeResult) -> bool:
    """Return ``True`` when the outcome offers a salvage construct (sequenced partial)."""
    return bool(result.salvage_mutations)


def round_status(step_statuses: Sequence[str]) -> str:
    """
    Derive the status of a round from its step statuses.

    :param step_statuses: the statuses of the round's steps.
    :return: ``completed``, ``partially_completed``, ``failed``, ``running`` or ``planned``.
    """
    statuses = list(step_statuses)
    if not statuses:
        return "planned"
    done = [s for s in statuses if s in ("achieved", "satisfied")]
    bad = [s for s in statuses if s in ("failed", "partial")]
    if len(done) == len(statuses):
        return "completed"
    if bad and done:
        return "partially_completed"
    if bad and len(bad) == len(statuses):
        return "failed"
    if any(s == "running" for s in statuses):
        return "running"
    return "planned"


__all__ = ["OUTCOMES", "OutcomeInput", "OutcomeResult", "evaluate_outcome", "round_status", "salvage_available"]


@dataclass(frozen=True)
class PathStep:
    """One step on the way from the root to a signed variant."""

    step_id: int
    added: tuple[str, ...]
    """Mutations introduced by this step."""
    child: tuple[str, ...]
    """Full mutation set of the planned child variant."""


@dataclass(frozen=True)
class TracedStep:
    """What a failed-mutation selection means for one step of the path."""

    step_id: int
    status: str
    """
    Judged on the whole variant: ``achieved`` (no failed mutation), ``partial`` (some failed, some achieved)
    or ``failed`` (every mutation of the variant failed).
    """
    observed: tuple[str, ...]
    """The mutations this step introduced that are present."""
    actual: tuple[str, ...]
    """The full mutation set of the clone that really exists after this step."""
    planned: tuple[str, ...]
    """The full mutation set that was planned for this step's child."""
    gained: bool = False
    """Whether this step produced a clone different from the one before it (a new construct)."""


def trace_failed_mutations(
    path: Sequence[PathStep],
    failed: Sequence[str],
    base: Sequence[str] = (),
) -> list[TracedStep]:
    """
    Assign failed mutations to the steps that introduced them and carry them down the path.

    Only the final variant is sequenced, so the intermediate clones are reconstructed: a
    mutation that failed in step *k* is missing from every later clone too, and every other
    mutation counts as achieved.

    :param path: the steps from the root to the signed variant, in build order.
    :param failed: the mutations that failed.
    :param base: the mutations of the construct the first step starts from (empty for WT).
    :return: one :class:`TracedStep` per path step.
    :raises ValueError: if a failed mutation was not introduced on this path.
    """
    failed_set = set(_canonical(failed))
    introduced = {m for step in path for m in _canonical(step.added)}
    unknown = sorted(failed_set - introduced, key=natural_sort_key)
    if unknown:
        msg = f"failed mutations not introduced by this path: {', '.join(unknown)}"
        raise ValueError(msg)
    previous = set(_canonical(base))
    traced: list[TracedStep] = []
    for step in path:
        planned = set(_canonical(step.child))
        actual = planned - failed_set
        if not planned & failed_set:
            status = "achieved"
        elif not actual:
            status = "failed"
        else:
            status = "partial"
        observed = tuple(sorted(set(_canonical(step.added)) - failed_set, key=natural_sort_key))
        traced.append(
            TracedStep(
                step_id=step.step_id,
                status=status,
                observed=observed,
                actual=tuple(sorted(actual, key=natural_sort_key)),
                planned=tuple(sorted(planned, key=natural_sort_key)),
                gained=actual != previous,
            )
        )
        previous = actual
    return traced
