"""Pure amendment helpers (restart candidates; the amend algorithm is added in Task 3)."""

from __future__ import annotations

from dataclasses import dataclass

__all__: list[str] = ["RestartCandidate"]


@dataclass(frozen=True)
class RestartCandidate:
    """One candidate restart construct for an amendment."""

    key: str
    label: str
    mutations: tuple[str, ...]
    status: str
    verification: str
    origin: str
    is_ancestor: bool = False
    is_parent: bool = False
    external: bool = False
    from_observed: bool = False
