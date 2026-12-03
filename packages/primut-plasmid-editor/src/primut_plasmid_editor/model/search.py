"""
Sequence and annotation search for the plasmid editor.

Sequence search is case-insensitive and finds overlapping matches. On a
circular sequence it also finds matches that wrap the origin, reported once
with an ``end`` beyond the sequence length. Annotation search matches the
name, notes, and qualifier values case-insensitively.
"""

from __future__ import annotations

from dataclasses import dataclass

from primut_plasmid_editor.model.document import PlasmidDocument


@dataclass(frozen=True)
class SearchMatch:
    """A search hit covering the 0-based half-open range ``start .. end - 1``."""

    start: int
    end: int
    kind: str
    label: str

    def length(self) -> int:
        """Return the number of covered positions."""
        return self.end - self.start


def find_sequence(sequence: str, query: str, circular: bool = False) -> list[SearchMatch]:
    """
    Return the matches of ``query`` in ``sequence``.

    Matching is case-insensitive and overlapping (the scan advances by one).
    An empty query yields no matches. For ``circular=True`` matches may wrap
    the origin; each start position is reported at most once and a wrapped
    match keeps its start but ends past the sequence length.
    """
    if not query:
        return []
    haystack = sequence.upper()
    needle = query.upper()
    length = len(haystack)
    if len(needle) > length:
        return []
    search_space = haystack + haystack if circular else haystack
    matches: list[SearchMatch] = []
    seen: set[int] = set()
    start = search_space.find(needle)
    while start != -1 and start < length:
        if start not in seen:
            seen.add(start)
            matches.append(SearchMatch(start=start, end=start + len(needle), kind="sequence", label=query.upper()))
        start = search_space.find(needle, start + 1)
    return matches


def _annotation_label(annotation: object) -> str:
    """Return the display label (the annotation name) for a match."""
    return str(getattr(annotation, "name", ""))


def find_annotations(document: PlasmidDocument, query: str) -> list[SearchMatch]:
    """
    Return the annotations whose name, notes, or qualifier values contain ``query``.

    Matching is case-insensitive; an empty query yields no matches.
    """
    if not query:
        return []
    needle = query.casefold()
    matches: list[SearchMatch] = []
    for annotation in document.annotations:
        haystacks = [annotation.name, annotation.notes, *annotation.qualifiers.values()]
        if any(needle in value.casefold() for value in haystacks):
            matches.append(
                SearchMatch(
                    start=annotation.start,
                    end=annotation.end,
                    kind="annotation",
                    label=_annotation_label(annotation),
                )
            )
    return matches
