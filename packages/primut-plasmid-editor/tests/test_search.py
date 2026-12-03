from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.search import SearchMatch, find_annotations, find_sequence


def test_find_sequence_overlapping_and_circular() -> None:
    assert [m.start for m in find_sequence("AAAA", "AA")] == [0, 1, 2]
    assert SearchMatch(start=3, end=5, kind="sequence", label="AA") in find_sequence("AAAA", "AA", circular=True)


def test_find_sequence_is_case_insensitive() -> None:
    matches = find_sequence("ATGCatgc", "ATGC")
    assert [m.start for m in matches] == [0, 4]


def test_find_sequence_empty_query_returns_nothing() -> None:
    assert find_sequence("ATGC", "") == []


def test_find_sequence_circular_does_not_exceed_sequence_length() -> None:
    # A query longer than the sequence can never match.
    assert find_sequence("ATGC", "ATGCATGC", circular=True) == []
    # A wrap-spanning match is reported once (start 3, end 5).
    matches = find_sequence("ATGC", "GCA", circular=True)
    assert SearchMatch(start=2, end=5, kind="sequence", label="GCA") in matches


def test_find_annotations() -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 20).add_annotation(
        Annotation(id="f", name="GFP", kind="feature", segments=[Segment(2, 8)])
    )
    matches = find_annotations(doc, "gfp")
    assert matches[0].start == 2
    assert matches[0].label == "GFP"


def test_find_annotations_matches_notes_and_qualifiers() -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 20).add_annotation(
        Annotation(id="f", name="GFP", segments=[Segment(2, 8)], notes="green reporter", qualifiers={"gene": "abc"})
    )
    assert find_annotations(doc, "reporter")[0].label == "GFP"
    assert find_annotations(doc, "abc")[0].label == "GFP"
    assert find_annotations(doc, "zzz") == []
