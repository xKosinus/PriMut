"""Collision-aware label layout tests."""

from __future__ import annotations

from primut_plasmid_editor.render.labels import LabelRequest, layout_labels


def _boxes(
    requests: list[LabelRequest], placed: dict[int, tuple[float, float]], advance: float
) -> list[tuple[float, float, float, float]]:
    result = []
    for index, (x, y) in placed.items():
        width = len(requests[index].text) * advance + 4.0
        result.append((x, y, width, 14.0))
    return result


def test_labels_do_not_overlap() -> None:
    requests = [LabelRequest("AAAA", 100, 100, 1), LabelRequest("BBBB", 100, 100, 2)]
    placed = layout_labels(requests, bounds=(400, 400), advance=8.0)
    boxes = _boxes(requests, placed, 8.0)
    assert len(boxes) == 2
    for i, (x1, y1, w1, h1) in enumerate(boxes):
        for x2, y2, w2, h2 in boxes[i + 1 :]:
            overlap = not (x1 + w1 <= x2 or x2 + w2 <= x1 or y1 + h1 <= y2 or y2 + h2 <= y1)
            assert not overlap


def test_labels_are_culled_when_no_room() -> None:
    requests = [LabelRequest(f"L{i}", 0, 0, 1) for i in range(50)]
    placed = layout_labels(requests, bounds=(40, 40), advance=8.0)
    assert len(placed) < len(requests)


def test_labels_stay_inside_bounds() -> None:
    requests = [LabelRequest("wide-label", 395, 5, 1), LabelRequest("edge", 2, 398, 1)]
    placed = layout_labels(requests, bounds=(400, 400), advance=8.0)
    for index, (x, y) in placed.items():
        width = len(requests[index].text) * 8.0 + 4.0
        assert x >= 0
        assert x + width <= 400
        assert y >= 0
        assert y + 14 <= 400


def test_higher_priority_wins_the_anchor_slot() -> None:
    requests = [LabelRequest("low", 100, 100, 9), LabelRequest("high", 100, 100, 0)]
    placed = layout_labels(requests, bounds=(400, 400), advance=8.0)
    assert placed[1] == (100, 100 - 14.0 / 2)  # anchor slot, vertically centred
    assert placed[0] != placed[1]


def test_empty_requests() -> None:
    assert layout_labels([], bounds=(100, 100), advance=8.0) == {}
