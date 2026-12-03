"""Selection gesture and context-request tests."""

from __future__ import annotations

from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.view.interaction import SelectionGestureMixin


def _record_context(received: list[tuple[object, object]]) -> object:
    """Return a context recorder that appends ``(position, point)`` pairs."""

    def record(position: object, point: object) -> None:
        received.append((position, point))

    return record


class _Probe(SelectionGestureMixin):
    def __init__(self) -> None:
        super().__init__()
        self.emitted: list[object] = []

    def _emit_gesture(self, selection: Selection | None) -> None:
        super()._emit_gesture(selection)
        self.emitted.append(selection)


def test_click_selects_zero_length() -> None:
    probe = _Probe()
    probe.press(10, anchor=None, shift=False, extend=False)
    probe.release()
    assert probe.emitted == [Selection(10, 10)]


def test_shift_click_extends_from_anchor() -> None:
    probe = _Probe()
    probe.press(10, anchor=None, shift=False, extend=False)
    probe.release()
    probe.press(30, anchor=10, shift=True, extend=True)
    probe.release()
    assert probe.emitted[-1] == Selection(10, 30)


def test_shift_click_backwards_keeps_drag_order() -> None:
    probe = _Probe()
    probe.press(40, anchor=None, shift=False, extend=False)
    probe.press(15, anchor=40, shift=True, extend=True)
    assert probe.emitted[-1] == Selection(40, 15)


def test_drag_extends_from_press_anchor() -> None:
    probe = _Probe()
    probe.press(10, anchor=None, shift=False, extend=False)
    probe.drag(25)
    probe.drag(50)
    probe.release()
    assert probe.emitted[-1] == Selection(10, 50)


def test_escape_clears() -> None:
    probe = _Probe()
    probe.press(5, anchor=None, shift=False, extend=False)
    probe.release()
    probe.clear()
    assert probe.emitted[-1] is None


def test_selection_anchor_tracks_last_click() -> None:
    probe = _Probe()
    probe.press(10, anchor=None, shift=False, extend=False)
    assert probe.anchor == 10
    probe.press(30, anchor=10, shift=True, extend=True)
    assert probe.anchor == 10


def test_context_request_passes_position_and_point() -> None:
    probe = _Probe()
    received: list[tuple[object, object]] = []

    probe._emit_context = _record_context(received)  # type: ignore[assignment]
    probe.request_context(42, (5, 6))
    assert received == [(42, (5, 6))]
