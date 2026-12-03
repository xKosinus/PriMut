"""Pure row layout for the sequence view."""

from __future__ import annotations

import math

from primut_plasmid_editor.render.sequence_layout import BASES_PER_ROW_CHOICES, SequenceLayout


def test_rows_and_total_height() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    assert layout.rows(10_000) == 167
    assert layout.rows(0) == 1
    assert layout.total_height(10_000) == 167 * 18


def test_total_height_accounts_for_translation_rows() -> None:
    plain = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    translated = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=2, translation_height=14)
    assert translated.total_height(600) == plain.total_height(600) + 10 * 2 * 14


def test_visible_rows_only_cover_window() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    assert layout.visible_rows(scroll_y=0, height=180, length=10_000) == (0, 10)
    assert layout.visible_rows(scroll_y=1800, height=180, length=10_000) == (100, 110)


def test_visible_rows_include_partially_visible_rows() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    assert layout.visible_rows(scroll_y=9, height=18, length=600) == (0, 2)


def test_visible_rows_clamp_to_content() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    assert layout.visible_rows(scroll_y=10_000, height=180, length=600) == (9, 10)


def test_row_for_position_and_row_top() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    assert layout.row_for_position(0) == 0
    assert layout.row_for_position(60) == 1
    assert layout.row_top(2) == 40


def test_position_for_is_scroll_aware() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0, left=8.0, top=4.0)
    # Second row, column 0, scrolled by one row.
    assert layout.position_for(x=8.0, y=4.0, scroll_y=18.0, length=600) == 60


def test_position_for_clamps_to_sequence() -> None:
    layout = SequenceLayout(bases_per_row=60, row_height=18, translation_rows=0)
    assert layout.position_for(x=-100.0, y=-100.0, scroll_y=0.0, length=600) == 0
    assert layout.position_for(x=10_000.0, y=10_000.0, scroll_y=0.0, length=600) == 599


def test_bases_per_row_choices() -> None:
    assert BASES_PER_ROW_CHOICES == (60, 120, 240)
    layout = SequenceLayout(bases_per_row=120, row_height=18, translation_rows=0)
    assert layout.rows(600) == math.ceil(600 / 120)
