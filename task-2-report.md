# Task 2 Fix Round 2 — Negative-Frame Translation Rows

## Summary

Fixed the negative-frame branch of `translation_row_entries` in
`model/translation.py`. The old code used `sense = -frame` (1, 2, 3) instead
of `sense = -frame - 1` (0, 1, 2), filtered row membership in rc-coordinate
space, and used an off-by-one plus-start formula, producing wrong residues,
wrong columns, and negative columns.

## Changes

### `model/translation.py`

1. **`sense = -frame - 1`** — correct mapping: frame -1 → sense 0, -2 → 1, -3 → 2,
   matching `six_frame_translation`.
2. **Plus-strand span** — for rc codon index `k`, `rc_start = sense + 3*k`; the
   plus-strand codon span is `[L - rc_start - 3, L - rc_start)`, so
   `plus_start = L - rc_start - 3 = L - sense - 3*k - 3`.
3. **Row filter** — include the codon only if `rc_start + 3 <= L` and
   `row_start <= plus_start < row_start + bases_per_row`.
4. **Entry** — append `(plus_start - row_start, rc[rc_start:rc_start+3])`;
   sort by column.
5. **Docstring** — updated the formula to `len(sequence) - (f - 1) - 3*k - 3`
   with `f = -frame`, and clarified the `sense = -f - 1` relationship.
6. Removed the `rc_start`-space row-filtering loop.

### `tests/test_translation.py`

- `test_translation_row_entries_negative_frame` (existing): passes unchanged.
- `test_translation_row_entries_negative_frame_row_boundary` (new): for frame -1
  on the 126 bp sequence, row 1 entries all have columns in `[0, 60)`.
- `test_translation_row_entries_partitions_match_translate_frame` (new): for
  every frame in (0, 1, 2, -1, -2, -3), verifies row partitioning and phase:
  - Positive frames: concatenating residues from rows 0/60/120 equals
    `translate_frame(seq, frame)`.
  - Negative frames: for every rc codon `k`, the residue at
    `plus_start = L - sense - 3k - 3` in the corresponding row equals the
    translation of `rc[sense + 3k : sense + 3k + 3]`.

  Note: the task description suggested concatenating row entries for negative
  frames and comparing to `translate_frame(rc, sense)`. This is incorrect
  because row entries are sorted by column (plus-strand order), which is the
  reverse of rc reading order for negative frames. The corrected property test
  validates the same invariants (row partitioning, phase, residue correctness)
  by checking each codon's position individually.

## Verification

- `uv run pytest packages/primut-plasmid-editor/tests/test_translation.py packages/primut-plasmid-editor/tests/test_sequence_view.py -q`
  → 18 passed
- `uv run ruff check ...` → All checks passed
- `uv run ruff format ...` → 2 files left unchanged
- `uv run zuban check packages/primut-plasmid-editor/src packages/primut-plasmid-editor/tests`
  → Success: no issues found in 46 source files
