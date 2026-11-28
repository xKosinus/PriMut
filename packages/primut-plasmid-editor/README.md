# primut-plasmid-editor

A standalone Qt6 (PySide6) plasmid editor for PriMut.

## Design constraints

- **Standalone package.** This is a member of the PriMut `uv` workspace, but it
  must not import the `primut` package or SQLModel. All of its domain types and
  persistence stay inside this package so it can be built and tested in
  isolation.
- **No PriMut/SQLModel imports.** The editor does not depend on the main PriMut
  application or its database layer.
- **OVE inspiration.** The map drawing and interaction model are inspired by
  the Open Vector Editor (OVE, https://ove.org), which is distributed under
  the MIT license. This project is an independent implementation; no OVE code
  is copied.
- **Phase 1 scope.** Phase 1 delivers only the foundation: this package
  scaffold plus the workspace and test wiring. Model and view code arrive in
  later tasks.

## Development

Tests run headlessly via the `qapp` fixture in `tests/conftest.py`, which sets
`QT_QPA_PLATFORM=offscreen`. The `libGL`/X11 runtime libraries must be
installed (they are on the development machine).

Headless test command:

```bash
uv run pytest packages/primut-plasmid-editor/tests -q
```
