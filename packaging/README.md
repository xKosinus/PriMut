# Packaging notes

PriMut is a PySide6 desktop application with two first-party packages:

- `primut` (`src/primut`) — the application: GUI, planning, persistence, export, CLI.
- `primut_plasmid_editor` (`packages/primut-plasmid-editor`) — the embedded plasmid editor package.

## PyInstaller / PyCrucible checklist

- Collect the editor package explicitly: `--collect-submodules primut_plasmid_editor` (its `model`, `io`, `view`, and `widgets` subpackages are imported lazily).
- Qt plugins: `platforms` (offscreen + xcb/wayland as needed), `xcbglintegrations` only if OpenGL rendering is used; no `QtWebEngine` is needed (the app never uses it).
- Entry point: `primut.main:main` (`primut` console script).
- Data: none required; the database defaults to `~/.primut/primut.db`.
- Smoke check after packaging: `primut --cli version` and `primut --cli check-display` must run without a GUI; `tests/test_packaging_smoke.py` covers the in-tree equivalents.
