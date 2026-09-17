# PriMut GUI — Manual Test Checklist

This checklist covers the behaviours that are hard to assert in automated tests
(layout, rendering, interactivity). Run it after a GUI change or before a release.
Automated coverage lives in `tests/` (run with `uv run pytest`).

Run the GUI with `primut` (or `python -m primut`). Each item should be verified
on **both** a large screen (e.g. 1920×1080) and a small one (e.g. 1024×768 or a
narrowed window).

## 1. Launch & display

- [ ] `primut` opens the window on the **Home (Selection) page**.
- [ ] On a headless host, `primut` does not crash; it reports a clear display
      diagnostic. `primut --cli check-display` prints the same diagnosis.
- [ ] The window opens at a sensible default size (1280×780) and can be resized
      down to the minimum (820×560) without layout breaking.

## 2. Layout & responsiveness

- [ ] The **sidebar is on the left** and the main content fills the rest of the
      window (no empty void on the right).
- [ ] Resizing the window live reflows: content stretches, nothing overlaps.
- [ ] The intro text under "Welcome to PriMut" and the footer are **fully
      readable** at the default width and at the minimum width (no clipping).
- [ ] At a higher display DPI (e.g. a 4K monitor or OS scaling), fonts and paddings
      scale up and nothing is cut off.
- [ ] The sidebar width scales with resolution and stays readable.

## 3. Navigation

- [ ] Clicking each sidebar entry (Home, User Input, Variant Databank, Protocol
      Results, Primer, SLiCE Designer, Settings) switches to the correct page.
- [ ] The **three clickable strategy diagrams** on the Home page jump to the
      matching module: primer diagram → Primer page, build-order diagram → User
      Input page, SLiCE diagram → SLiCE Designer page.
- [ ] The currently active page is visually indicated in the sidebar.

## 4. Primer page

- [ ] Pasting a sequence + mutations and clicking **Design Primers** produces a
      forward/reverse pair per mutation, with Tm and length shown.
- [ ] The result is shown both as an **SVG diagram** and as a table.
- [ ] Changing the flanking length and re-designing updates the primers.
- [ ] Export (CSV / JSON) writes files to the chosen location.
- [ ] Empty input shows a helpful message (no traceback).

## 5. SLiCE Designer page

- [ ] The **Min Tm and Max Tm controls are horizontal sliders** with live value
      labels (e.g. "55 °C").
- [ ] Dragging a slider updates its label immediately.
- [ ] The range is **never inverted**: dragging Min above Max clamps Max up (and
      vice-versa).
- [ ] **Design Primers** produces assembly primers with overlapping ends.
- [ ] **Validate Assembly** reports "OK — no issues" for a valid fragment.
- [ ] **Clear All** resets the sliders to their defaults (55 / 65 °C).

## 6. Build order / protocol

- [ ] Planning a set of variants shows a reaction / round summary (e.g. "46
      reactions across 1 round(s)").
- [ ] Shared mutations are **reused**: a variant that shares mutations with an
      existing construct does not re-introduce them.
- [ ] Two variants that share **no** mutations each get their own reaction from
      the wild type (they are never merged).
- [ ] Toggling **colony-based** mode removes the plasmid-isolation step from the
      protocol and is preserved on re-export.
- [ ] The protocol renders correctly in **HTML**, **PDF**, and **JSON** (all three
      are produced; HTML is self-contained; JSON is parseable).

## 7. Colour & accessibility

- [ ] Switching colour schemes in **Settings** updates the whole app instantly.
- [ ] Colourblind-safe schemes are labelled as such in the scheme selector.
- [ ] No information is conveyed by **colour alone** — each series in a diagram is
      also distinguished by shape / line style / text label.
- [ ] The palette preview in Settings shows swatches **with role labels**, not
      colour only.

## 8. Databank & persistence

- [ ] Saving a variant databank and reopening the app restores it.
- [ ] **Undo** reverts the last databank edit.
- [ ] A saved protocol JSON re-exports correctly via the GUI (and the CLI).

## 9. 20-variant stress example

- [ ] The bundled 20-variant example plans to **46 reactions** and produces a
      correct, complete protocol (HTML + PDF + JSON).
- [ ] The GUI does not freeze while planning (heavy work runs on a background
      worker).
