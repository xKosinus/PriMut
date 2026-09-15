"""
Display / Tk diagnosis for the PriMut GUI.

The GUI can fail to open with::

    [xcb] Unknown sequence number while appending request
    [xcb] Most likely this is a multi-threaded client and XInitThreads has
          not been called
    python: ../../src/xcb_io.c:157: append_pending_request: Assertion
            `!xcb_xlib_unknown_seq_number' failed.

This is **not** a PriMut bug and **not** a threading bug. It reproduces with a
pure, single-threaded ``tkinter`` process (no customtkinter, no extra threads)
the moment a ``tkinter.Label`` / ``Button`` / ``Entry`` is rendered — i.e. the
moment Tk issues its X font / image allocation requests. Calling
``XInitThreads`` changes the message to *"You called XInitThreads, this is not
your fault"*, which is the X library confirming the client did the right thing
and the fault lies in the **X server / libX11-on-xcb layer**.

The root cause is a known incompatibility in certain
``libX11``-on-``libxcb`` + X.Org combinations (e.g. Ubuntu ``libx11-6`` 1.7.5 +
``libxcb`` 1.14 against X.Org 1.21): the XCB-backed Xlib trips the
``xcb_xlib_unknown_seq_number`` assertion in ``append_pending_request``. The
failure is a C-level ``abort()``, so it **cannot be caught from Python** — the
process dies before any handler runs.

Because the abort cannot be caught in-process, the probe here runs the failing
widget in a **subprocess** so the parent can observe the verdict and report it
with precise, actionable guidance instead of letting the user's terminal
core-dump. :func:`diagnose_display` is what the launcher and the
``primut --check-display`` command use.
"""

from __future__ import annotations

import os
import subprocess
import sys
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    pass

#: The exact widget-rendering probe, executed in a subprocess. It renders a
#: ``tkinter.Label`` (the widget class whose font allocation triggers the
#: XCB-backed-libX11 assertion) and reports whether it survived.
_PROBE_SOURCE = r"""
import sys
try:
    import tkinter as tk
except Exception as exc:  # pragma: no cover - Tk missing
    print("NO_TK")
    print(f"detail: {exc}", file=sys.stderr)
    sys.exit(3)
app = tk.Tk()
try:
    app.withdraw()
    label = tk.Label(app, text="primut probe")
    label.pack()
    app.update_idletasks()
    app.update()
    print("OK")
finally:
    app.destroy()
"""


class DisplayDiagnosis:
    """The result of a display diagnosis."""

    def __init__(self, has_display: bool, can_render: bool, detail: str = "") -> None:
        """
        Create a diagnosis.

        :param has_display: whether a graphical display was detected.
        :param can_render: whether Tk can render a font-using widget on it.
        :param detail: a human-readable detail string (e.g. the error text).
        """
        self.has_display = has_display
        self.can_render = can_render
        self.detail = detail

    @property
    def usable(self) -> bool:
        """Return ``True`` if the GUI can be expected to open."""
        return self.has_display and self.can_render

    def message(self) -> str:
        """
        Return an actionable, multi-line message explaining the situation.

        :return: the guidance text to show the user.
        """
        if self.usable:
            return "Display is ready for the PriMut GUI."
        if not self.has_display:
            return (
                "PriMut: no graphical display is available (DISPLAY is not set and\n"
                "no macOS/Windows display was detected).\n"
                "Run on a desktop session, or use `primut --cli` for the command line."
            )
        return (
            "PriMut: a display is present, but Tk cannot render a text widget on it.\n"
            f"Detail: {self.detail}\n"
            "\n"
            "This is the known `xcb_xlib_unknown_seq_number` abort in the XCB-backed\n"
            "libX11 / X.Org layer — it is NOT a PriMut bug and NOT a threading problem\n"
            "(it reproduces with plain, single-threaded tkinter). The X library itself\n"
            "reports 'this is not your fault' once XInitThreads is used.\n"
            "\n"
            "Ways to run the GUI:\n"
            "  1. Run on a normal desktop X/Wayland session where Tk renders normally.\n"
            "  2. Use a Tk/Tcl build whose libX11 is not XCB-backed (or a patched\n"
            "     libX11 that does not trip the xcb_xlib_unknown_seq_number assertion).\n"
            "  3. Run under a different X server (e.g. a clean X.Org build or VNC).\n"
            "\n"
            "For headless use, run the command line instead: `primut --cli <command>`."
        )


def _display_env_present() -> bool:
    """Return ``True`` if a graphical display is expected to be present."""
    if sys.platform.startswith("darwin") or sys.platform.startswith("win"):
        return True
    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


def _probe_render() -> tuple[bool, str]:
    """
    Run the widget-rendering probe in a subprocess and report the verdict.

    Running it in a subprocess is essential: on the affected systems the probe
    triggers a C-level ``abort()`` that would otherwise kill the caller.

    :return: ``(can_render, detail)`` where ``detail`` carries the probe's
        stdout/stderr or exit reason.
    """
    try:
        # Fixed argv (our own interpreter + a constant script); no untrusted input.
        result = subprocess.run(  # noqa: S603
            [sys.executable, "-I", "-c", _PROBE_SOURCE],
            capture_output=True,
            text=True,
            timeout=20,
        )
    except Exception as error:
        return False, f"probe failed to run: {error}"

    if result.returncode == 0 and "OK" in result.stdout:
        return True, "probe rendered a tkinter.Label successfully"
    detail = result.stderr.strip() or result.stdout.strip() or f"exit code {result.returncode}"
    return False, detail


def diagnose_display() -> DisplayDiagnosis:
    """
    Diagnose whether the PriMut GUI can be opened in the current environment.

    Checks for a display, then (if one is present) probes Tk's ability to render
    a font-using widget in a subprocess.

    :return: a :class:`DisplayDiagnosis` describing the outcome.
    """
    if not _display_env_present():
        return DisplayDiagnosis(has_display=False, can_render=False)
    can_render, detail = _probe_render()
    return DisplayDiagnosis(has_display=True, can_render=can_render, detail=detail)


def check_display() -> int:
    """
    Run :func:`diagnose_display` and print the result; return an exit code.

    :return: ``0`` if the display is usable, ``1`` otherwise.
    """
    diagnosis = diagnose_display()
    print(diagnosis.message(), file=sys.stderr if not diagnosis.usable else sys.stdout)
    return 0 if diagnosis.usable else 1


def ensure_tk_threading() -> None:
    """
    Deprecated no-op retained for backward compatibility.

    The ``xcb_xlib_unknown_seq_number`` abort is a display/libX11 limitation,
    not a threading one, so there is nothing to initialise here.
    """
    return None
