"""
Display / Qt diagnosis for the PriMut GUI.

The GUI is built on ``PySide6`` (Qt 6). On headless systems Qt can still create
a window using the ``offscreen`` platform plugin, but that is not a usable
visual display. :func:`diagnose_display` distinguishes the three cases the
launcher cares about:

1. **No display environment** — ``DISPLAY``/``WAYLAND_DISPLAY`` unset on a
   non-macOS/Windows platform. The GUI cannot open; use ``primut --cli``.
2. **A display is present and Qt can open a window** — the GUI will run.
3. **A display is present but Qt cannot create a window** — report the error
   and suggest running the CLI.

The probe instantiates a ``QApplication`` (offscreen as a fallback) and a small
window, so it never blocks and is safe to call on any platform.
"""

from __future__ import annotations

import os
import sys


class DisplayDiagnosis:
    """The result of a display diagnosis."""

    def __init__(self, has_display: bool, can_render: bool, detail: str = "") -> None:
        """
        Create a diagnosis.

        :param has_display: whether a graphical display was detected.
        :param can_render: whether Qt can open a window on it.
        :param detail: a human-readable detail string.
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
            "PriMut: a display is present, but Qt could not open a window on it.\n"
            f"Detail: {self.detail}\n"
            "\n"
            "Check that a desktop session (X11 or Wayland) is running and that the\n"
            "PySide6 Qt platform plugins are installed. For headless use, run the\n"
            "command line instead: `primut --cli <command>`."
        )


def _display_env_present() -> bool:
    """Return ``True`` if a graphical display is expected to be present."""
    if sys.platform.startswith("darwin") or sys.platform.startswith("win"):
        return True
    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


def _probe_render() -> tuple[bool, str]:
    """
    Probe whether Qt can open a window.

    Tries the native platform first; falls back to the ``offscreen`` platform
    so that a headless Qt still reports success (Qt can create windows without a
    visible display).

    :return: ``(can_render, detail)``.
    """
    from PySide6.QtWidgets import QApplication, QLabel

    for platform in (None, "offscreen"):
        if platform is not None:
            os.environ["QT_QPA_PLATFORM"] = platform
        else:
            os.environ.pop("QT_QPA_PLATFORM", None)
        try:
            app = QApplication.instance() or QApplication([])
            widget = QLabel("primut probe")
            widget.show()
            app.processEvents()
            widget.close()
            return True, "Qt opened a window"
        except Exception as error:
            detail = str(error)
    return False, detail


def diagnose_display() -> DisplayDiagnosis:
    """
    Diagnose whether the PriMut GUI can be opened in the current environment.

    Checks for a display, then (if one is present) probes Qt's ability to open
    a window.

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
    import sys as _sys

    diagnosis = diagnose_display()
    print(diagnosis.message(), file=_sys.stderr if not diagnosis.usable else _sys.stdout)
    return 0 if diagnosis.usable else 1


def ensure_tk_threading() -> None:
    """
    Deprecated no-op retained for backward compatibility.

    Qt manages its own threads; there is nothing to initialise here.
    """
    return None
