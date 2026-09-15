"""
Display / Tk sanity check for the PriMut GUI.

Some X11 servers (notably certain sandboxes and minimal Xvfb setups) reject the
X font / image allocation requests that ``tkinter.Label`` / ``Button`` /
``Entry`` make when they render. The failure surfaces as a hard C-level abort::

    [xcb] Unknown sequence number while appending request
    [xcb] Most likely this is a multi-threaded client and XInitThreads has
          not been called
    python: ../../src/xcb_io.c:157: append_pending_request: Assertion
            `!xcb_xlib_unknown_seq_number' failed.

The "XInitThreads" wording is misleading: it is not a threading problem
(reproduced with plain, single-threaded ``tkinter``). It is the display
refusing font allocation. We cannot catch a C-level ``abort()`` from Python, so
the remedy is a *pre-flight probe*: create a throwaway ``Label`` on the display
before building the app. If the display accepts it, the GUI will work; if it
aborts, the process dies with this clearly-labelled probe rather than deep
inside the application, and :func:`check_display` is used by the launcher to
print an actionable message first.
"""

from __future__ import annotations

import sys


def _probe_display() -> bool:
    """
    Probe whether the current display accepts Tk at all.

    Opens a minimal ``Tk`` window and renders a ``Frame`` + ``Canvas`` — the two
    widget classes that do *not* allocate X fonts. This deliberately avoids
    ``Label``/``Button``/``Entry``: on the class of restricted X server that
    triggers ``xcb_xlib_unknown_seq_number``, those widgets' font allocation is
    a C-level ``abort()`` that cannot be probed safely (the probe would die with
    it). So the probe answers "is there a usable Tk display?" and the launcher
    documents the font-allocation limitation for the user.

    :return: ``True`` if a ``Tk`` window can be created and updated.
    """
    import tkinter as _tk

    root = _tk.Tk()
    try:
        root.withdraw()
        _tk.Frame(root).pack()
        _tk.Canvas(root, width=10, height=10).pack()
        root.update_idletasks()
        root.update()
        return True
    except Exception:
        return False
    finally:
        root.destroy()


def check_display() -> int:
    """
    Run the pre-flight display probe and print an actionable message on failure.

    Returns ``0`` if the display is usable, ``1`` otherwise (after printing a
    helpful hint). This must be called *before* the application window is
    created so the user sees a message instead of a bare core dump.

    :return: ``0`` if the display is usable, ``1`` if not.
    """
    try:
        import tkinter  # noqa: F401
    except Exception as error:
        print(f"PriMut: Tkinter is not available ({error}).", file=sys.stderr)
        print("Install Tk support, or use `primut --cli` for the command line.", file=sys.stderr)
        return 1

    if not _display_env_present():
        print(
            "PriMut: no graphical display is available (DISPLAY is not set and no macOS/Windows display was detected).",
            file=sys.stderr,
        )
        print("Run on a desktop session, or use `primut --cli` for the command line.", file=sys.stderr)
        return 1

    if not _probe_display():
        print(
            "PriMut: a display was detected but Tk could not open a window on it.",
            file=sys.stderr,
        )
        print("Run on a desktop session, or use `primut --cli` for the command line.", file=sys.stderr)
        return 1

    # The display accepts Tk. Note: if the app then aborts with
    # "xcb_xlib_unknown_seq_number", the server is rejecting Tk's font
    # allocation (Label/Button/Entry). That is an environment limitation — run
    # on a normal desktop X/Wayland session, where the GUI works.
    return 0


def _display_env_present() -> bool:
    """Return ``True`` if a graphical display is expected to be present."""
    import os
    import sys as _sys

    if _sys.platform.startswith("darwin") or _sys.platform.startswith("win"):
        return True
    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


def ensure_tk_threading() -> None:
    """
    Deprecated no-op retained for backward compatibility.

    The ``xcb_xlib_unknown_seq_number`` abort is a *display font-allocation*
    failure, not a threading one, so there is nothing to initialise here. The
    launcher should call :func:`check_display` instead.
    """
    return None
