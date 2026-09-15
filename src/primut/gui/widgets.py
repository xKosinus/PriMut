"""
Shared custom widgets for the PriMut GUI.

All widgets are ``customtkinter``-based. Every widget that conveys status
information pairs colour with a text label or pattern cue, so no information is
ever carried by colour alone (see the specification §5A.3).
"""

from __future__ import annotations

import threading
import webbrowser
from typing import TYPE_CHECKING, Any

import customtkinter as ctk

from primut.core.sequence import primer3_available

if TYPE_CHECKING:
    from primut.gui.theme import ColorPalette

_GC_STATUS_TEXT: dict[str, str] = {
    "optimal": "Optimal",
    "acceptable": "Acceptable",
    "warning": "Warning",
}


class ScrollableFrameWithWheel(ctk.CTkScrollableFrame):
    """A scrollable frame that also forwards mouse-wheel events."""

    def __init__(self, master: ctk.CTk, **kwargs: Any) -> None:
        """
        Create the scrollable frame.

        :param master: the parent widget.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, **kwargs)
        self.bind_all("<MouseWheel>", self._on_mousewheel)
        self.bind_all("<Button-4>", self._on_mousewheel_linux)
        self.bind_all("<Button-5>", self._on_mousewheel_linux)

    def _on_mousewheel(self, event: Any) -> None:
        """Handle Windows/macOS mouse-wheel scrolling."""
        if self.winfo_containing(event.x_root) is self:
            self.get_canvas().yview_scroll(int(-1 * (event.delta / 120)), "units")

    def _on_mousewheel_linux(self, event: Any) -> None:
        """Handle Linux mouse-wheel scrolling."""
        if self.winfo_containing(event.x_root) is self:
            if event.num == 4:
                self.get_canvas().yview_scroll(-1, "units")
            elif event.num == 5:
                self.get_canvas().yview_scroll(1, "units")


class PlaceholderTextbox(ctk.CTkTextbox):
    """A text box that shows placeholder text when empty and unfocused."""

    def __init__(self, master: ctk.CTk, placeholder: str = "", **kwargs: Any) -> None:
        """
        Create the text box.

        :param master: the parent widget.
        :param placeholder: the placeholder text.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, **kwargs)
        self._placeholder = placeholder
        self._showing_placeholder = False
        if placeholder:
            self._show_placeholder()
            self.bind("<FocusIn>", self._on_focus_in)
            self.bind("<FocusOut>", self._on_focus_out)

    def _show_placeholder(self) -> None:
        """Render the placeholder text."""
        self.delete("1.0", "end")
        self.insert("1.0", self._placeholder)
        self._showing_placeholder = True

    def _on_focus_in(self, _event: Any = None) -> None:
        """Clear the placeholder on focus."""
        if self._showing_placeholder:
            self.delete("1.0", "end")
            self._showing_placeholder = False

    def _on_focus_out(self, _event: Any = None) -> None:
        """Restore the placeholder when empty and unfocused."""
        if not self.get("1.0", "end").strip():
            self._show_placeholder()

    def get_content(self) -> str:
        """Return the text content, ignoring the placeholder."""
        if self._showing_placeholder:
            return ""
        return self.get("1.0", "end").strip()

    def set_content(self, text: str) -> None:
        """
        Set the text content (clearing the placeholder if empty).

        :param text: the text to set.
        """
        self.delete("1.0", "end")
        if text:
            self.insert("1.0", text)
            self._showing_placeholder = False
        else:
            self._show_placeholder()


class GithubButton(ctk.CTkButton):
    """A button that opens a GitHub URL in the default browser."""

    def __init__(self, master: ctk.CTk, url: str, text: str = "GitHub", **kwargs: Any) -> None:
        """
        Create the button.

        :param master: the parent widget.
        :param url: the URL to open.
        :param text: the button label.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, text=text, command=lambda: webbrowser.open(url), **kwargs)


class SvgImageWidget(ctk.CTkFrame):
    """
    A frame that renders an SVG document as an embedded image.

    Tk has no native SVG support, so the SVG is rasterised on the first call to
    :meth:`refresh` and held as a long-lived ``PhotoImage`` (a strong reference is
    kept so the garbage collector does not destroy the underlying Tk image). When
    no rasteriser is available the widget falls back to a small caption so the
    page still explains the diagram in words.
    """

    def __init__(self, master: ctk.CTk, width: int = 460, height: int = 250, **kwargs: Any) -> None:
        """
        Create the SVG image widget.

        :param master: the parent widget.
        :param width: the display width in pixels.
        :param height: the display height in pixels.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, **kwargs)
        self._width = width
        self._height = height
        self._photo: Any = None
        self._svg: str = ""
        self._label = ctk.CTkLabel(
            self,
            text="Diagram not available in this environment.",
            fg_color="transparent",
            wraplength=max(160, width - 40),
            anchor="w",
        )
        self._label.grid(row=0, column=0, padx=6, pady=6, sticky="nsew")
        self.grid_propagate(False)
        self.configure(width=width, height=height)

    def refresh(self, svg: str) -> None:
        """
        Rasterise and display the given SVG document.

        :param svg: the complete SVG document as a string.
        """
        self._svg = svg
        image = self._rasterise(svg)
        if image is None:
            self._label.grid()
            self._label.configure(text="Diagram (see caption). Rasteriser unavailable.")
            return
        self._photo = image
        self._label.grid_remove()
        if not hasattr(self, "_image_label"):
            self._image_label = ctk.CTkLabel(self, text="", fg_color="transparent")
            self._image_label.grid(row=0, column=0, padx=4, pady=4, sticky="nsew")
        self._image_label.configure(image=image, text="")

    def _rasterise(self, svg: str) -> Any:
        """
        Convert an SVG document to a Tk ``PhotoImage``, or ``None`` on failure.

        :param svg: the SVG document to rasterise.
        :return: a ``PhotoImage`` (kept alive) or ``None`` if no rasteriser exists.
        """
        try:
            import io

            from PIL import Image, ImageTk

            cairosvg = self._import_cairosvg()
            if cairosvg is None:
                return None
            png_data = cairosvg.svg2png(bytestring=svg.encode("utf-8"), output_width=self._width)
            image = Image.open(io.BytesIO(png_data))
            return ImageTk.PhotoImage(image)
        except Exception:
            return None

    @staticmethod
    def _import_cairosvg() -> Any:
        """Return the ``cairosvg`` module, or ``None`` if it is not installed."""
        try:
            import cairosvg

            return cairosvg
        except Exception:
            return None


class Primer3WarningBanner(ctk.CTkFrame):
    """
    A warning banner shown when ``primer3-py`` is not working.

    Uses a "⚠" icon and explicit text, not colour alone.
    """

    def __init__(self, master: ctk.CTk, palette: ColorPalette, **kwargs: Any) -> None:
        """
        Create the banner (only shown when primer3 is unavailable).

        :param master: the parent widget.
        :param palette: the active colour palette.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, fg_color=palette.warning, **kwargs)
        if not primer3_available():
            self._build(palette)
        else:
            self.grid_remove()

    def _build(self, palette: ColorPalette) -> None:
        """Populate the banner with the warning message."""
        label = ctk.CTkLabel(
            self,
            text="⚠  primer3 is not working correctly on this system — Tm values are invalid. "
            "Run: uv pip install --force-reinstall primer3-py",
            fg_color="transparent",
            text_color=palette.fg,
            anchor="w",
        )
        label.pack(fill="x", padx=8, pady=4)


class StatusIndicator(ctk.CTkFrame):
    """
    A coloured dot plus text label for GC-content status.

    The text label is always visible, so colour is redundant.
    """

    def __init__(self, master: ctk.CTk, palette: ColorPalette, **kwargs: Any) -> None:
        """
        Create the status indicator.

        :param master: the parent widget.
        :param palette: the active colour palette.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, **kwargs)
        self._palette = palette
        self._dot = ctk.CTkLabel(self, text="●", text_color=palette.fg, fg_color="transparent")
        self._label = ctk.CTkLabel(self, text="", text_color=palette.fg, fg_color="transparent")
        self._dot.pack(side="left", padx=(6, 2))
        self._label.pack(side="left")

    def set_status(self, status: str) -> None:
        """
        Update the indicator to a GC status.

        :param status: one of ``optimal``, ``acceptable``, ``warning``.
        """
        color = {
            "optimal": self._palette.success,
            "acceptable": self._palette.warning,
            "warning": self._palette.error,
        }.get(status, self._palette.fg_secondary)
        self._dot.configure(text_color=color)
        self._label.configure(text=_GC_STATUS_TEXT.get(status, status))


class VariantBadge(ctk.CTkLabel):
    """
    A badge for modified ("MOD") or repair ("REPAIR") variants.

    Uses border style + text label, not colour alone.
    """

    def __init__(self, master: ctk.CTk, palette: ColorPalette, **kwargs: Any) -> None:
        """
        Create the badge.

        :param master: the parent widget.
        :param palette: the active colour palette.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, text="", fg_color="transparent", text_color=palette.fg, **kwargs)
        self._palette = palette

    def set_kind(self, kind: str) -> None:
        """
        Set the badge kind.

        :param kind: one of ``modified``, ``repair``, or ``""`` for none.
        """
        if kind == "modified":
            self.configure(text="MOD", fg_color=self._palette.modified, corner_radius=4, width=44)
        elif kind == "repair":
            self.configure(text="REPAIR", fg_color=self._palette.repair, corner_radius=4, width=56)
        else:
            self.configure(text="", fg_color="transparent", width=0)


class StatusBar(ctk.CTkFrame):
    """A bottom status bar for progress messages and completion status."""

    def __init__(self, master: ctk.CTk, palette: ColorPalette, **kwargs: Any) -> None:
        """
        Create the status bar.

        :param master: the parent widget.
        :param palette: the active colour palette.
        :param kwargs: additional customtkinter options.
        """
        super().__init__(master, fg_color=palette.bg_secondary, **kwargs)
        self._label = ctk.CTkLabel(self, text="", fg_color="transparent", text_color=palette.fg, anchor="w")
        self._label.pack(fill="x", padx=8, pady=2)

    def set(self, message: str) -> None:
        """
        Update the status message.

        :param message: the message to display.
        """
        self._label.configure(text=message)

    def get(self) -> str:
        """Return the current status message."""
        return self._label.cget("text")


def run_in_background(widget: ctk.CTk, func: Any, on_done: Any, on_error: Any, *args: Any, **kwargs: Any) -> None:
    """
    Run ``func`` in a background thread, dispatching results back to the GUI.

    :param widget: the customtkinter widget (for ``after`` dispatch).
    :param func: the callable to run in the worker thread.
    :param on_done: callback receiving the result.
    :param on_error: callback receiving the exception.
    :param args: positional arguments for ``func``.
    :param kwargs: keyword arguments for ``func``.
    """

    def _worker() -> None:
        try:
            result = func(*args, **kwargs)
            widget.after(0, lambda: on_done(result))
        except Exception as error:
            captured = error
            widget.after(0, lambda: on_error(captured))

    threading.Thread(target=_worker, daemon=True).start()
