"""Settings page: colour-scheme and appearance configuration."""

from __future__ import annotations

import customtkinter as ctk

from primut.gui.theme import ColorScheme, scheme_display_name
from primut.gui.widgets import ScrollableFrameWithWheel


class SettingsPage(ScrollableFrameWithWheel):
    """Configure appearance mode, colour theme, and colourblind-safe palettes."""

    def __init__(self, master: ctk.CTk, app: object) -> None:
        """
        Create the settings page.

        :param master: the parent container.
        :param app: the main application.
        """
        super().__init__(master, fg_color="transparent")
        self._app = app
        self.grid_columnconfigure(0, weight=1)

        heading = ctk.CTkLabel(self, text="Settings", font=ctk.CTkFont(size=18, weight="bold"))
        heading.grid(row=0, column=0, sticky="w", pady=(0, 10))

        self._scheme_var = ctk.StringVar(value=self._current_scheme().value)
        for index, scheme in enumerate(ColorScheme):
            radio = ctk.CTkRadioButton(
                self,
                text=scheme_display_name(scheme),
                value=scheme.value,
                variable=self._scheme_var,
                command=self._on_scheme_changed,
            )
            radio.grid(row=index + 1, column=0, sticky="w", padx=10, pady=3)

        self._apply_button = ctk.CTkButton(self, text="Apply", command=self._apply)
        self._apply_button.grid(row=len(ColorScheme) + 2, column=0, sticky="w", padx=10, pady=10)
        self._reset_button = ctk.CTkButton(self, text="Reset to defaults", command=self._reset)
        self._reset_button.grid(row=len(ColorScheme) + 3, column=0, sticky="w", padx=10, pady=4)

    def _current_scheme(self) -> ColorScheme:
        """Return the application's current colour scheme."""
        return getattr(self._app, "color_scheme", ColorScheme.DARK)

    def _on_scheme_changed(self) -> None:
        """React to a scheme radio-button selection (apply immediately)."""
        self._apply()

    def _apply(self) -> None:
        """Apply the selected scheme to the application."""
        scheme = ColorScheme(self._scheme_var.get())
        apply = getattr(self._app, "apply_color_scheme", None)
        if apply is not None:
            apply(scheme)

    def _reset(self) -> None:
        """Reset the scheme to the default (dark)."""
        self._scheme_var.set(ColorScheme.DARK.value)
        self._apply()
