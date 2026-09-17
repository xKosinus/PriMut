"""
Entry point for ``python -m primut``.

Matches the ``primut`` console script: running the package launches the
``PySide6`` (Qt 6) desktop application, while ``python -m primut --cli ...``
runs the headless command-line interface.
"""

from __future__ import annotations

import sys

from primut.main import main

if __name__ == "__main__":
    sys.exit(main())
