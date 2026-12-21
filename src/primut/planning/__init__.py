"""
Pure planning package: no Qt, no database, no file I/O.

Holds the planning-layer dataclasses, target validation, the deterministic
build-order planner, primer design helpers, graph layout/SVG rendering, and
the review summary. ``primut.io.plan_io`` maps these types to and from the
SQLModel rows.
"""

from __future__ import annotations

from primut.planning.model import PlanGraph, PlannerInput
from primut.planning.planner import plan

__all__ = ["PlanGraph", "PlannerInput", "plan"]
