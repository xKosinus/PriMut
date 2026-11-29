"""
Read-only plan overlays for the plasmid editor views.

An :class:`EditorOverlay` carries the host application's plan marks for one
document (planned mutations, primers, notes). Overlays are value objects
supplied by the host via the views' ``set_overlay``; they are never persisted
by this package, and they never mutate the document.

Coordinates are 0-based half-open, relative to the document sequence.
"""

from __future__ import annotations

import re
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

MutationStatus = Literal["planned", "achieved", "verified", "failed", "salvage"]

#: One-letter amino acid code (X = any residue, U = selenocysteine).
_RESIDUE = "[A-ZXU]"

#: Mutation label such as ``N123G``: residue, 1-based position, residue.
_MUTATION = "^" + _RESIDUE + "\\d{1,4}" + _RESIDUE + "$"

#: DNA codon: exactly three IUPAC bases.
_CODON = "^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]{3}$"


class MutationMark(BaseModel):
    """A planned point mutation on a codon of a CDS (read-only plan mark)."""

    model_config = ConfigDict(frozen=True)

    mutation: str
    codon_start: int = Field(ge=0)
    codon_end: int = Field(ge=0)
    wt_codon: str
    mutant_codon: str
    wt_residue: str
    mutant_residue: str
    status: MutationStatus = "planned"

    @field_validator("mutation")
    @classmethod
    def _validate_mutation_label(cls, value: str) -> str:
        """Require a ``R<number>R`` mutation label (e.g. ``N123G``)."""
        if not re.fullmatch(_MUTATION, value):
            msg = f"mutation must match {_MUTATION}, got {value!r}"
            raise ValueError(msg)
        return value

    @field_validator("wt_codon", "mutant_codon")
    @classmethod
    def _validate_codon(cls, value: str) -> str:
        """Require a 3-base codon; store it uppercased."""
        upper = value.upper()
        if not re.fullmatch(_CODON, upper):
            msg = f"codon must be exactly 3 IUPAC bases, got {value!r}"
            raise ValueError(msg)
        return upper

    @field_validator("wt_residue", "mutant_residue")
    @classmethod
    def _validate_residue(cls, value: str) -> str:
        """Require a single-letter amino acid code; store it uppercased."""
        upper = value.upper()
        if len(upper) != 1 or upper not in "ACDEFGHIKLMNPQRSTVWYXU":
            msg = f"residue must be one letter, got {value!r}"
            raise ValueError(msg)
        return upper

    @model_validator(mode="after")
    def _validate_codon_span(self) -> MutationMark:
        """Require the codon to span exactly 3 bases."""
        if self.codon_end - self.codon_start != 3:
            msg = f"codon span must be 3 bases, got {self.codon_end - self.codon_start}"
            raise ValueError(msg)
        return self


class PrimerMark(BaseModel):
    """A primer binding to a span of the sequence (read-only plan mark)."""

    model_config = ConfigDict(frozen=True)

    name: str
    sequence: str
    binding_start: int = Field(ge=0)
    binding_end: int = Field(ge=0)
    strand: Literal[-1, 1] = 1
    tm: float | None = None

    @field_validator("sequence")
    @classmethod
    def _uppercase_sequence(cls, value: str) -> str:
        """Store the primer sequence uppercased."""
        return value.upper()

    @model_validator(mode="after")
    def _validate_binding_span(self) -> PrimerMark:
        """Require the sequence length to match the binding span length."""
        span = self.binding_end - self.binding_start
        if len(self.sequence) != span:
            msg = f"primer sequence length {len(self.sequence)} does not match binding span length {span}"
            raise ValueError(msg)
        return self


class NoteMark(BaseModel):
    """A pinned note at a sequence position (read-only plan mark)."""

    model_config = ConfigDict(frozen=True)

    note_id: str
    position: int = Field(ge=0)
    excerpt: str
    pinned: bool = False


class EditorOverlay(BaseModel):
    """The host-supplied plan marks for one document, drawn over the views."""

    model_config = ConfigDict(frozen=True)

    cds_id: str | None = None
    mutations: list[MutationMark] = Field(default_factory=list)
    primers: list[PrimerMark] = Field(default_factory=list)
    notes: list[NoteMark] = Field(default_factory=list)
