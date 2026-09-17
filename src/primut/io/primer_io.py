"""Primer-set I/O for PriMut: JSON round-tripping and CSV export."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from primut.core.primer_design import PrimerSet

#: The JSON file name used for primer sets.
PRIMER_JSON_FILENAME = "primer_sets.json"
#: The CSV file name used for primer sets.
PRIMER_CSV_FILENAME = "primer_sets.csv"

_CSV_COLUMNS: tuple[str, ...] = (
    "set_id",
    "depends_on",
    "mutations",
    "all_covered_mutations",
    "forward_primer",
    "forward_tm",
    "forward_length",
    "forward_gc_content",
    "forward_gc_status",
    "reverse_primer",
    "reverse_tm",
    "reverse_length",
    "reverse_gc_content",
    "reverse_gc_status",
    "overlap_sequence",
    "overlap_tm",
    "overlap_length",
    "overlap_gc_content",
    "overlap_gc_status",
    "tm_difference",
)


def _primer_set_to_dict(primer_set: PrimerSet) -> dict[str, object]:
    """Convert a :class:`PrimerSet` to a JSON-serialisable dictionary."""
    return dict(primer_set.__dict__)


def primer_set_from_dict(data: dict[str, object]) -> PrimerSet:
    """
    Rebuild a :class:`PrimerSet` from a dictionary.

    :param data: a dictionary as produced by :func:`_primer_set_to_dict`.
    :return: the reconstructed primer set.
    """
    return PrimerSet(**data)  # type: ignore[arg-type]


def primer_sets_to_json(primer_sets: list[PrimerSet], path: str | Path, indent: int = 2) -> Path:
    """
    Write primer sets to a JSON file.

    :param primer_sets: the primer sets to write.
    :param path: the destination path.
    :param indent: JSON indentation.
    :return: the written path.
    """
    path = Path(path)
    payload = {"primer_sets": [_primer_set_to_dict(ps) for ps in primer_sets]}
    path.write_text(json.dumps(payload, indent=indent), encoding="utf-8")
    return path


def primer_sets_from_json(path: str | Path) -> list[PrimerSet]:
    """
    Read primer sets from a JSON file.

    Supports both the old plain-list format and the new
    dict-with-``primer_sets`` format for backward compatibility.

    :param path: the path to the JSON file.
    :return: the list of :class:`PrimerSet`.
    """
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(raw, dict):
        raw = raw.get("primer_sets", [])
    return [primer_set_from_dict(entry) for entry in raw]


def primer_sets_to_csv(primer_sets: list[PrimerSet], path: str | Path) -> Path:
    """
    Write primer sets to a CSV file.

    :param primer_sets: the primer sets to write.
    :param path: the destination path.
    :return: the written path.
    """
    path = Path(path)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(_CSV_COLUMNS)
        for ps in primer_sets:
            row = []
            for column in _CSV_COLUMNS:
                value = getattr(ps, column)
                if isinstance(value, list):
                    value = ",".join(str(v) for v in value)
                row.append(value)
            writer.writerow(row)
    return path
