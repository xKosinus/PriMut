"""SnapGene import tests using a minimal synthetic file."""

from __future__ import annotations

import struct
from pathlib import Path

from primut_plasmid_editor.io.snapgene import read_snapgene


def _packet(packet_type: int, payload: bytes) -> bytes:
    return bytes([packet_type]) + struct.pack(">I", len(payload)) + payload


def _snapgene_bytes(sequence: str, circular: bool = True) -> bytes:
    cookie = struct.pack(">8sHHH", b"SnapGene", 1, 15, 19)
    flags = 0x01 if circular else 0x00
    dna = bytes([flags]) + sequence.encode("ascii")
    return _packet(0x09, cookie) + _packet(0x00, dna)


def test_read_minimal_snapgene(tmp_path: Path) -> None:
    path = tmp_path / "p.dna"
    path.write_bytes(_snapgene_bytes("ATGAAATAG", circular=True))
    doc = read_snapgene(path)
    assert doc.sequence == "ATGAAATAG"
    assert doc.topology == "circular"
    assert doc.name == "p"
