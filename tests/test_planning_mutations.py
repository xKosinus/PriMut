"""Tests for target mutation parsing and validation."""

from __future__ import annotations

import pytest

#: 5' flank + ATG AAA TAT AG (9-bp CDS is ATG AAA TAG? use 9 bp: ATG AAA TAG)
#: We use a 9-bp CDS "ATGAAATAG" => M K * ; codons: ATG(M) AAA(K) TAG(*).
CDS_SEQ = "ATGAAATAG"
PLASMID_SEQ = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG" + CDS_SEQ + "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
FLANK = 30


def _plasmid():
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, sequence_hash(PLASMID_SEQ))


def _cds():
    from primut.planning.model import CDSRef

    return CDSRef("gfp", FLANK, FLANK + len(CDS_SEQ), 1, 2)


def test_parse_target_list_labels_and_comments() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import parse_target_list

    parsed = parse_target_list("A1G,L2P\n# note\n\nV2: K3N  M4Q")
    assert parsed == [
        TargetVariant("", ("A1G", "L2P")),
        TargetVariant("V2", ("K3N", "M4Q")),
    ]


def test_parse_target_list_lowercases_mutations() -> None:
    from primut.planning.mutations import parse_target_list

    parsed = parse_target_list("k2n")
    assert parsed[0].mutations == ("K2N",)


def test_validate_targets_returns_plan_mutations() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    targets, mutations, warnings = validate_targets([TargetVariant("", ("K2N",))], _plasmid(), _cds())
    assert [t.mutations for t in targets] == [("K2N",)]
    assert len(mutations) == 1
    pm = mutations[0]
    assert pm.mutation == "K2N"
    assert pm.position == 2
    assert pm.codon_index == 1
    assert pm.wt_codon == "AAA"
    assert pm.mutant_codon in {"AAC", "AAT"}
    assert pm.resulting_codon == pm.mutant_codon
    assert warnings == []


def test_validate_targets_rejects_wt_mismatch() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    with pytest.raises(ValueError, match="does not match WT"):
        validate_targets([TargetVariant("", ("A2N",))], _plasmid(), _cds())


def test_validate_targets_rejects_codon_conflict() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    with pytest.raises(ValueError, match="conflict"):
        validate_targets([TargetVariant("", ("K2N", "K2Q"))], _plasmid(), _cds())


def test_validate_targets_rejects_premature_stop() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    with pytest.raises(ValueError, match="stop"):
        validate_targets([TargetVariant("", ("K2*",))], _plasmid(), _cds())


def test_validate_targets_merges_duplicates() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    targets, _mutations, warnings = validate_targets(
        [TargetVariant("A", ("K2N",)), TargetVariant("B", ("K2N",))], _plasmid(), _cds()
    )
    assert len(targets) == 1
    assert targets[0].label == "A"
    assert any(w.code == "duplicate_target" for w in warnings)


def test_validate_targets_rejects_empty_target() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    with pytest.raises(ValueError, match=r"empty|identical"):
        validate_targets([TargetVariant("", ())], _plasmid(), _cds())


def test_validate_targets_codon_override() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    _targets, mutations, _warnings = validate_targets(
        [TargetVariant("", ("K2N",), codon_overrides={2: "AAC"})], _plasmid(), _cds()
    )
    assert mutations[0].mutant_codon == "AAC"


def test_validate_targets_rejects_bad_codon_override() -> None:
    from primut.planning.model import TargetVariant
    from primut.planning.mutations import validate_targets

    with pytest.raises(ValueError, match="override"):
        validate_targets([TargetVariant("", ("K2N",), codon_overrides={2: "TTT"})], _plasmid(), _cds())


def test_validate_targets_does_not_flag_existing_stops() -> None:
    # A wild-type translation that already contains an internal stop (e.g. a wide
    # CDS window across a terminator) must not make every point mutation trigger
    # the "introduces a premature stop codon" error.
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import CDSRef, PlasmidRef, TargetVariant
    from primut.planning.mutations import validate_targets

    seq = "ATGAAATAAAAATAG"  # M K * K *  -> internal stop at codon 3, K at codon 4
    plasmid = PlasmidRef("p", "pET", seq, "linear", 1, sequence_hash(seq))
    cds = CDSRef("gfp", 0, len(seq), 1, 2)
    targets, mutations, warnings = validate_targets([TargetVariant("", ("K4N",))], plasmid, cds)
    assert mutations and mutations[0].mutation == "K4N"


def test_validate_targets_still_rejects_internal_stop_mutation() -> None:
    import pytest

    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import CDSRef, PlasmidRef, TargetVariant
    from primut.planning.mutations import validate_targets

    seq = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG" + "ATGAAACTTATGCGAGTTGAGAGCTAA" + "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
    plasmid = PlasmidRef("p", "pET", seq, "linear", 1, sequence_hash(seq))
    cds = CDSRef("gfp", 30, 57, 1, 2)
    with pytest.raises(ValueError, match="stop"):
        validate_targets([TargetVariant("", ("K2*",))], plasmid, cds)
