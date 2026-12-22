"""Tests for the pure amend algorithm and restart candidate ranking."""

from __future__ import annotations

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
#: 9 codons: M K L M R V E S *  (K2, M4, R5, V6, E7, S8)
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _plasmid():
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, sequence_hash(PLASMID_SEQ))


def _cds():
    from primut.planning.model import CDSRef

    return CDSRef("gfp", 30, 30 + len(CDS), 1, 2)


def _targets(*sets):
    from primut.planning.model import TargetVariant

    return tuple(TargetVariant("", s) for s in sets)


def _restart(mutations: tuple[str, ...], status: str = "achieved", verification: str = "none", label: str = ""):
    from primut.core.mutation import variant_key
    from primut.planning.model import VariantRef

    key = variant_key(list(mutations)) if mutations else ""
    return VariantRef(key, label or key or "WT", mutations, status, "databank")


def _amend_input(**kwargs):
    from primut.planning.amend import AmendInput

    base = {
        "plan_ref": "plan",
        "plasmid": _plasmid(),
        "cds": _cds(),
        "targets": _targets(("K2N",), ("K2N", "M4G")),
        "base_version_id": 1,
        "failed_step_key": "K2N,M4G",
        "failed_step_parent_key": "K2N",
        "failed_step_mutations": ("M4G",),
        "restart": _restart(("K2N",)),
        "available": (),
    }
    base.update(kwargs)
    return AmendInput(**base)


def test_rank_restart_candidates_ordering() -> None:
    from primut.planning.amend import RestartCandidate, rank_restart_candidates

    candidates = [
        RestartCandidate("", "WT", (), "achieved", "none", "root"),
        RestartCandidate("K2N", "parent", ("K2N",), "achieved", "none", "databank", is_parent=True),
        RestartCandidate("K2N,R5A", "other", ("K2N", "R5A"), "achieved", "none", "databank"),
        RestartCandidate("K2N,V6A", "bad", ("K2N", "V6A"), "achieved", "none", "databank"),
        RestartCandidate("R5A", "observed", ("R5A",), "salvage", "sequenced", "observed", from_observed=True),
        RestartCandidate("M4G", "ext", ("M4G",), "achieved", "none", "databank", external=True),
    ]
    targets = _targets(("K2N", "M4G", "R5A"), ("K2N", "M4G", "R5A", "V6A"))
    ranked = rank_restart_candidates(candidates, targets)
    labels = [c.label for c in ranked]
    assert labels[0] == "observed"
    assert labels[1] == "parent"
    assert labels[-1] == "WT"
    assert "bad" not in labels
    assert labels.index("ext") > labels.index("other") > labels.index("parent")


def test_default_restart_is_first_ranked() -> None:
    from primut.planning.amend import RestartCandidate, default_restart, rank_restart_candidates

    candidates = [
        RestartCandidate("", "WT", (), "achieved", "none", "root"),
        RestartCandidate("K2N", "salv", ("K2N",), "salvage", "sequenced", "observed", from_observed=True),
    ]
    targets = _targets(("K2N", "M4G"))
    ranked = rank_restart_candidates(candidates, targets)
    assert default_restart(candidates, targets) == ranked[0]
    assert default_restart([], targets) is None


def test_amend_from_wt_roots_at_wt() -> None:
    from primut.planning.amend import amend

    result = amend(_amend_input(restart=_restart((), status="achieved"), failed_step_mutations=("K2N", "M4G")))
    keys = {t.key for t in result.graph.targets}
    assert {"K2N", "K2N,M4G"} <= keys
    assert result.graph.root.key == ""
    assert result.graph.estimated_reactions >= 2


def test_amend_from_restart_satisfies_target_and_adds_remainder() -> None:
    from primut.planning.amend import amend

    result = amend(_amend_input())
    graph = result.graph
    assert graph.root.key == "K2N"
    assert graph.estimated_reactions == 1
    assert len(graph.steps) == 1
    step = graph.steps[0]
    assert step.parent_key == "K2N"
    assert step.child_key == "K2N,M4G"
    assert step.mutations_added == ("M4G",)
    assert result.satisfied_targets == ("K2N",)
    assert [t.mutations for t in result.remaining_targets] == [("K2N", "M4G")]
    assert result.retained == ()
    assert result.abandoned == ("M4G",)


def test_amend_superseded_unrebuilt_node() -> None:
    from primut.planning.amend import amend

    result = amend(
        _amend_input(
            targets=_targets(
                ("K2N", "M4G"),
            ),
            failed_step_key="R5A",
            failed_step_parent_key="K2N",
            failed_step_mutations=("R5A",),
            known_descendant_keys=("R5A",),
        )
    )
    assert "R5A" in result.superseded_keys
    node = next(n for n in result.graph.nodes if n.node_id == "R5A")
    assert node.status == "superseded"


def test_amend_superseded_rebuilt_key_is_reported_but_node_planned() -> None:
    from primut.planning.amend import amend

    result = amend(_amend_input(known_descendant_keys=("K2N,M4G",)))
    assert "K2N,M4G" in result.superseded_keys
    node = next(n for n in result.graph.nodes if n.node_id == "K2N,M4G")
    assert node.status == "planned"


def test_amend_rejects_non_subset_restart() -> None:
    import pytest

    from primut.planning.amend import amend

    with pytest.raises(ValueError, match="does not reach target"):
        amend(_amend_input(targets=_targets(("K2N",)), restart=_restart(("R5A",))))


def test_amend_rejects_external_restart() -> None:
    import pytest

    from primut.planning.amend import amend

    with pytest.raises(ValueError, match="Branch"):
        amend(_amend_input(external=True))


def test_amend_warns_unverified_restart() -> None:
    from primut.planning.amend import amend

    result = amend(_amend_input(restart=_restart(("K2N",), status="planned", verification="none")))
    assert any(w.code in ("restart_not_verified", "parent_not_verified") for w in result.warnings)


def test_amend_is_deterministic() -> None:
    from primut.planning.amend import amend

    inp = _amend_input()
    assert amend(inp) == amend(inp)


def test_amend_salvage_restart_is_verified() -> None:
    from primut.planning.amend import amend

    result = amend(_amend_input(restart=_restart(("K2N",), status="salvage", verification="sequenced", label="V3s")))
    assert not any(w.code in ("restart_not_verified", "parent_not_verified") for w in result.warnings)


def test_amend_retained_and_abandoned_with_shared_mutation() -> None:
    from primut.planning.amend import amend

    result = amend(
        _amend_input(
            targets=_targets(
                ("K2N", "M4G"),
            ),
            restart=_restart(("K2N",)),
            failed_step_mutations=("K2N", "M4G"),
        )
    )
    assert result.retained == ("K2N",)
    assert result.abandoned == ("M4G",)
