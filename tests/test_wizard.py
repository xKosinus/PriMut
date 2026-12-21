"""New Plan wizard tests."""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QApplication


def _wizard(app_instance):
    from primut.gui.wizard import NewPlanWizard

    return NewPlanWizard(app_instance)


def test_wizard_requires_base_sequence(qapp: QApplication, app_instance) -> None:
    wizard = _wizard(app_instance)
    assert wizard.current_step == 0
    assert wizard.can_go_next() is False
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    assert wizard.can_go_next() is True


def test_wizard_exposes_steps_list(qapp: QApplication, app_instance) -> None:
    from primut.gui.pages.wizard_pages import BaseSequenceStep, ReviewStep

    wizard = _wizard(app_instance)
    steps = wizard.steps
    assert isinstance(steps, list)
    assert len(steps) == 4
    assert isinstance(steps[0], BaseSequenceStep)
    assert isinstance(steps[-1], ReviewStep)
    assert wizard.steps is not wizard.steps  # a copy, not internal state
    steps.clear()
    assert len(wizard.steps) == 4


def test_wizard_plasmid_step_invalid_without_sequence(qapp: QApplication, app_instance) -> None:
    wizard = _wizard(app_instance)
    wizard.plasmid_step.set_cds(name="x", start=0, end=5)
    assert wizard.plasmid_step.is_valid() is False
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    assert wizard.plasmid_step.is_valid() is True


def test_wizard_rejects_invalid_bases(qapp: QApplication, app_instance) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATG123XYZ")
    assert wizard.base_sequence_step.is_valid() is False


def test_wizard_navigation_keeps_entered_data(qapp: QApplication, app_instance) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.next()
    assert wizard.current_step == 1
    wizard.back()
    assert wizard.current_step == 0
    assert wizard.base_sequence_step.sequence() == "ATGAAGTAA"


def test_wizard_finish_saves_draft_plan(qapp: QApplication, app_instance) -> None:
    from primut.io import plan_io

    wizard = _wizard(app_instance)
    wizard.set_name("Draft 1")
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=9)
    wizard.finish()
    plans = plan_io.list_plans(app_instance.engine)
    assert [p.name for p in plans] == ["Draft 1"]
    assert plans[0].status == "draft"


def test_wizard_emits_saved_id(qapp: QApplication, app_instance) -> None:
    wizard = _wizard(app_instance)
    saved: list[int] = []
    wizard.planSaved.connect(saved.append)
    wizard.set_name("Draft 2")
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=9)
    wizard.finish()
    assert saved and saved[0] >= 1


def test_wizard_cancel_creates_nothing(qapp: QApplication, app_instance) -> None:
    from primut.io import plan_io

    wizard = _wizard(app_instance)
    wizard.set_name("Draft 3")
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.reject()
    assert plan_io.list_plans(app_instance.engine) == []


def test_wizard_cds_bounds_validation(qapp: QApplication, app_instance) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.plasmid_step.set_cds(name="bad", start=5, end=99)
    assert wizard.plasmid_step.is_valid() is False
    wizard.plasmid_step.set_cds(name="good", start=0, end=9)
    assert wizard.plasmid_step.is_valid() is True


def test_wizard_draft_name_falls_back_to_plasmid_name(qapp: QApplication, app_instance) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_plasmid_name("pET-GFP")
    assert wizard.draft_name == "pET-GFP"
    wizard.set_name("My Plan")
    assert wizard.draft_name == "My Plan"


def test_wizard_finish_failure_rolls_everything_back(qapp: QApplication, app_instance, monkeypatch) -> None:
    from primut.gui import wizard as wizard_module
    from primut.io import plasmid_io

    def boom(*_args, **_kwargs):
        msg = "disk full"
        raise RuntimeError(msg)

    wizard = _wizard(app_instance)
    saved: list[int] = []
    wizard.planSaved.connect(saved.append)
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=9)
    monkeypatch.setattr(wizard_module.plan_io, "create_draft_plan", boom)
    with pytest.raises(RuntimeError):
        wizard.finish()
    assert saved == []
    assert plasmid_io.list_plasmids(app_instance.engine) == []


def test_wizard_finish_without_valid_sequence_creates_nothing(qapp: QApplication, app_instance) -> None:
    from primut.io import plan_io, plasmid_io

    wizard = _wizard(app_instance)
    saved: list[int] = []
    wizard.planSaved.connect(saved.append)
    wizard.finish()
    assert saved == []
    assert plan_io.list_plans(app_instance.engine) == []
    assert plasmid_io.list_plasmids(app_instance.engine) == []


@pytest.mark.parametrize("topology", ["circular", "linear"])
def test_wizard_creates_plasmid_with_topology(app_instance, qapp: QApplication, topology: str) -> None:
    from primut.io import plasmid_io

    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=9)
    wizard.plasmid_step.set_topology(topology)
    wizard.finish()
    plasmids = plasmid_io.list_plasmids(app_instance.engine)
    assert plasmids and plasmids[0].topology == topology
