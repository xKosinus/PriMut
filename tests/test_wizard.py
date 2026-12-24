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
    monkeypatch.setattr(wizard_module.plan_io, "create_planned_draft", boom)
    wizard.mutations_step.set_mutations("K2N")
    wizard.go_to_step(wizard.last_index)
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


# ---------------------------------------------------------------- phase 4


FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _fill_wizard(wizard, mutations: str = "K2N", note: str = "") -> None:
    wizard.set_name("Planned")
    wizard.base_sequence_step.set_sequence(PLASMID_SEQ)
    wizard.plasmid_step.set_cds(name="gfp", start=30, end=30 + len(CDS))
    wizard.mutations_step.set_mutations(mutations)
    wizard.review_step.review._note_edit.setPlainText(note)


def test_wizard_mutations_step_target_table(app_instance, qapp: QApplication) -> None:
    from primut.planning.model import TargetVariant

    wizard = _wizard(app_instance)
    step = wizard.mutations_step
    step.set_mutations("K2N\nM4G")
    assert step.targets() == [TargetVariant("", ("K2N",)), TargetVariant("", ("M4G",))]
    assert step.mutations() == ["K2N", "M4G"]
    assert step.is_valid() is True
    assert step.validation_errors() == []
    step.set_mutations("K2")
    assert step.is_valid() is False
    assert step.validation_errors()


def test_wizard_finish_creates_planned_draft_with_targets_and_steps(app_instance, qapp: QApplication) -> None:
    from primut.io import note_io, plan_io

    wizard = _wizard(app_instance)
    _fill_wizard(wizard, "K2N,M4G", note="first note")
    wizard.go_to_step(wizard.last_index)
    assert wizard.review_step.review.graph() is not None
    wizard.finish()
    plans = plan_io.list_plans(app_instance.engine)
    assert len(plans) == 1
    plan = plans[0]
    assert plan.status == "draft"
    assert plan.id is not None
    targets = plan_io.list_targets(app_instance.engine, plan.id)
    assert len(targets) == 1
    version = plan_io.get_version(app_instance.engine, plan.id, 1)
    assert version is not None
    steps = plan_io.list_steps(app_instance.engine, version.id)
    assert steps
    assert [n.body for n in note_io.list_notes(app_instance.engine, "plan", plan.id)] == ["first note"]


def test_wizard_finish_invalid_mutation_shows_error_and_saves_nothing(app_instance, qapp: QApplication) -> None:
    from primut.io import plan_io, plasmid_io

    wizard = _wizard(app_instance)
    _fill_wizard(wizard, "A2N")
    wizard.go_to_step(wizard.last_index)
    wizard.finish()
    assert plan_io.list_plans(app_instance.engine) == []
    assert plasmid_io.list_plasmids(app_instance.engine) == []
    assert wizard.review_step.review._error_label.text()


def test_wizard_review_reads_replan_controls(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    _fill_wizard(wizard, "K2N")
    wizard.go_to_step(wizard.last_index)
    review = wizard.review_step.review
    review._pairs_spin.setValue(2)
    review.replan()
    assert review.max_primer_groups() == 2


def test_wizard_target_table_comments_and_errors(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    step = wizard.mutations_step
    step.set_mutations("# comment\n\nK2N, M4G  # trailing\n")
    assert step.is_valid() is True
    assert [t.mutations for t in step.targets()] == [("K2N", "M4G")]
    step.set_mutations("K2N,K2Q")
    assert step.is_valid() is True  # format parses; codon conflict is caught on review
    _fill_wizard(wizard, "K2N,K2Q")
    wizard.go_to_step(wizard.last_index)
    assert "conflict" in wizard.review_step.review._error_label.text()
    wizard.finish()
    from primut.io import plan_io

    assert plan_io.list_plans(app_instance.engine) == []


# ---------------------------------------------------- user-reported fixes


def test_wizard_steps_have_single_layout(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    for step in wizard.steps:
        layouts = [type(step.layout()).__name__]
        assert layouts == ["QVBoxLayout"], f"{type(step).__name__} layout {layouts}"
    # Every child widget must be inside the step's layout tree (no stray
    # unparented-layout widgets that overlap).
    base = wizard.base_sequence_step
    assert base._plasmid_name.parent() is base
    assert base._sequence.parent() is base
    assert base.layout().indexOf(base._plasmid_name) >= 0 or _in_layout(base.layout(), base._plasmid_name)
    assert _in_layout(base.layout(), base._sequence)


def _in_layout(layout, widget) -> bool:
    from PySide6.QtWidgets import QFormLayout

    for i in range(layout.count()):
        item = layout.itemAt(i)
        if item is None:
            continue
        if item.widget() is widget:
            return True
        if isinstance(item.layout(), QFormLayout):
            form = item.layout()
            for r in range(form.rowCount()):
                field = form.itemAt(r, QFormLayout.ItemRole.FieldRole)
                if field is not None and field.widget() is widget:
                    return True
    return False


def test_wizard_next_click_shows_feedback_when_invalid(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    # Next is always clickable; clicking without a valid sequence stays on step 0 with feedback.
    assert wizard._next.isEnabled() is True
    wizard._next.click()
    assert wizard.current_step == 0
    assert wizard.feedback_text()
    wizard.base_sequence_step.set_sequence("ATG123")
    wizard._next.click()
    assert wizard.current_step == 0
    assert "T" not in wizard.feedback_text() or "invalid" in wizard.feedback_text().lower()

    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard._next.click()
    assert wizard.current_step == 1
    assert wizard.feedback_text() == ""


def test_wizard_sequence_accepts_fasta_header_and_whitespace(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence(">pET gfp\natg aag taa\n")
    assert wizard.base_sequence_step.is_valid() is True
    assert wizard.base_sequence_step.sequence() == "ATGAAGTAA"
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard._next.click()
    assert wizard.current_step == 1


def test_wizard_step2_feedback_and_help(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.next()
    assert wizard.current_step == 1
    # Default end is the sequence length (9); with start == end the CDS is invalid.
    wizard.plasmid_step._start.setValue(9)
    wizard._next.click()
    assert wizard.current_step == 1
    assert wizard.feedback_text()
    wizard.plasmid_step._start.setValue(0)
    wizard._next.click()
    assert wizard.current_step == 2


def test_wizard_has_help_dialog_for_errors(app_instance, qapp: QApplication, monkeypatch) -> None:
    from primut.gui.dialogs import ErrorHelpDialog

    wizard = _wizard(app_instance)
    opened: list[str] = []

    def fake_exec(self) -> int:
        opened.append(self.windowTitle())
        return 0

    monkeypatch.setattr(ErrorHelpDialog, "exec", fake_exec)
    wizard._help_button.click()
    assert opened == ["Help — Step 1 of 4"]
    wizard._next.click()
    assert wizard.feedback_text()
    wizard._help_button.click()
    assert opened[-1] == "Help — Step 1 of 4"


def test_wizard_step1_fasta_upload_button(app_instance, qapp: QApplication, monkeypatch, tmp_path) -> None:
    from PySide6.QtWidgets import QFileDialog

    from primut.gui.pages.wizard_pages import BaseSequenceStep

    step = BaseSequenceStep()
    assert hasattr(step, "_fasta_button")
    assert step._fasta_button.text() == "Load FASTA file…"
    fasta = tmp_path / "wt.fasta"
    fasta.write_text(">pET-GFP\natg aag taa\n", encoding="utf-8")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *_a, **_k: (str(fasta), ""))
    step._fasta_button.click()
    assert step.sequence() == "ATGAAGTAA"
    assert step.plasmid_name() == "pET-GFP"
    assert "loaded" in step._load_status.text().lower()


def test_wizard_step1_fasta_upload_error_feedback(app_instance, qapp: QApplication, monkeypatch, tmp_path) -> None:
    from PySide6.QtWidgets import QFileDialog

    from primut.gui.pages.wizard_pages import BaseSequenceStep

    step = BaseSequenceStep()
    bad = tmp_path / "bad.fasta"
    bad.write_text("", encoding="utf-8")
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *_a, **_k: (str(bad), ""))
    step._fasta_button.click()
    assert step._load_status.text()
    assert "no sequences" in step._load_status.text().lower() or "empty" in step._load_status.text().lower()
    assert step.sequence() == ""


# -------------------------------------------- graphical mutation selector


def test_mutations_step_graphical_selector_emits_mutation(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAACTTATGCGAGTTGAGAGCTAA")
    wizard._next.click()
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=27)
    wizard._next.click()
    assert wizard.current_step == 2
    selector = wizard.mutations_step._selector
    assert selector.sequence() != ""
    assert selector._is_protein is True
    # The protein of the CDS (27 bp, 9 codons) is shown (trailing stop stripped).
    assert selector.sequence().rstrip("*") == "MKLMRVES"
    # Clicking a residue and choosing a mutant appends the mutation to the target text.
    wizard.mutations_step._selector.mutation_selected.emit("K2N")
    assert wizard.mutations_step.mutations() == ["K2N"]
    assert wizard.mutations_step.targets()[0].mutations == ("K2N",)
    wizard.mutations_step._selector.mutation_selected.emit("M4G")
    assert wizard.mutations_step.targets()[0].mutations == ("K2N", "M4G")


def test_mutations_step_manual_entry_still_works(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAACTTATGCGAGTTGAGAGCTAA")
    wizard._next.click()
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=27)
    wizard._next.click()
    # Selecting a mutation then manually typing another variant still works.
    wizard.mutations_step._selector.mutation_selected.emit("K2N")
    wizard.mutations_step.set_mutations("V2: M4G")
    assert [t.mutations for t in wizard.mutations_step.targets()] == [("M4G",)]


def test_wizard_next_on_last_step_saves_plan(app_instance, qapp: QApplication) -> None:
    from primut.io import plan_io

    wizard = _wizard(app_instance)
    wizard.set_name("NextSaves")
    wizard.base_sequence_step.set_sequence("ATGAAACTTATGCGAGTTGAGAGCTAA")
    wizard._next.click()
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=27)
    wizard._next.click()
    wizard.mutations_step.set_mutations("K2N")
    wizard._next.click()
    assert wizard.current_step == wizard.last_index
    assert wizard._next.isEnabled() is True
    wizard._next.click()
    assert [p.name for p in plan_io.list_plans(app_instance.engine)] == ["NextSaves"]
    assert wizard.feedback_text() == ""


def test_wizard_next_on_last_step_invalid_targets_shows_feedback(app_instance, qapp: QApplication) -> None:
    from primut.io import plan_io

    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAACTTATGCGAGTTGAGAGCTAA")
    wizard._next.click()
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=27)
    wizard._next.click()
    wizard.mutations_step.set_mutations("A2N")
    wizard._next.click()
    assert wizard.current_step == wizard.last_index
    wizard._next.click()
    assert plan_io.list_plans(app_instance.engine) == []
    assert wizard.feedback_text()


# ------------------------------------------- GenBank upload + editor CDS pick


def _write_genbank_with_cds(path, name: str = "pET-GFP", cds_name: str = "gfp") -> None:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    flank = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
    cds = "ATGAAACTTATGCGAGTTGAGAGCTAA"
    record = SeqRecord(
        Seq(flank + cds + flank),
        id=name,
        name=name,
        description="test",
        features=[
            SeqFeature(FeatureLocation(30, 57), type="CDS", qualifiers={"label": cds_name}),
            SeqFeature(FeatureLocation(5, 15), type="misc_feature", qualifiers={"label": "ori"}),
        ],
        annotations={"molecule_type": "DNA", "topology": "circular"},
    )
    SeqIO.write(record, str(path), "genbank")


def test_wizard_genbank_upload_fills_sequence_and_preselects_cds(
    app_instance, qapp: QApplication, monkeypatch, tmp_path
) -> None:
    from PySide6.QtWidgets import QFileDialog

    gb = tmp_path / "p.gb"
    _write_genbank_with_cds(gb)
    wizard = _wizard(app_instance)
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *_a, **_k: (str(gb), ""))
    wizard.base_sequence_step._gb_button.click()
    assert wizard.base_sequence_step.plasmid_name() == "pET-GFP"
    assert len(wizard.base_sequence_step.sequence()) == 87
    wizard._next.click()
    assert wizard.current_step == 1
    assert wizard.plasmid_step.cds_name() == "gfp"
    assert (wizard.plasmid_step.start(), wizard.plasmid_step.end()) == (30, 57)
    assert wizard.plasmid_step.topology() == "circular"
    assert wizard.plasmid_step._editor.document() is not None


def test_wizard_step2_click_gene_in_editor_selects_cds(app_instance, qapp: QApplication, monkeypatch, tmp_path) -> None:
    from primut_plasmid_editor.model.annotations import Annotation
    from PySide6.QtWidgets import QFileDialog

    gb = tmp_path / "p.gb"
    _write_genbank_with_cds(gb)
    wizard = _wizard(app_instance)
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *_a, **_k: (str(gb), ""))
    wizard.base_sequence_step._gb_button.click()
    wizard._next.click()
    assert wizard.current_step == 1
    # Clicking the "ori" feature in the editor picks it as the target region.
    wizard.plasmid_step._editor.annotationActivated.emit(
        Annotation(id="ori", name="ori", segments=[wizard.plasmid_step._document.annotations[1].segments[0]])
    )
    assert wizard.plasmid_step.cds_name() == "ori"
    assert (wizard.plasmid_step.start(), wizard.plasmid_step.end()) == (5, 15)
    wizard._next.click()
    assert wizard.current_step == 2


def test_wizard_step3_add_row_collects_editor_mutations(app_instance, qapp: QApplication) -> None:
    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence("ATGAAACTTATGCGAGTTGAGAGCTAA")
    wizard._next.click()
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=27)
    wizard._next.click()
    step = wizard.mutations_step
    step.target_table.set_text("K2N")
    step.target_table._add_button.click()
    step._selector.mutation_selected.emit("M4G")
    step._selector.mutation_selected.emit("R5A")
    assert [t.mutations for t in step.targets()] == [("K2N",), ("M4G", "R5A")]


def test_wizard_offers_achieved_variants_of_other_projects(qapp: QApplication, app_instance) -> None:
    from primut.io import plan_io, plasmid_io, variant_io

    seq = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG" + "ATGAAACTTATGCGAGTTGAGAGCTAA" + "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
    engine = app_instance.engine
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence=seq)
    cds = plasmid_io.add_cds(engine, plasmid.id, name="gfp", start=30, end=57, is_target=True)
    plan = plan_io.create_plan(engine, name="Project A", base_plasmid_id=plasmid.id, target_cds_id=cds.id)
    assert plan.id is not None
    variant_io.add_variant(engine, "K2N", "K2N", plasmid_id=plasmid.id, cds_id=cds.id, status="achieved")

    wizard = _wizard(app_instance)
    wizard.base_sequence_step.set_sequence(seq)
    wizard.plasmid_step.set_cds(name="gfp", start=30, end=57)
    offered = wizard._existing_constructs()
    assert [c.variant.label for c in offered] == ["K2N"]
