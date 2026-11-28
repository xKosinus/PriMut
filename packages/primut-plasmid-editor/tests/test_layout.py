"""Pure layout and hit-testing tests."""

from __future__ import annotations

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.render.layout import CircularGeometry, LinearGeometry
from primut_plasmid_editor.view.tracks import hit_test_circular, hit_test_linear


def test_circular_angles_start_at_top_and_run_clockwise() -> None:
    geometry = CircularGeometry(100, 100, 80)
    assert geometry.angle_for(0, 100) == 0.0
    assert geometry.angle_for(25, 100) == 90.0
    assert geometry.angle_for(50, 100) == 180.0


def test_linear_geometry_maps_both_directions() -> None:
    geometry = LinearGeometry(left=10, width=100, length=50)
    assert geometry.x_for(0) == 10
    assert geometry.x_for(50) == 110
    assert geometry.position_for(60) == 25


def test_hit_test_linear_selects_feature() -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 50).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(10, 20)])
    )
    assert hit_test_linear(doc, 30, LinearGeometry(0, 100, 50)).id == "f"  # type: ignore[union-attr]
    assert hit_test_linear(doc, 90, LinearGeometry(0, 100, 50)) is None


def test_hit_test_circular_selects_feature_by_angle() -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(0, 25)])
    )
    geometry = CircularGeometry(100, 100, 80)
    point = geometry.point_for(5, 100, 80)
    assert hit_test_circular(doc, *point, geometry) is not None
    assert hit_test_circular(doc, 100, 100, geometry) is None
