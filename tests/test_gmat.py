"""Sombra y pases frente a GMAT (VAL-ORB-04 y VAL-COM-02)."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

from odss.io.reports import write_report
from odss.validation.events import EventComparison, compare_events, events_report

REFERENCE = Path(__file__).parent / "data" / "gmat_events.json"


@pytest.fixture(scope="module")
def comparisons() -> list[EventComparison]:
    return compare_events(REFERENCE)


def test_both_programs_follow_the_same_orbit(
    comparisons: list[EventComparison],
) -> None:
    """Así, las diferencias vienen de los eventos y no de la propagación."""
    assert len(comparisons) == 5
    assert max(item.position for item in comparisons) < 0.1


def test_passes_match_gmat(comparisons: list[EventComparison]) -> None:
    """VAL-COM-02: el criterio es 1 s. GMAT redondea a 0.001 s."""
    tables = [table for item in comparisons for table in item.passes.values()]
    assert sum(len(table) for table in tables) == 49
    np.testing.assert_allclose(np.concatenate(tables), 0.0, atol=0.002)


def test_cylinder_falls_inside_the_penumbra_of_a_spherical_earth(
    comparisons: list[EventComparison],
) -> None:
    """VAL-ORB-04: con la misma Tierra, el cilindro queda a media penumbra."""
    for item in comparisons:
        umbra, penumbra = item.sphere.umbra, item.sphere.penumbra
        assert len(umbra) >= 29
        assert np.all(umbra > 0.0)
        assert np.all(penumbra < 0.0)
        np.testing.assert_allclose(umbra, -penumbra, atol=0.15)
        assert abs(item.sphere.excess) < 0.2


def test_difference_grows_with_the_beta_angle(
    comparisons: list[EventComparison],
) -> None:
    """Estimación de la sección 7: 4 a 5 s hasta 30 grados y más de 10 s a 60."""
    for item in comparisons:
        degrees, mean = math.degrees(item.beta), float(np.mean(item.sphere.umbra))
        if degrees < 30.0:
            assert 4.0 < mean < 5.0
        elif degrees > 59.0:
            assert mean > 10.0


def test_flattening_makes_the_real_shadow_shorter(
    comparisons: list[EventComparison],
) -> None:
    """Cerca del ecuador no se nota; en órbitas polares, unos 20 s por órbita."""
    excess = {item.name: item.ellipsoid.excess for item in comparisons}
    assert abs(excess["600 km, 10°"]) < 0.5
    assert max(excess.values()) < 25.0
    for name, value in excess.items():
        if "97,4°" in name:
            assert value > 10.0


def test_report(comparisons: list[EventComparison], tmp_path: Path) -> None:
    report = events_report(REFERENCE, comparisons)
    assert [criterion.passed for criterion in report.criteria] == [True] * 3
    write_report(report, tmp_path / "eventos.md")
    text = (tmp_path / "eventos.md").read_text("utf-8")
    assert "| 400 km, 51,6° | Svalbard | 0 | — | — |" in text


def test_a_missing_pass_is_reported(tmp_path: Path) -> None:
    data = json.loads(REFERENCE.read_text("utf-8"))
    data["cases"] = data["cases"][:1]
    data["cases"][0]["passes"]["Malindi"].pop()
    path = tmp_path / "gmat.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(ValueError, match="ODSS encuentra 6 pases y GMAT 5"):
        compare_events(path)
