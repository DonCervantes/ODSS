"""Órbita frente a Orekit, con las mismas fuerzas (VAL-ORB-01)."""

from pathlib import Path

import numpy as np
import pytest

from odss.io.reports import write_report
from odss.validation.orekit import OrekitComparison, compare_orekit, orekit_report

DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="module")
def comparisons() -> list[OrekitComparison]:
    return compare_orekit(DATA)


def test_every_orbit_is_compared_for_24_hours(
    comparisons: list[OrekitComparison],
) -> None:
    forces = (
        "J2",
        "gravedad de grado 20",
        "J2 + arrastre",
        "J2 + arrastre con NRLMSISE-00",
        "J2 + arrastre + presión solar + Sol + Luna",
    )
    orbits = ("400 km, 51,6°", "500 km, heliosíncrona", "600 km, 10°")
    found = [(item.forces, item.name) for item in comparisons]
    assert found == [(force, orbit) for force in forces for orbit in orbits]
    for item in comparisons:
        np.testing.assert_array_equal(item.t, 3600.0 * np.arange(25))


def test_difference_is_much_smaller_than_the_limit(
    comparisons: list[OrekitComparison],
) -> None:
    """La meta es 1 m. Aquí se exigen 2 cm, para notar cualquier cambio."""
    for item in comparisons:
        assert 0.0 < np.max(item.position) < 0.02
        assert 0.0 < np.max(item.velocity) < 3e-5


def test_report(comparisons: list[OrekitComparison], tmp_path: Path) -> None:
    report = orekit_report(DATA, comparisons)
    assert [criterion.passed for criterion in report.criteria] == [True] * 5
    assert {criterion.limit for criterion in report.criteria} == {1.0}
    write_report(report, tmp_path / "orekit.md")
    text = (tmp_path / "orekit.md").read_text("utf-8")
    assert text.count("| VAL-ORB-01 |") == 5
    assert "| gravedad de grado 20 | 600 km, 10° |" in text
