"""Precesión del nodo frente a SGP4 (VAL-ORB-02)."""

import math
from pathlib import Path

import numpy as np
import pytest

from odss.core.constants import J2, MU_EARTH, R_EARTH
from odss.io.reports import write_report
from odss.validation.orbit import NodeComparison, compare_nodes, node_report

REFERENCE = Path(__file__).parent / "data" / "sgp4_orbits.json"
ORBITS = {
    "400 km, 51,6°": (400e3, 51.6),
    "500 km, 97,4°": (500e3, 97.4),
    "600 km, 10°": (600e3, 10.0),
}


@pytest.fixture(scope="module")
def comparisons() -> list[NodeComparison]:
    return compare_nodes(REFERENCE)


def test_every_orbit_is_compared_with_both_models(
    comparisons: list[NodeComparison],
) -> None:
    found = [(item.model, item.name) for item in comparisons]
    assert found == [(model, name) for model in ("sgp4", "sgp4_j2") for name in ORBITS]


def test_node_precession_is_within_sgp4_accuracy(
    comparisons: list[NodeComparison], tmp_path: Path
) -> None:
    """VAL-ORB-02: menos de 1 km entre los planos al cabo de 24 h."""
    report = node_report(REFERENCE, comparisons)
    assert [criterion.passed for criterion in report.criteria] == [True] * 3
    assert {criterion.limit for criterion in report.criteria} == {1000.0}
    for item in comparisons:
        assert np.max(item.position) < 1000.0
    write_report(report, tmp_path / "precesion.md")
    text = (tmp_path / "precesion.md").read_text("utf-8")
    assert "| 600 km, 10° | SGP4, solo J2 |" in text


def test_the_difference_comes_from_what_odss_does_not_include(
    comparisons: list[NodeComparison],
) -> None:
    """Con solo J2 y las mismas constantes, casi desaparece."""
    for item in comparisons[3:]:
        assert abs(item.daily_separation) < 10.0
        assert np.max(item.position) < 20.0


def test_rates_and_separation_agree_with_the_first_order_formula(
    comparisons: list[NodeComparison],
) -> None:
    for item in comparisons:
        altitude, degrees = ORBITS[item.name]
        a, i = R_EARTH + altitude, math.radians(degrees)
        scale = 1.5 * J2 * math.sqrt(MU_EARTH / a**3) * (R_EARTH / a) ** 2
        for rate in (item.rate, item.reference_rate):
            assert rate == pytest.approx(-scale * math.cos(i), abs=0.005 * scale)
        expected = (item.rate - item.reference_rate) * 86400 * a * math.sin(i)
        assert item.daily_separation == pytest.approx(expected, rel=0.01, abs=0.1)
