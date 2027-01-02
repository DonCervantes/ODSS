"""Cálculos manuales (VAL-ORB-03, VAL-EPS-01, VAL-THM-01 y VAL-COM-01)."""

from pathlib import Path

import pytest

from odss.io.reports import write_report
from odss.validation.manual import ManualComparison, compare_manual, manual_report


@pytest.fixture(scope="module")
def comparisons() -> list[ManualComparison]:
    return compare_manual()


@pytest.mark.parametrize(
    ("case", "conditions", "value"),
    [
        # 5553,624 s / π · arccos(0,338443), y el arco es de 1,225534 rad.
        ("VAL-ORB-03", "β = 0°", 2166.467),
        # 5553,624 s / π · arccos(0,338443 / cos 60°), con 0,827271 rad.
        ("VAL-ORB-03", "β = 60°", 1462.428),
        ("VAL-ORB-03", "β = 75°", 0.0),
        # 0,3 · 0,02 m² · 1386,112 W/m² · (5553,624 - 2166,467) s.
        ("VAL-EPS-01", "β = 0°, incidencia de 0°", 28.1699),
        # (51,5139 W / 4,11102e-9 W/K⁴)^(1/4).
        ("VAL-THM-01", "Incidencia de 0°, desde 150 K", 334.575),
        # 20 log10(4π · 500 000 m · 437 000 000 Hz / 299 792 458 m/s).
        ("VAL-COM-01", "437 MHz, 500 km", 139.2368),
    ],
)
def test_formulas_match_a_calculator(
    comparisons: list[ManualComparison], case: str, conditions: str, value: float
) -> None:
    (found,) = [
        item.expected
        for item in comparisons
        if (item.case, item.conditions) == (case, conditions)
    ]
    assert found == pytest.approx(value, rel=3e-6)


def test_differences_are_much_smaller_than_the_limits(
    comparisons: list[ManualComparison], tmp_path: Path
) -> None:
    """Diez veces menores, para notar cualquier cambio."""
    report = manual_report(comparisons)
    cases = [criterion.case for criterion in report.criteria]
    assert cases == ["VAL-ORB-03", "VAL-EPS-01", "VAL-THM-01", "VAL-COM-01"]
    for criterion in report.criteria:
        assert 0.0 < criterion.measured < 0.1 * criterion.limit
    write_report(report, tmp_path / "manuales.md")
    text = (tmp_path / "manuales.md").read_text("utf-8")
    assert "| VAL-ORB-03 | β = 75° | 0 s | 0 s | 0 s |" in text
