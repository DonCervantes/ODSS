"""Comparación de la actitud con Basilisk (VAL-ACT-01 y VAL-ACT-02).

La referencia se genera con `tools/generate_basilisk_attitude.py`.
"""

from dataclasses import replace
from pathlib import Path

import pytest

from odss.config import load_scenario
from odss.validation.attitude import (
    ORBIT,
    Comparison,
    attitude_report,
    compare_attitude,
)

ROOT = Path(__file__).parents[1]
REFERENCE = ROOT / "tests" / "data" / "basilisk_attitude.json"
SCENARIO = load_scenario(ROOT / "escenarios" / "frenado_bdot_3u.toml")


@pytest.fixture(scope="module")
def cases() -> dict[str, Comparison]:
    return compare_attitude(SCENARIO, REFERENCE)


def test_orbits_match(cases: dict[str, Comparison]) -> None:
    for case in cases.values():
        assert max(case.position) < 1e-3


def test_free_rotation(cases: dict[str, Comparison]) -> None:
    assert max(cases["free"].attitude) < 1e-4


def test_constant_moment(cases: dict[str, Comparison]) -> None:
    assert max(cases["constant"].attitude) < 2e-3


def test_detumbling(cases: dict[str, Comparison]) -> None:
    case = cases["bdot"]
    assert max(case.attitude[case.t <= ORBIT]) < 0.03
    assert max(case.attitude) < 0.1
    assert max(case.omega) < 1e-3
    assert case.speed[0] > 10.0


def test_report(cases: dict[str, Comparison]) -> None:
    report = attitude_report(SCENARIO, REFERENCE, cases)
    assert [criterion.case for criterion in report.criteria] == [
        "VAL-ACT-01",
        "VAL-ACT-02",
    ]
    assert all(criterion.passed for criterion in report.criteria)
    assert len(report.metrics.rows) == 4
    # Si cambian el escenario o la referencia, hay que regenerar el publicado.
    published = (ROOT / "docs" / "validacion" / "actitud.md").read_text("utf-8")
    for key in ("Escenario (SHA-256)", "Referencia (SHA-256)"):
        assert report.configuration[key] in published


def test_scenario_without_control_is_rejected() -> None:
    with pytest.raises(ValueError, match="debe tener actitud y control"):
        compare_attitude(replace(SCENARIO, control=None), REFERENCE)
