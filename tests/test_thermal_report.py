"""Reporte de temperaturas y violaciones de los límites (REQ-THM-002)."""

import math
from pathlib import Path

import numpy as np
import pytest

from odss.config import load_scenario
from odss.io.reports import write_report
from odss.io.results import Results, load_results, run_to_file
from odss.io.thermal_report import thermal_report, thermal_violations

ROOT = Path(__file__).parents[1]
EXAMPLE = ROOT / "escenarios" / "termico_3u.toml"


@pytest.fixture(scope="module")
def results(tmp_path_factory: pytest.TempPathFactory) -> Results:
    """Ejemplo publicado."""
    path = tmp_path_factory.mktemp("termico") / "termico.h5"
    run_to_file(load_scenario(EXAMPLE), path)
    return load_results(path)


def synthetic(limits: str, *columns: list[float], step: float = 10.0) -> Results:
    """Resultados con las temperaturas dadas [°C]. Todos los nodos son iguales."""
    nodes = "".join(
        f'[[termico.nodos]]\nnombre = "nodo {k}"\n{limits}\n'
        for k in range(1, len(columns) + 1)
    )
    temperature = np.array(columns, dtype=float).T + 273.15
    series = {"ThermalState/temperature": temperature}
    t = 1e8 + step * np.arange(len(temperature))
    return Results(t, series, {}, {"scenario": nodes})


BOTH = "temperatura_minima_c = 0\ntemperatura_maxima_c = 40"


def test_known_violations_are_found() -> None:
    """Una por debajo y otra por encima, con cruces a mitad de intervalo."""
    found = thermal_violations(synthetic(BOTH, [10, -10, -30, 10, 30, 50, 30]))
    assert [(v.minimum, v.ongoing) for v in found] == [(True, False), (False, False)]
    cold, hot = found
    assert (cold.start, cold.end) == pytest.approx((5.0, 27.5))
    assert (cold.worst, cold.excess) == pytest.approx((-30.0, 30.0))
    assert (hot.start, hot.end) == pytest.approx((45.0, 55.0))
    assert (hot.worst, hot.excess) == pytest.approx((50.0, 10.0))


def test_repeated_violations_are_separate_and_in_order() -> None:
    values = [20.0, 60.0, 20.0, -20.0, 20.0, 60.0, 20.0]
    found = thermal_violations(synthetic(BOTH, values))
    assert [v.minimum for v in found] == [False, True, False]
    assert [v.start for v in found] == pytest.approx([5.0, 25.0, 45.0])


def test_violation_at_the_start_and_at_the_end() -> None:
    found = thermal_violations(synthetic(BOTH, [-10, 10, 10, 50]))
    assert (found[0].start, found[0].end) == pytest.approx((0.0, 5.0))
    assert not found[0].ongoing
    assert (found[1].start, found[1].end) == pytest.approx((20 + 10 * 0.75, 30.0))
    assert found[1].ongoing
    (whole,) = thermal_violations(synthetic(BOTH, [-10, -5, -8]))
    assert (whole.start, whole.end, whole.ongoing) == (0.0, 20.0, True)
    assert whole.worst == pytest.approx(-10.0)


@pytest.mark.parametrize(
    ("limits", "expected"),
    [
        ("", []),
        ("temperatura_minima_c = 0", [("nodo 2", True)]),
        ("temperatura_maxima_c = 40", [("nodo 1", False)]),
        (BOTH, [("nodo 1", False), ("nodo 2", True)]),
    ],
)
def test_each_node_uses_its_own_temperature_and_limits(
    limits: str, expected: list[tuple[str, bool]]
) -> None:
    found = thermal_violations(synthetic(limits, [20, 60, 20], [20, -20, 20]))
    assert [(v.node, v.minimum) for v in found] == expected


def test_staying_within_the_limits_is_not_a_violation() -> None:
    values = [8.0, 24.0, 32.0, 16.0]
    assert thermal_violations(synthetic(BOTH, values)) == []


def test_results_without_temperature_are_rejected() -> None:
    results = synthetic(BOTH, [10, 10])
    results.series.clear()
    with pytest.raises(ValueError, match="no incluyen la temperatura"):
        thermal_violations(results)


def test_example_reports_the_cold_battery(results: Results, tmp_path: Path) -> None:
    report = thermal_report(results)
    assert [criterion.passed for criterion in report.criteria] == [True, True, False]
    celsius = results.series["ThermalState/temperature"][:, 2] - 273.15
    assert report.criteria[2].measured == pytest.approx(-min(celsius))
    found = thermal_violations(results)
    assert {item.node for item in found} == {"bateria"}
    # El tiempo total coincide con la fracción de salidas por debajo de cero.
    total = sum(item.end - item.start for item in found)
    assert total == pytest.approx(60.0 * np.sum(celsius < 0.0), abs=60.0 * len(found))
    write_report(report, tmp_path / "temperatura.md")
    text = (tmp_path / "temperatura.md").read_text("utf-8")
    assert "## Violaciones" in text
    for k in (1, 2, 3):
        assert "<svg" in (tmp_path / f"temperatura_{k}.svg").read_text("utf-8")


def test_a_node_without_limits_has_no_criterion(tmp_path: Path) -> None:
    """También con un solo límite, y sin ninguna violación."""
    text = EXAMPLE.read_text("utf-8")
    text = text.replace("duracion_s = 33300 ", "duracion_s = 600 ")
    for old in ("temperatura_minima_c = -40 ", "temperatura_maxima_c = 45"):
        assert old in text
        text = text.replace(old, "# ")
    text = text.replace("temperatura_minima_c = -30 ", "# ")
    text = text.replace("temperatura_maxima_c = 85", "", 1)
    path = tmp_path / "e.toml"
    path.write_text(text, encoding="utf-8")
    run_to_file(load_scenario(path), tmp_path / "e.h5")
    report = thermal_report(load_results(tmp_path / "e.h5"))
    assert [row[1] for row in report.metrics.rows] == [
        "sin límites",
        "máximo 85",
        "mínimo 0",
    ]
    assert report.metrics.rows[0][-1] == "-"
    assert [criterion.passed for criterion in report.criteria] == [True, True]
    assert report.details[0][1].rows[0][0] == "Ninguna"


def test_finer_outputs_find_the_same_violations(
    results: Results, tmp_path: Path
) -> None:
    """La interpolación entre salidas de 60 s basta para el ejemplo."""
    path = tmp_path / "e.toml"
    text = EXAMPLE.read_text("utf-8").replace("salida_s = 60", "salida_s = 10")
    path.write_text(text, encoding="utf-8")
    run_to_file(load_scenario(path), tmp_path / "e.h5")
    fine = thermal_violations(load_results(tmp_path / "e.h5"))
    coarse = thermal_violations(results)
    assert len(fine) == len(coarse) > 1
    for a, b in zip(fine, coarse, strict=True):
        assert math.dist((a.start, a.end), (b.start, b.end)) < 2.0
        assert a.excess == pytest.approx(b.excess, abs=0.01)


def test_published_report_is_up_to_date(results: Results) -> None:
    """Si cambian el escenario o el modelo, hay que regenerar el reporte."""
    published = (ROOT / "docs" / "validacion" / "temperatura.md").read_text("utf-8")
    report = thermal_report(results)
    for table in (report.metrics, report.details[0][1]):
        for row in table.rows:
            assert f"| {' | '.join(row)} |" in published
