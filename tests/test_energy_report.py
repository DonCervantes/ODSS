"""Reporte de energía por órbita."""

import dataclasses
import math
from pathlib import Path

import numpy as np
import pytest

from odss.config import load_scenario
from odss.io.energy_report import energy_by_orbit, energy_report, total_energy
from odss.io.reports import write_report
from odss.io.results import Results, load_results, run_to_file

ROOT = Path(__file__).parents[1]
TERMS = ("generated", "consumed", "lost", "discarded", "deficit")
PERIOD = 5400.0


@pytest.fixture(scope="module")
def results(tmp_path_factory: pytest.TempPathFactory) -> Results:
    """Ejemplo publicado, con una salida en cada intervalo."""
    folder = tmp_path_factory.mktemp("energia")
    text = (ROOT / "escenarios" / "energia_3u.toml").read_text("utf-8")
    path = folder / "energia.toml"
    path.write_text(text.replace("salida_s = 60", "salida_s = 10"), encoding="utf-8")
    run_to_file(load_scenario(path), folder / "energia.h5")
    return load_results(folder / "energia.h5")


def synthetic(duration: float, step: float) -> Results:
    """Órbita circular inclinada, con potencia constante y carga que baja y sube."""
    t = np.arange(0.0, duration + step / 2, step)
    angle = 2 * math.pi * t / PERIOD + 1.0
    # Plano con 60 grados de inclinación.
    first, second = np.array([1.0, 0.0, 0.0]), np.array([0.0, 0.5, math.sqrt(0.75)])
    r = 7e6 * (np.outer(np.cos(angle), first) + np.outer(np.sin(angle), second))
    v = 7e6 * 2 * math.pi / PERIOD
    v_eci = v * (np.outer(-np.sin(angle), first) + np.outer(np.cos(angle), second))
    series = {
        "OrbitState/r_eci": r,
        "OrbitState/v_eci": v_eci,
        "PowerState/energy": 3.0 * t,
        "PowerState/soc": 0.5 + 0.1 * np.cos(2 * math.pi * t / PERIOD),
        "EnergyBalance/generated": 10.0 * t,
        "EnergyBalance/consumed": 6.0 * t,
        "EnergyBalance/lost": 1.0 * t,
        "EnergyBalance/discarded": 0.5 * t,
        "EnergyBalance/deficit": 0.5 * t,
    }
    return Results(t + 1e8, series, {}, {})


def test_orbits_are_split_where_the_satellite_completes_a_turn() -> None:
    """El periodo no es múltiplo del tiempo entre salidas."""
    orbits = energy_by_orbit(synthetic(13000.0, 100.0 * 13 / 12.9))
    assert [orbit.complete for orbit in orbits] == [True, True, False]
    assert [orbit.start for orbit in orbits] == pytest.approx([0, 5400, 10800])
    assert orbits[0].generated == pytest.approx(54e3)
    assert orbits[0].consumed == pytest.approx(32.4e3)
    assert orbits[0].lost == pytest.approx(5.4e3)
    assert orbits[0].discarded == orbits[0].deficit == pytest.approx(2.7e3)
    assert orbits[0].stored == pytest.approx(16.2e3)
    # Faltan 10 - 6 - 1 - 0.5 + 0.5 - 3 = 0 W en el balance.
    assert orbits[0].residual == pytest.approx(0.0, abs=1e-6)
    assert orbits[0].minimum_charge == pytest.approx(0.4, abs=1e-3)
    assert orbits[0].final_charge == pytest.approx(0.6, abs=1e-3)


@pytest.mark.parametrize("orbits", [1, 3])
def test_whole_orbits_leave_no_remainder(orbits: int) -> None:
    found = energy_by_orbit(synthetic(orbits * PERIOD, 60.0))
    assert [orbit.complete for orbit in found] == [True] * orbits


def test_less_than_one_orbit() -> None:
    (orbit,) = energy_by_orbit(synthetic(600.0, 60.0))
    assert not orbit.complete
    assert orbit.generated == pytest.approx(6000.0)


def test_sparse_outputs_are_rejected() -> None:
    with pytest.raises(ValueError, match="dos salidas por órbita"):
        energy_by_orbit(synthetic(4 * 3000.0, 3000.0))


def test_results_without_energy_are_rejected() -> None:
    results = synthetic(600.0, 60.0)
    del results.series["EnergyBalance/generated"]
    with pytest.raises(ValueError, match="no incluyen la energía"):
        energy_by_orbit(results)


def test_report_matches_the_simulation(results: Results) -> None:
    """Las órbitas suman lo que acumuló la simulación y lo que dan sus potencias."""
    orbits = energy_by_orbit(results)
    assert len(orbits) == 4
    for term in TERMS:
        total = results.series[f"EnergyBalance/{term}"][-1]
        assert sum(getattr(orbit, term) for orbit in orbits) == pytest.approx(total)
        assert getattr(total_energy(results), term) == pytest.approx(total)
    t = results.t - results.t[0]
    for orbit in orbits[:3]:
        inside = (t >= orbit.start) & (t <= orbit.end)
        for name, energy in (("p_gen", orbit.generated), ("p_load", orbit.consumed)):
            power = results.series[f"PowerState/{name}"][inside]
            assert np.trapezoid(power, t[inside]) == pytest.approx(energy, rel=0.01)


def test_report_shows_every_orbit(results: Results, tmp_path: Path) -> None:
    report = energy_report(results)
    (criterion,) = report.criteria
    assert criterion.passed
    names = [row[0] for row in report.metrics.rows]
    assert names == ["1", "2", "3", "4 (parcial)", "**Total**"]
    write_report(report, tmp_path / "energia.md")
    text = (tmp_path / "energia.md").read_text("utf-8")
    assert (
        "| Consumo por modo | reposo, 2,5 W; carga_util, 6 W; transmision, 9 W |"
        in text
    )
    assert "<svg" in (tmp_path / "energia_carga.svg").read_text("utf-8")


def test_unbalanced_energy_fails_the_criterion(results: Results) -> None:
    series = dict(results.series)
    series["EnergyBalance/lost"] = 1.5 * series["EnergyBalance/lost"]
    report = energy_report(dataclasses.replace(results, series=series))
    assert not report.criteria[0].passed


def test_published_report_is_up_to_date(tmp_path: Path) -> None:
    """Si cambian el escenario o el modelo, hay que regenerar el reporte."""
    path = tmp_path / "energia.h5"
    run_to_file(load_scenario(ROOT / "escenarios" / "energia_3u.toml"), path)
    published = (ROOT / "docs" / "validacion" / "energia.md").read_text("utf-8")
    for row in energy_report(load_results(path)).metrics.rows:
        assert f"| {' | '.join(row)} |" in published
