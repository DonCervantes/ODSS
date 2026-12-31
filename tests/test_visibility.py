"""Pases sobre estaciones terrenas (VAL-COM-02)."""

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from odss.config import load_scenario
from odss.core.constants import R_EARTH
from odss.io.passes import passes_by_station
from odss.io.results import Results, load_results, run_to_file
from odss.models.visibility import Array, GroundStation, find_passes

OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_passes.json").read_text("utf-8")
)
RADIUS = R_EARTH + 500e3
RATE = 1.0e-3
"""Velocidad angular del satélite respecto a la Tierra [rad/s]."""


def scenario_text(case: dict[str, Any], output_step: int) -> str:
    stations = "".join(
        f'[[estaciones]]\nnombre = "{name}"\nlatitud_deg = {latitude}\n'
        f"longitud_deg = {longitude}\naltura_m = {height}\n"
        f"elevacion_minima_deg = {minimum}\n"
        for name, latitude, longitude, height, minimum in OREKIT["stations"]
    )
    return (
        "version = 1\n[simulacion]\ninicio = 2025-03-01T00:00:00Z\n"
        f"duracion_s = {OREKIT['duration']}\nintervalo_s = 60\n"
        f"salida_s = {output_step}\n[orbita]\n"
        f"altitud_km = {case['altitude'] / 1e3}\n"
        f"inclinacion_deg = {case['inclination']}\nraan_deg = {case['node']}\n"
        f"{stations}"
    )


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["name"])
@pytest.mark.parametrize("output_step", [60, 120])
def test_passes_match_orekit(
    case: dict[str, Any], output_step: int, tmp_path: Path
) -> None:
    """VAL-COM-02: 24 horas, cada programa con su propia propagación con J2."""
    path = tmp_path / "e.toml"
    path.write_text(scenario_text(case, output_step), encoding="utf-8")
    run_to_file(load_scenario(path), tmp_path / "e.h5")
    found = passes_by_station(load_results(tmp_path / "e.h5"))
    assert list(found) == [station[0] for station in OREKIT["stations"]]
    # El criterio es 1 s. El error de interpolación crece con el tiempo entre salidas.
    tolerance = 0.002 if output_step == 60 else 0.02
    for name, expected in case["passes"].items():
        passes = found[name]
        rises, ends = expected["rises"], list(expected["sets"])
        assert len(passes) == len(rises)
        assert [item.start for item in passes] == pytest.approx(rises, abs=tolerance)
        if len(ends) < len(rises):  # El último pase sigue al terminar el día.
            ends.append(OREKIT["duration"])
            assert not passes[-1].complete
        assert [item.end for item in passes] == pytest.approx(ends, abs=tolerance)
        for item, peak in zip(passes, expected["peaks"], strict=True):
            assert item.culmination == pytest.approx(peak[0], abs=0.05)
            assert item.max_elevation == pytest.approx(peak[1], abs=1e-5)
            assert item.distance == pytest.approx(peak[2], abs=20.0)


def equatorial(t: Array, start: float = -1.0) -> tuple[Array, Array]:
    """Órbita circular sobre el ecuador, que pasa por la longitud 0 en -start/RATE."""
    angle = start + RATE * t
    zero = np.zeros_like(t)
    r = RADIUS * np.stack((np.cos(angle), np.sin(angle), zero), axis=-1)
    v = RADIUS * RATE * np.stack((-np.sin(angle), np.cos(angle), zero), axis=-1)
    return r, v


def station(minimum: float = 10.0) -> GroundStation:
    return GroundStation.from_degrees("ecuador", 0.0, 0.0, 0.0, minimum)


def half_width(minimum: float) -> float:
    """Ángulo geocéntrico entre el cenit y la elevación mínima [rad]."""
    elevation = math.radians(minimum)
    return math.acos(R_EARTH * math.cos(elevation) / RADIUS) - elevation


@pytest.mark.parametrize("minimum", [0.0, 5.0, 10.0, 40.0, 80.0])
def test_distance_follows_the_closed_form(minimum: float) -> None:
    """Expresión de la sección 6.7. En el ecuador, el elipsoide es un círculo."""
    angle = half_width(minimum)
    r = RADIUS * np.array([math.cos(angle), math.sin(angle), 0.0])
    elevation, distance = station().look(r)
    e = math.radians(minimum)
    expected = math.sqrt(RADIUS**2 - (R_EARTH * math.cos(e)) ** 2)
    expected -= R_EARTH * math.sin(e)
    assert float(elevation) == pytest.approx(e, abs=1e-9)
    assert float(distance) == pytest.approx(expected, rel=1e-9)


@pytest.mark.parametrize("spacing", [30.0, 120.0])
@pytest.mark.parametrize("minimum", [0.0, 10.0, 80.0])
def test_pass_matches_the_closed_form(spacing: float, minimum: float) -> None:
    """Con 80 grados, el pase dura menos que el tiempo entre muestras de 120 s."""
    t = np.arange(0.0, 2101.0, spacing)
    (found,) = find_passes(t + 8e8, *equatorial(t), station(minimum))
    half = half_width(minimum) / RATE
    assert found.start - 8e8 == pytest.approx(1000.0 - half, abs=0.01)
    assert found.end - 8e8 == pytest.approx(1000.0 + half, abs=0.01)
    assert found.culmination - 8e8 == pytest.approx(1000.0, abs=0.01)
    assert found.max_elevation == pytest.approx(math.pi / 2, abs=1e-3)
    assert found.distance == pytest.approx(500e3, abs=10.0)
    assert found.complete
    if minimum == 80.0:
        assert 2 * half < 120.0


def test_passes_cut_by_the_ends_of_the_data() -> None:
    t = np.arange(0.0, 601.0, 60.0)
    (rising,) = find_passes(t, *equatorial(t, -0.5), station())
    assert not rising.complete
    assert rising.end == 600.0
    assert rising.culmination == pytest.approx(500.0, abs=0.01)
    (setting,) = find_passes(t, *equatorial(t, 0.1), station())
    assert (setting.start, setting.culmination) == (0.0, 0.0)
    assert not setting.complete
    (whole,) = find_passes(t[:4], *equatorial(t[:4], -0.1), station())
    assert (whole.start, whole.end, whole.complete) == (0.0, 180.0, False)


def test_satellite_that_is_never_visible() -> None:
    t = np.arange(0.0, 6301.0, 60.0)
    pole = GroundStation.from_degrees("polo", 90.0, 0.0, 0.0, 0.0)
    assert find_passes(t, *equatorial(t), pole) == []


def test_sparse_samples_are_rejected() -> None:
    t = np.arange(0.0, 1300.0, 121.0)
    with pytest.raises(ValueError, match="separadas 120 s como máximo"):
        find_passes(t, *equatorial(t), station())
    with pytest.raises(ValueError, match="al menos dos muestras"):
        find_passes(t[:1], *equatorial(t[:1]), station())


@pytest.mark.parametrize(
    ("values", "error"),
    [
        ((91.0, 0.0, 0.0, 0.0), "latitud"),
        ((math.nan, 0.0, 0.0, 0.0), "latitud"),
        ((0.0, math.inf, 0.0, 0.0), "longitud"),
        ((0.0, 0.0, math.nan, 0.0), "altura"),
        ((0.0, 0.0, 0.0, 90.0), "elevación mínima"),
        ((0.0, 0.0, 0.0, -1.0), "elevación mínima"),
    ],
)
def test_invalid_stations_are_rejected(
    values: tuple[float, float, float, float], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        GroundStation.from_degrees("x", *values)


def test_saved_geometry_agrees_with_the_passes(tmp_path: Path) -> None:
    """La elevación guardada supera el mínimo justo durante los pases."""
    path = Path(__file__).parents[1] / "escenarios" / "pases_cu.toml"
    run_to_file(load_scenario(path), tmp_path / "e.h5")
    results = load_results(tmp_path / "e.h5")
    t = results.t - results.t[0]
    elevation = results.series["StationView/elevation"]
    distance = results.series["StationView/distance"]
    assert elevation.shape == distance.shape == (1441, 2)
    found = passes_by_station(results)
    for k, (name, minimum) in enumerate(
        (("Ciudad Universitaria", 10), ("Svalbard", 5))
    ):
        inside = np.zeros(len(t), dtype=bool)
        for item in found[name]:
            inside |= (t >= item.start) & (t <= item.end)
        visible = elevation[:, k] >= math.radians(minimum)
        np.testing.assert_array_equal(visible, inside)
        assert inside.any()
        assert np.max(distance[inside, k]) < 2.3e6


def test_results_without_stations_are_rejected() -> None:
    with pytest.raises(ValueError, match="no tiene estaciones"):
        passes_by_station(Results(np.zeros(2), {}, {}, {"scenario": "version = 1"}))
