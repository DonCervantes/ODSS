"""Pruebas de la escritura y lectura de resultados."""

import tomllib
from dataclasses import dataclass, field
from pathlib import Path

import h5py
import numpy as np
import pytest

import odss
from odss.config import load_scenario
from odss.core.bus import Bus
from odss.core.elements import OrbitalElements, elements_to_state
from odss.core.eop import bundled_eop
from odss.core.frames import itrf_to_gcrf_state
from odss.core.messages import Array, Message, OrbitState
from odss.io import results
from odss.io.results import ResultWriter, load_results, run_to_file

SCENARIO = """\
# Comentario con acentos: órbita de prueba.
version = 1
[simulacion]
inicio = 2025-03-01T00:00:00Z
duracion_s = 3600
intervalo_s = 60
salida_s = 120
semilla = 5
[orbita]
altitud_km = 500
inclinacion_deg = 97.4
"""


@dataclass(frozen=True, slots=True, eq=False)
class Sample(Message):
    value: float = field(metadata={"unit": "W"})
    vector: Array = field(metadata={"shape": (2,), "unit": "K"})


@pytest.fixture
def scenario_path(tmp_path: Path) -> Path:
    path = tmp_path / "escenario.toml"
    path.write_text(SCENARIO, encoding="utf-8")
    return path


def test_operating_mode_is_saved(tmp_path: Path) -> None:
    """Los mensajes programados también se guardan."""
    example = Path(__file__).parents[1] / "escenarios" / "energia_3u.toml"
    text = example.read_text("utf-8")
    for old, new in (("16680", "1200"), ("3000", "300"), ("6000", "600")):
        text = text.replace(f"= {old}", f"= {new}")
    path = tmp_path / "energia.toml"
    path.write_text(text.replace("= 6600", "= 900"), encoding="utf-8")
    run_to_file(load_scenario(path), tmp_path / "energia.h5")
    series = load_results(tmp_path / "energia.h5").series
    modes = series["OperatingMode/index"]
    assert modes.tolist() == [0.0] * 5 + [1.0] * 5 + [2.0] * 5 + [0.0] * 6
    loads = np.array([2.5, 6.0, 9.0])[modes.astype(int)]
    np.testing.assert_array_equal(series["PowerState/p_load"], loads)
    consumed = series["EnergyBalance/consumed"]
    assert consumed[-1] == pytest.approx(300 * (2.5 + 6.0 + 9.0 + 2.5))


def test_file_contains_the_same_values_as_the_simulation(
    scenario_path: Path, tmp_path: Path
) -> None:
    scenario = load_scenario(scenario_path)
    times: list[float] = []
    positions: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        times.append(t)
        positions.append(bus.latest(OrbitState).r_eci)

    scenario.simulation().run(record)
    run_to_file(scenario, tmp_path / "salida.h5")
    loaded = load_results(tmp_path / "salida.h5")
    np.testing.assert_array_equal(loaded.t, times)
    np.testing.assert_array_equal(loaded.series["OrbitState/r_eci"], positions)
    assert loaded.series["OrbitState/v_eci"].shape == (31, 3)
    assert loaded.units == {
        "OrbitState/r_eci": "m",
        "OrbitState/v_eci": "m/s",
        "EarthFixedState/r_ecef": "m",
        "EarthFixedState/v_ecef": "m/s",
        "OsculatingElements/a": "m",
        "OsculatingElements/e": "-",
        "OsculatingElements/i": "rad",
        "OsculatingElements/raan": "rad",
        "OsculatingElements/argp": "rad",
        "OsculatingElements/nu": "rad",
    }


def test_every_orbit_output_describes_the_same_state(
    scenario_path: Path, tmp_path: Path
) -> None:
    """REQ-ORB-005: ECI, ECEF y elementos del mismo instante son equivalentes."""
    run_to_file(load_scenario(scenario_path), tmp_path / "salida.h5")
    loaded = load_results(tmp_path / "salida.h5")
    data = loaded.series
    names = ("a", "e", "i", "raan", "argp", "nu")
    for k, t in enumerate(loaded.t):
        r, v = data["OrbitState/r_eci"][k], data["OrbitState/v_eci"][k]
        r_back, v_back = itrf_to_gcrf_state(
            t,
            bundled_eop().at(t),
            data["EarthFixedState/r_ecef"][k],
            data["EarthFixedState/v_ecef"][k],
        )
        np.testing.assert_allclose(r_back, r, atol=1e-6)
        np.testing.assert_allclose(v_back, v, atol=1e-9)
        elements = [data[f"OsculatingElements/{name}"][k] for name in names]
        r_back, v_back = elements_to_state(OrbitalElements(*elements))
        np.testing.assert_allclose(r_back, r, atol=1e-2)
        np.testing.assert_allclose(v_back, v, atol=1e-5)


def test_file_describes_how_it_was_made(scenario_path: Path, tmp_path: Path) -> None:
    """REQ-SYS-007: el archivo incluye la configuración y la versión."""
    run_to_file(load_scenario(scenario_path), tmp_path / "salida.h5")
    attributes = load_results(tmp_path / "salida.h5").attributes
    assert attributes["scenario"] == SCENARIO
    assert tomllib.loads(attributes["scenario"])["orbita"]["altitud_km"] == 500
    assert attributes["odss_version"] == odss.__version__
    assert attributes["start"] == "2025-03-01T00:00:00+00:00"
    assert attributes["seed"] == 5
    assert attributes["eop_sha256"] == bundled_eop().sha256
    assert "numpy" in attributes["libraries"]


def test_the_saved_scenario_reproduces_the_file(
    scenario_path: Path, tmp_path: Path
) -> None:
    """REQ-SYS-006: repetir desde el propio resultado da los mismos bytes."""
    first, second = tmp_path / "a.h5", tmp_path / "b.h5"
    run_to_file(load_scenario(scenario_path), first)
    recovered = tmp_path / "recuperado.toml"
    text = load_results(first).attributes["scenario"]
    recovered.write_text(text, encoding="utf-8")
    run_to_file(load_scenario(recovered), second)
    assert first.read_bytes() == second.read_bytes()


def test_existing_results_are_not_replaced_by_accident(
    scenario_path: Path, tmp_path: Path
) -> None:
    path = tmp_path / "salida.h5"
    path.write_text("importante", encoding="utf-8")
    scenario = load_scenario(scenario_path)
    with pytest.raises(FileExistsError, match="Ya existe"):
        run_to_file(scenario, path)
    assert path.read_text(encoding="utf-8") == "importante"
    run_to_file(scenario, path, overwrite=True)
    assert len(load_results(path).t) == 31


@pytest.mark.parametrize("batch", [1, 4, 7, 100])
def test_batches_do_not_change_the_data(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, batch: int
) -> None:
    monkeypatch.setattr(results, "BATCH", batch)
    bus = Bus()
    with ResultWriter(tmp_path / "x.h5", [Sample], {}) as writer:
        for k in range(10):
            bus.publish(Sample(float(k), k / 2, np.array([k, -k], dtype=float)))
            writer.record(float(k), bus)
    loaded = load_results(tmp_path / "x.h5")
    np.testing.assert_array_equal(loaded.t, range(10))
    np.testing.assert_array_equal(loaded.series["Sample/value"], np.arange(10) / 2)
    np.testing.assert_array_equal(loaded.series["Sample/vector"][9], [9, -9])


@dataclass(frozen=True, slots=True, eq=False)
class Nodes(Message):
    values: Array = field(metadata={"shape": (None,), "unit": "K"})


@pytest.mark.parametrize("size", [1, 3])
def test_series_of_variable_size(tmp_path: Path, size: int) -> None:
    bus = Bus()
    with ResultWriter(tmp_path / "x.h5", [Nodes], {}) as writer:
        for k in range(4):
            bus.publish(Nodes(float(k), np.full(size, float(k))))
            writer.record(float(k), bus)
    loaded = load_results(tmp_path / "x.h5")
    assert loaded.series["Nodes/values"].shape == (4, size)
    assert loaded.units["Nodes/values"] == "K"
    with pytest.raises(ValueError, match="debe tener forma"):
        Nodes(0.0, np.zeros((2, 2)))


def test_an_interrupted_run_only_leaves_a_partial_file(tmp_path: Path) -> None:
    path = tmp_path / "x.h5"
    bus = Bus()
    with pytest.raises(RuntimeError, match="fallo"):
        with ResultWriter(path, [Sample], {}) as writer:
            bus.publish(Sample(1.0, 2.0, np.zeros(2)))
            writer.record(1.0, bus)
            raise RuntimeError("fallo")
    assert not path.exists()
    partial = load_results(tmp_path / "x.h5.partial")
    np.testing.assert_array_equal(partial.series["Sample/value"], [2.0])


def test_an_interrupted_replacement_keeps_the_previous_file(tmp_path: Path) -> None:
    path = tmp_path / "x.h5"
    path.write_text("importante", encoding="utf-8")
    with pytest.raises(RuntimeError):
        with ResultWriter(path, [Sample], {}, overwrite=True):
            raise RuntimeError("fallo")
    assert path.read_text(encoding="utf-8") == "importante"


def test_unknown_format_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "x.h5"
    with h5py.File(path, "w") as file:
        file.attrs["format_version"] = 99
    with pytest.raises(ValueError, match="formato 99"):
        load_results(path)
