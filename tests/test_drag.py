"""Pruebas de la atmósfera y del arrastre."""

import json
import math
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import erfa
import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.constants import MU_EARTH, OMEGA_EARTH, R_EARTH
from odss.core.elements import state_to_elements
from odss.core.eop import bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.integrators import DOP853
from odss.core.messages import Array, OrbitState
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.atmosphere import (
    VALLADO_LAYERS,
    ExponentialAtmosphere,
    Layer,
    geodetic_altitude,
)
from odss.models.drag import Drag
from odss.models.orbit import OrbitDynamics, ReentryError

OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_drag_orbits.json").read_text("utf-8")
)
T0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
Z = np.array([0.0, 0.0, 1.0])


def simulate(
    dynamics: OrbitDynamics, y0: Array, duration: float, every: int = 60
) -> Array:
    rows: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        orbit = bus.latest(OrbitState)
        rows.append(np.concatenate((orbit.r_eci, orbit.v_eci)))

    integrator = DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 3, first_step=60.0)
    Simulation(
        dynamics, y0, integrator, [], T0, duration, 60.0, output_every=every
    ).run(record)
    return np.array(rows)


@pytest.mark.parametrize("layer", VALLADO_LAYERS, ids=lambda layer: str(layer.base))
def test_density_at_the_reference_altitudes(layer: Layer) -> None:
    assert ExponentialAtmosphere().density(layer.base) == layer.density


def test_density_between_and_outside_the_layers() -> None:
    atmosphere = ExponentialAtmosphere()
    # A una altura de escala de la base, la densidad baja por un factor e.
    assert atmosphere.density(563.822e3) == pytest.approx(6.967e-13 / math.e)
    assert atmosphere.density(1268e3) == pytest.approx(3.019e-15 / math.e)
    assert atmosphere.density(-5e6) == 1.225
    heights = np.arange(0.0, 1500e3, 500.0)
    assert np.all(np.diff([atmosphere.density(h) for h in heights]) < 0)


def test_a_single_layer_extends_below_its_base() -> None:
    atmosphere = ExponentialAtmosphere((Layer(500e3, 1e-12, 60e3),))
    assert atmosphere.density(440e3) == pytest.approx(math.e * 1e-12)


@pytest.mark.parametrize(
    ("layers", "error"),
    [
        ((), "al menos una capa"),
        ((Layer(0.0, 1.0, math.nan),), "finitos"),
        ((Layer(0.0, 0.0, 1.0),), "positivas"),
        ((Layer(0.0, 1.0, -1.0),), "positivas"),
        ((Layer(1.0, 1.0, 1.0), Layer(1.0, 1.0, 1.0)), "orden de altitud"),
    ],
)
def test_invalid_atmospheres_are_rejected(
    layers: tuple[Layer, ...], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        ExponentialAtmosphere(layers)


@pytest.mark.parametrize("height", [0.0, 100e3, 400e3, 2000e3])
def test_geodetic_altitude_matches_erfa(height: float) -> None:
    for latitude in np.radians([-90, -60, -45, -10, 0, 30, 51.6, 89.9, 90]):
        r = erfa.gd2gc(1, 0.7, latitude, height)
        assert geodetic_altitude(r, Z) == pytest.approx(height, abs=1e-3)


def test_acceleration_opposes_the_velocity_relative_to_the_air() -> None:
    drag = Drag(4.0, 0.03, 2.2, ExponentialAtmosphere((Layer(0.0, 1e-12, 1e12),)))
    r, v = np.array([7e6, 0.0, 0.0]), np.array([0.0, 5000.0, 5000.0])
    relative = v - np.cross(OMEGA_EARTH * Z, r)
    expected = -0.5 * 1e-12 * 2.2 * 0.03 / 4.0 * np.linalg.norm(relative) * relative
    np.testing.assert_allclose(drag.acceleration(r, v, Z), expected, rtol=1e-5)
    # Un satélite que gira con la Tierra no siente arrastre.
    still = drag.acceleration(r, np.cross(OMEGA_EARTH * Z, r), Z)
    np.testing.assert_allclose(still, 0.0, atol=1e-25)


@pytest.mark.parametrize("sign", [1, -1], ids=["directa", "retrógrada"])
def test_decay_rate_matches_the_circular_orbit_formula(sign: int) -> None:
    """Decaimiento de una órbita circular (Vallado 2013, sección 9.6.2).

    ``da/dt = -rho (Cd A / m) v_rel² a² v / mu``. Con densidad uniforme y órbita
    ecuatorial, la velocidad relativa al aire es constante.
    """
    density, ballistic = 1e-12, 2.2 * 0.03 / 4.0
    atmosphere = ExponentialAtmosphere((Layer(0.0, density, 1e12),))
    dynamics = OrbitDynamics(j2=False, drag=Drag(4.0, 0.03, 2.2, atmosphere))
    a = R_EARTH + 500e3
    v = math.sqrt(MU_EARTH / a)
    pole = gcrf_to_itrf_matrix(T0, bundled_eop().at(T0))[2]
    east = np.cross(pole, [1.0, 0.0, 0.0])
    east /= np.linalg.norm(east)
    y0 = np.concatenate((a * np.cross(east, pole), sign * v * east))
    y = simulate(dynamics, y0, 86400.0)
    change = state_to_elements(y[-1, :3], y[-1, 3:]).a - a
    relative = v - sign * OMEGA_EARTH * a
    expected = -density * ballistic * relative**2 * a**2 * v / MU_EARTH * 86400.0
    assert change == pytest.approx(expected, rel=2e-3)


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["name"])
def test_matches_orekit_for_24_hours(case: dict[str, Any]) -> None:
    """Mismas fuerzas y misma capa de densidad: menos de 1 cm de diferencia."""
    atmosphere = ExponentialAtmosphere((Layer(*case["layer"]),))
    drag = Drag(OREKIT["mass"], OREKIT["area"], OREKIT["coefficient"], atmosphere)
    y = simulate(OrbitDynamics(drag=drag), np.array(case["initial"]), 86400.0)
    error = y[1:] - np.array(case["hourly"])
    assert len(error) == 24
    assert np.linalg.norm(error[:, :3], axis=1).max() < 0.01
    assert np.linalg.norm(error[:, 3:], axis=1).max() < 1e-5


def test_reentry_stops_the_simulation() -> None:
    a = R_EARTH + 130e3
    y0 = np.array([a, 0, 0, 0, 0, math.sqrt(MU_EARTH / a)])
    dynamics = OrbitDynamics(drag=Drag(4.0, 0.03, 2.2))
    with pytest.raises(ReentryError, match="reentró"):
        simulate(dynamics, y0, 86400.0)


def test_drag_needs_earth_orientation_even_without_j2() -> None:
    late = tt_from_utc(datetime(2027, 1, 1, tzinfo=UTC))
    dynamics = OrbitDynamics(j2=False, drag=Drag(4.0, 0.03, 2.2))
    with pytest.raises(ValueError, match="fuera de los datos EOP"):
        dynamics.validate(late, late + 60.0)


@pytest.mark.parametrize("values", [(0, 1, 1), (1, -1, 1), (1, 1, math.nan)])
def test_invalid_satellites_are_rejected(values: tuple[float, float, float]) -> None:
    with pytest.raises(ValueError, match="deben ser positivos"):
        Drag(*values)
