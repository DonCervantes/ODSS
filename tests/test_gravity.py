"""Pruebas de la gravedad central y de J2."""

import json
import math
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.constants import J2, MU_EARTH, R_EARTH
from odss.core.integrators import DOP853, RK4, Array
from odss.core.messages import OrbitState
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.gravity import central_gravity, j2_gravity
from odss.models.orbit import OrbitDynamics

Z = np.array([0.0, 0.0, 1.0])
ATOL = (1e-8,) * 3 + (1e-12,) * 3
OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_j2_orbits.json").read_text("utf-8")
)
T0 = tt_from_utc(datetime.fromisoformat(OREKIT["start"]))


def potential(r: Array, pole: Array) -> float:
    """Potencial gravitatorio con J2 [J/kg]."""
    distance = float(np.linalg.norm(r))
    p2 = (3 * (r @ pole / distance) ** 2 - 1) / 2
    return float(-MU_EARTH / distance * (1 - J2 * (R_EARTH / distance) ** 2 * p2))


def circular(altitude: float, inclination: float) -> Array:
    a = R_EARTH + altitude
    v = math.sqrt(MU_EARTH / a)
    return np.array(
        [a, 0, 0, 0, v * math.cos(inclination), v * math.sin(inclination)], dtype=float
    )


def simulate(dynamics: OrbitDynamics, y0: Array, step: float, every: int) -> Array:
    rows: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        orbit = bus.latest(OrbitState)
        rows.append(np.concatenate((orbit.r_eci, orbit.v_eci)))

    integrator = DOP853(1e-10, ATOL, first_step=step)
    Simulation(dynamics, y0, integrator, [], T0, 86400.0, step, output_every=every).run(
        record
    )
    return np.array(rows)


def test_central_gravity_at_the_surface() -> None:
    a = central_gravity(np.array([0.0, R_EARTH, 0.0]))
    np.testing.assert_allclose(a, [0.0, -9.798, 0.0], atol=1e-3)


def test_j2_matches_the_component_form() -> None:
    """Expresión por componentes de la sección 6.3, con el polo en el eje Z."""
    x, y, z = r = np.array([4.2e6, -3.1e6, 4.4e6])
    d = np.linalg.norm(r)
    s = 5 * z**2 / d**2
    expected = (
        -1.5
        * J2
        * MU_EARTH
        * R_EARTH**2
        / d**5
        * np.array([x * (1 - s), y * (1 - s), z * (3 - s)])
    )
    np.testing.assert_allclose(j2_gravity(r, Z), expected, rtol=1e-14)


def test_acceleration_is_the_gradient_of_the_potential() -> None:
    r = np.array([4.2e6, -3.1e6, 4.4e6])
    pole = np.array([0.6, 0.0, 0.8])
    step = 100.0
    gradient = [
        (potential(r + step * e, pole) - potential(r - step * e, pole)) / (2 * step)
        for e in np.eye(3)
    ]
    total = central_gravity(r) + j2_gravity(r, pole)
    np.testing.assert_allclose(total, -np.array(gradient), rtol=1e-8)


def test_circular_orbit_without_j2_keeps_radius_and_energy() -> None:
    y = simulate(OrbitDynamics(j2=False), circular(500e3, 0.9), 600.0, 1)
    radius = np.linalg.norm(y[:, :3], axis=1)
    energy = np.sum(y[:, 3:] ** 2, axis=1) / 2 - MU_EARTH / radius
    np.testing.assert_allclose(radius, radius[0], rtol=2e-9)
    np.testing.assert_allclose(energy, energy[0], rtol=1e-9)


@pytest.mark.parametrize("degrees", [10.0, 51.6, 90.0, 97.4])
def test_node_precession_and_energy_with_j2(degrees: float) -> None:
    """Precesión analítica de primer orden, con el polo fijo en el eje Z."""
    inclination = math.radians(degrees)
    y0 = circular(500e3, inclination)

    def f(t: float, y: Array) -> Array:
        r = y[:3]
        return np.concatenate((y[3:], central_gravity(r) + j2_gravity(r, Z)))

    times = np.arange(60.0, 86401.0, 60.0)
    y = DOP853(1e-10, ATOL).integrate(f, 0.0, y0, times)

    h = np.cross(y[:, :3], y[:, 3:])
    node = np.unwrap(np.arctan2(h[:, 0], -h[:, 1]))
    rate = np.polyfit(times, node, 1)[0]
    a = R_EARTH + 500e3
    n = math.sqrt(MU_EARTH / a**3)
    expected = -1.5 * J2 * n * (R_EARTH / a) ** 2 * math.cos(inclination)
    scale = 1.5 * J2 * n * (R_EARTH / a) ** 2
    assert rate == pytest.approx(expected, abs=0.005 * scale)

    energy = [s[3:] @ s[3:] / 2 + potential(s[:3], Z) for s in y]
    initial = y0[3:] @ y0[3:] / 2 + potential(y0[:3], Z)
    np.testing.assert_allclose(energy, initial, rtol=1e-9)


def test_dates_without_eop_fail_before_running() -> None:
    late = tt_from_utc(datetime(2025, 12, 30, 12, tzinfo=UTC))
    y0 = circular(500e3, 0.9)
    integrator = DOP853(1e-10, ATOL)
    with pytest.raises(ValueError, match="fuera de los datos EOP"):
        Simulation(OrbitDynamics(), y0, integrator, [], late, 86400.0, 60.0)
    Simulation(OrbitDynamics(j2=False), y0, integrator, [], late, 86400.0, 60.0)


def test_wrong_state_size_fails_before_running() -> None:
    with pytest.raises(ValueError, match="forma"):
        Simulation(OrbitDynamics(), [7e6, 0, 0], RK4(60.0), [], T0, 60.0, 60.0)


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["name"])
def test_matches_orekit_for_24_hours(case: dict[str, Any]) -> None:
    """Mismas fuerzas, constantes y polo: menos de 1 cm de diferencia."""
    y = simulate(OrbitDynamics(), np.array(case["initial"]), 60.0, 60)
    error = y[1:] - np.array(case["hourly"])
    assert len(error) == 24
    assert np.linalg.norm(error[:, :3], axis=1).max() < 0.01
    assert np.linalg.norm(error[:, 3:], axis=1).max() < 1e-5
