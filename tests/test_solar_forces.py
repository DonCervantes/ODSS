"""Pruebas de la sombra, la presión solar y la gravedad de terceros cuerpos."""

import json
import math
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.constants import AU, MU_EARTH, MU_MOON, MU_SUN, P_SUN, R_EARTH
from odss.core.elements import propagate_kepler
from odss.core.integrators import DOP853
from odss.core.messages import Array, OrbitState
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.atmosphere import ExponentialAtmosphere, Layer
from odss.models.drag import Drag
from odss.models.ephemeris import moon_state, sun_state
from odss.models.orbit import OrbitDynamics
from odss.models.srp import (
    SolarPressure,
    in_cylindrical_shadow,
    sunlit_fraction,
)
from odss.models.third_body import third_body_gravity

OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_full_orbits.json").read_text("utf-8")
)
T0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
SUN = np.array([AU, 0.0, 0.0])
A = R_EARTH + 500e3
PERIOD = 2 * math.pi * math.sqrt(A**3 / MU_EARTH)


def orbit(beta: float) -> tuple[Array, Array]:
    """Órbita circular cuyo plano forma un ángulo ``beta`` con el Sol.

    Empieza en el punto más cercano al Sol: la sombra queda a media órbita.
    """
    speed = math.sqrt(MU_EARTH / A)
    r = A * np.array([math.cos(beta), 0.0, math.sin(beta)])
    return r, np.array([0.0, speed, 0.0])


def test_shadow_is_a_cylinder_behind_the_earth() -> None:
    inside, outside = 0.999 * R_EARTH, 1.001 * R_EARTH
    assert in_cylindrical_shadow(np.array([-7e6, inside, 0.0]), SUN)
    assert in_cylindrical_shadow(np.array([-7e8, 0.0, inside]), SUN)
    assert not in_cylindrical_shadow(np.array([-7e6, outside, 0.0]), SUN)
    assert not in_cylindrical_shadow(np.array([7e6, 0.0, 0.0]), SUN)


@pytest.mark.parametrize("degrees", [0, 30, 60, 75])
@pytest.mark.parametrize("step", [10.0, 60.0, 600.0])
def test_shadow_duration_matches_the_hand_calculation(
    degrees: float, step: float
) -> None:
    """VAL-ORB-03: menos de 1 s de diferencia por pase.

    El satélite está en sombra mientras ``cos(beta) cos(u) > sqrt(1 - (R/a)²)``,
    con ``u`` medido desde el centro de la sombra.
    """
    beta = math.radians(degrees)
    r, v = orbit(beta)
    lit = 0.0
    count = int(PERIOD // step)
    for k in range(count):
        t = k * step
        now = propagate_kepler(r, v, t)
        velocity = propagate_velocity(r, v, t)
        lit += step * sunlit_fraction(now, velocity, SUN, step)
    rest = PERIOD - count * step
    edge = math.sqrt(1.0 - (R_EARTH / A) ** 2) / math.cos(beta)
    shadow = PERIOD / math.pi * math.acos(edge) if edge < 1.0 else 0.0
    assert PERIOD - (lit + rest) == pytest.approx(shadow, abs=0.01)


def propagate_velocity(r: Array, v: Array, t: float) -> Array:
    """Velocidad en una órbita circular."""
    n = 2 * math.pi / PERIOD
    return v * math.cos(n * t) - r * n * math.sin(n * t)


def test_kepler_propagation_returns_after_one_period() -> None:
    r, v = np.array([7e6, 0.0, 0.0]), np.array([1000.0, 7000.0, 3000.0])
    a = 1.0 / (2.0 / 7e6 - v @ v / MU_EARTH)
    period = 2 * math.pi * math.sqrt(a**3 / MU_EARTH)
    np.testing.assert_allclose(propagate_kepler(r, v, period), r, atol=1e-4)
    with pytest.raises(ValueError, match="velocidad es de escape"):
        propagate_kepler(r, 2 * v, 60.0)


def test_solar_pressure_pushes_away_from_the_sun() -> None:
    pressure = SolarPressure(mass=4.0, area=0.04, coefficient=1.5)
    acceleration = pressure.acceleration(np.zeros(3), SUN)
    expected = [-P_SUN * 1.5 * 0.04 / 4.0, 0.0, 0.0]
    np.testing.assert_allclose(acceleration, expected, rtol=1e-14)
    # Al doble de distancia, la presión es la cuarta parte.
    far = pressure.acceleration(np.zeros(3), 2 * SUN)
    np.testing.assert_allclose(far, acceleration / 4, rtol=1e-14)


@pytest.mark.parametrize("values", [(0, 1, 1), (1, -1, 1), (1, 1, math.inf)])
def test_invalid_satellites_are_rejected(values: tuple[float, float, float]) -> None:
    with pytest.raises(ValueError, match="deben ser positivos"):
        SolarPressure(*values)


@pytest.mark.parametrize(
    ("state", "mu"), [(sun_state, MU_SUN), (moon_state, MU_MOON)], ids=["sun", "moon"]
)
def test_third_body_is_a_tide(state: Any, mu: float) -> None:
    """Hacia el cuerpo tira 2 mu r / d³; de lado empuja hacia la Tierra, mu r / d³."""
    body = state(T0)[0]
    distance = float(np.linalg.norm(body))
    toward = body / distance
    across = np.cross(toward, [0.0, 0.0, 1.0])
    across /= np.linalg.norm(across)
    tide = mu * A / distance**3
    pull = third_body_gravity(A * toward, body, mu)
    np.testing.assert_allclose(pull, 2 * tide * toward, atol=0.06 * tide)
    squeeze = third_body_gravity(A * across, body, mu)
    np.testing.assert_allclose(squeeze, -tide * across, atol=0.06 * tide)
    np.testing.assert_array_equal(third_body_gravity(np.zeros(3), body, mu), 0.0)


def simulate(case: dict[str, Any], step: float) -> Array:
    mass, area = OREKIT["mass"], OREKIT["area"]
    atmosphere = ExponentialAtmosphere((Layer(*case["layer"]),))
    dynamics = OrbitDynamics(
        drag=Drag(mass, area, OREKIT["coefficient"], atmosphere),
        solar_pressure=SolarPressure(mass, area, OREKIT["solar_coefficient"]),
        sun_gravity=True,
        moon_gravity=True,
    )
    integrator = DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 3, first_step=step)
    rows: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        state = bus.latest(OrbitState)
        rows.append(np.concatenate((state.r_eci, state.v_eci)))

    every = int(3600 / step)
    y0 = np.array(case["initial"])
    Simulation(dynamics, y0, integrator, [], T0, 86400.0, step, output_every=every).run(
        record
    )
    return np.array(rows)[1:]


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["name"])
def test_matches_orekit_for_24_hours_with_every_force(case: dict[str, Any]) -> None:
    """VAL-ORB-01. La meta es 1 m; aquí se exige 5 cm."""
    y = simulate(case, 60.0)
    error = y - np.array(case["hourly"])
    assert len(error) == 24
    assert np.max(np.linalg.norm(error[:, :3], axis=1)) < 0.05
    assert np.max(np.linalg.norm(error[:, 3:], axis=1)) < 5e-5


def test_the_control_interval_barely_changes_the_orbit() -> None:
    """La fracción iluminada evita que el error dependa de los cruces de sombra."""
    case = OREKIT["cases"][0]
    difference = simulate(case, 300.0) - simulate(case, 60.0)
    assert np.max(np.linalg.norm(difference[:, :3], axis=1)) < 0.1
