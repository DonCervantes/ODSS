"""Control B-dot."""

import math
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from odss.config import load_scenario
from odss.core.bus import Bus
from odss.core.constants import MU_EARTH, R_EARTH
from odss.core.eop import bundled_eop
from odss.core.integrators import DOP853, RK4
from odss.core.messages import (
    Array,
    AttitudeState,
    MagneticField,
    MagneticMoment,
    MomentCommand,
)
from odss.core.quaternion import quaternion_to_dcm
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.attitude import RigidBody, SpacecraftDynamics
from odss.models.magnetic import dipole_axis, dipole_field
from odss.models.orbit import OrbitDynamics
from odss.subsystems.adcs import BdotController, MagneticEnvironment, Magnetorquer

EOP = bundled_eop()
EXAMPLE = Path(__file__).parents[1] / "escenarios" / "frenado_bdot_3u.toml"
T0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
A = R_EARTH + 400e3
SPEED = math.sqrt(MU_EARTH / A)
ATOL = (1e-8,) * 3 + (1e-12,) * 10


def test_command_opposes_the_change_of_the_field() -> None:
    controller, bus = BdotController(1e4), Bus()
    first, second = np.array([1e-5, 2e-5, 3e-5]), np.array([2e-5, 2e-5, 1e-5])
    for _ in range(2):  # La segunda vuelta comprueba que `reset` olvida el campo.
        bus = Bus()
        controller.reset(bus, np.random.default_rng(0))
        bus.publish(MagneticField(0.0, first, first))
        controller.step(0.0, bus)
        np.testing.assert_array_equal(bus.latest(MomentCommand).m_body, 0.0)
        bus.publish(MagneticField(0.5, first, second))
        controller.step(0.5, bus)
        np.testing.assert_allclose(
            bus.latest(MomentCommand).m_body, [-0.2, 0.0, 0.4], atol=1e-15
        )


@pytest.mark.parametrize("gain", [0.0, -1.0, math.nan, math.inf])
def test_invalid_gain_is_rejected(gain: float) -> None:
    with pytest.raises(ValueError, match="finita y positiva"):
        BdotController(gain)


def test_converges_to_the_continuous_law() -> None:
    """Con inercia esférica, la ley continua es una ecuación lineal en ECI.

    ``J dw/dt = -k (dB/dt - w x B) x B``. Se resuelve aparte y el control discreto
    debe acercarse a ella en proporción al intervalo.
    """
    inertia, gain, duration = 0.02, 5e4, 400.0
    omega0 = np.radians([1.0, -2.0, 1.5])
    rate = SPEED / A

    def field(t: float) -> Array:
        r = A * np.array([math.cos(rate * t), 0.0, math.sin(rate * t)])
        return dipole_field(r, dipole_axis(T0 + t, EOP)[0])

    def continuous(t: float, omega: Array) -> Array:
        b, change = field(t), field(t + 0.5) - field(t - 0.5)
        torque: Array = -gain * np.cross(change - np.cross(omega, b), b)
        return torque / inertia

    exact = solve_ivp(
        continuous, (0.0, duration), omega0, method="DOP853", rtol=1e-9, atol=1e-13
    ).y[:, -1]
    assert np.linalg.norm(exact) < 0.7 * np.linalg.norm(omega0)

    def error(step: float) -> float:
        last: list[Array] = []

        def record(t: float, bus: Bus) -> None:
            state = bus.latest(AttitudeState)
            last[:] = [quaternion_to_dcm(state.q).T @ state.omega]

        sphere = (inertia, 0.0, 0.0), (0.0, inertia, 0.0), (0.0, 0.0, inertia)
        Simulation(
            SpacecraftDynamics(
                OrbitDynamics(j2=False, eop=EOP), RigidBody(sphere), True
            ),
            [A, 0, 0, 0, 0, SPEED, 0, 0, 0, 1, *omega0],
            RK4(step),
            [Magnetorquer(1e3), BdotController(gain), MagneticEnvironment(EOP)],
            T0,
            duration,
            step,
        ).run(record)
        return float(np.linalg.norm(last[0] - exact) / np.linalg.norm(omega0))

    coarse, fine = error(1.0), error(0.25)
    assert coarse < 0.01
    assert coarse / fine == pytest.approx(4.0, rel=0.15)


def test_example_detumbles_within_one_orbit(tmp_path: Path) -> None:
    """VAL-ACT-01, todavía sin la comparación con Basilisk."""
    text = EXAMPLE.read_text("utf-8").replace("duracion_s = 11100", "duracion_s = 5550")
    path = tmp_path / EXAMPLE.name
    path.write_text(text, encoding="utf-8")
    speeds: list[float] = []
    moments: list[float] = []

    def record(t: float, bus: Bus) -> None:
        speeds.append(float(np.linalg.norm(bus.latest(AttitudeState).omega)))
        moments.append(float(np.linalg.norm(bus.latest(MagneticMoment).m_body)))

    load_scenario(path).simulation().run(record)
    assert math.degrees(speeds[0]) == pytest.approx(10.0, abs=0.1)
    assert math.degrees(max(speeds[-60:])) < 0.5
    assert max(moments) == pytest.approx(0.2, rel=1e-12)


@pytest.mark.parametrize(("speed", "stable"), [(7.5, True), (10.5, False)])
def test_control_is_unstable_above_90_degrees_per_step(
    speed: float, stable: bool
) -> None:
    """Con intervalos de 10 s, el límite teórico es de 9 grados/s."""
    body = RigidBody(((0.041, 0.0, 0.0), (0.0, 0.042, 0.0), (0.0, 0.0, 0.0067)))
    speeds: list[float] = []
    Simulation(
        SpacecraftDynamics(OrbitDynamics(eop=EOP), body, True),
        [A, 0, 0, 0, 0.6 * SPEED, 0.8 * SPEED, 0, 0, 0, 1, 0, 0, math.radians(speed)],
        DOP853(1e-9, ATOL, first_step=1.0),
        [MagneticEnvironment(EOP), BdotController(5e4), Magnetorquer(0.2)],
        T0,
        1000.0,
        10.0,
    ).run(lambda t, bus: speeds.append(bus.latest(AttitudeState).omega[2]))
    change = math.degrees(speeds[-1]) - speed
    assert change < -1.0 if stable else change > 1.0
