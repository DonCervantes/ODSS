"""Campo magnético dipolar y actuador magnético."""

import json
import math
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.constants import EARTH_DIPOLE, MU_EARTH, R_EARTH, R_GEOMAGNETIC
from odss.core.eop import bundled_eop
from odss.core.integrators import DOP853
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
from odss.models.magnetic import dipole_axis, dipole_field, saturate
from odss.models.orbit import OrbitDynamics
from odss.subsystems.adcs import MagneticEnvironment, Magnetorquer

EOP = bundled_eop()
CASES = json.loads(
    (Path(__file__).parent / "data" / "orekit_magnetic.json").read_text("utf-8")
)["cases"]
T0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
A = R_EARTH + 400e3
SPEED = math.sqrt(MU_EARTH / A)
INERTIA = np.diag([0.041, 0.042, 0.0067])
BODY = RigidBody(((0.041, 0.0, 0.0), (0.0, 0.042, 0.0), (0.0, 0.0, 0.0067)))
ATOL = (1e-8,) * 3 + (1e-12,) * 10


def model(case: dict[str, str]) -> Array:
    dipole, _ = dipole_axis(tt_from_utc(datetime.fromisoformat(case["utc"])), EOP)
    return dipole_field(np.array(case["r_eci"]), dipole)


def test_field_at_the_magnetic_equator_and_poles() -> None:
    """En el ecuador vale B0 y apunta al norte; en los polos, el doble."""
    dipole = np.array(EARTH_DIPOLE)
    size = float(np.linalg.norm(dipole))
    north = -dipole / size
    equator = np.cross(north, [1.0, 0.0, 0.0])
    equator /= np.linalg.norm(equator)
    assert size == pytest.approx(29.73e-6, rel=1e-3)
    for radius in (1.0, 1.1):
        r = radius * R_GEOMAGNETIC
        expected = size / radius**3
        field = dipole_field(r * equator, dipole)
        np.testing.assert_allclose(field, expected * north, atol=1e-18)
        for pole in (north, -north):
            field = dipole_field(r * pole, dipole)
            np.testing.assert_allclose(field, -2 * expected * north, atol=1e-18)


def test_dipole_matches_orekit() -> None:
    """Términos de grado 1 de IGRF-14, con el armónico y los marcos de Orekit."""
    for case in CASES:
        reference = np.array(case["dipole"])
        error = np.linalg.norm(model(case) - reference)
        assert error < 1e-8 * np.linalg.norm(reference)


def test_dipole_approximates_the_full_igrf() -> None:
    """Las cotas documentan cuánto se aparta el dipolo del campo real.

    El peor caso está cerca de la anomalía del Atlántico Sur.
    """
    fields = [(model(case), np.array(case["igrf"])) for case in CASES]
    errors = [np.linalg.norm(b - ref) / np.linalg.norm(ref) for b, ref in fields]
    assert np.mean(errors) == pytest.approx(0.25, abs=0.01)
    assert max(errors) < 0.7


def test_dipole_rate_follows_the_rotation_of_the_earth() -> None:
    before, _ = dipole_axis(T0 - 30.0, EOP)
    after, _ = dipole_axis(T0 + 30.0, EOP)
    _, rate = dipole_axis(T0, EOP)
    # La derivada omite el movimiento polar, de unos 2e-6 rad.
    np.testing.assert_allclose(rate, (after - before) / 60.0, atol=2e-5 * 3.5e-10)


@pytest.mark.parametrize("size", [0.0, 0.1, 0.2, 0.2001, 5.0, 1e6])
def test_saturation_limits_the_size_and_keeps_the_direction(size: float) -> None:
    direction = np.array([2.0, -3.0, 6.0]) / 7.0
    result = saturate(size * direction, 0.2)
    np.testing.assert_allclose(result, min(size, 0.2) * direction, atol=1e-16)


@pytest.mark.parametrize("limit", [0.0, -0.2, math.nan, math.inf])
def test_invalid_limit_is_rejected(limit: float) -> None:
    with pytest.raises(ValueError, match="finito y positivo"):
        Magnetorquer(limit)


def simulate(
    command: Array, omega: Array, limit: float = 0.2, duration: float = 100.0
) -> dict[str, Array]:
    """Mantener un momento solicitado, con intervalos de 2 s."""
    rows: dict[str, list[Array]] = {"q": [], "omega": [], "b": [], "m": [], "body": []}

    def record(t: float, bus: Bus) -> None:
        state, field = bus.latest(AttitudeState), bus.latest(MagneticField)
        rows["q"].append(state.q)
        rows["omega"].append(state.omega)
        rows["b"].append(field.b_eci)
        rows["body"].append(field.b_body)
        rows["m"].append(bus.latest(MagneticMoment).m_body)

    y0 = [A, 0, 0, 0, 0.6 * SPEED, 0.8 * SPEED, 0, 0, 0, 1, *omega]
    Simulation(
        SpacecraftDynamics(OrbitDynamics(eop=EOP), BODY, magnetic=True),
        y0,
        DOP853(1e-10, ATOL, first_step=1.0),
        [Magnetorquer(limit), MagneticEnvironment(EOP)],
        T0,
        duration,
        2.0,
        events=[MomentCommand(T0, command)],
    ).run(record)
    return {name: np.array(values) for name, values in rows.items()}


def test_torque_changes_the_angular_momentum() -> None:
    """El cambio del momento angular en ECI es la integral de ``m x B``.

    La integral se calcula aparte, con la regla de Simpson y el campo publicado.
    """
    command = np.array([0.05, -0.1, 0.08])
    out = simulate(command, np.radians([1.0, -2.0, 1.5]), duration=600.0)
    to_eci = np.array([quaternion_to_dcm(q).T for q in out["q"]])
    momentum = np.einsum("nij,nj->ni", to_eci, out["omega"] @ INERTIA)
    torque = np.cross(to_eci @ command, out["b"])
    weights = np.ones(len(torque))
    weights[1:-1:2], weights[2:-1:2] = 4.0, 2.0
    impulse = 2.0 / 3.0 * weights @ torque
    change = momentum[-1] - momentum[0]
    assert np.linalg.norm(change) > 0.1 * np.linalg.norm(momentum[0])
    np.testing.assert_allclose(change, impulse, atol=1e-5 * np.linalg.norm(change))
    np.testing.assert_allclose(
        out["body"], np.einsum("nij,ni->nj", to_eci, out["b"]), atol=1e-18
    )


def test_a_magnet_feels_no_torque_along_the_field() -> None:
    out = simulate(np.array([0.1, 0.0, 0.0]), np.zeros(3))
    torque = np.cross(out["m"], out["body"])
    np.testing.assert_allclose(np.sum(torque * out["m"], axis=1), 0.0, atol=1e-20)


def test_request_above_the_limit_acts_as_the_limit() -> None:
    """REQ-ACT-004, en la simulación completa."""
    direction = np.array([0.6, 0.0, 0.8])
    omega = np.radians([1.0, -2.0, 1.5])
    excessive = simulate(50.0 * direction, omega, limit=0.2)
    limited = simulate(0.2 * direction, omega, limit=1.0)
    np.testing.assert_allclose(np.linalg.norm(excessive["m"], axis=1), 0.2)
    np.testing.assert_allclose(excessive["omega"], limited["omega"], atol=1e-10)


def test_magnetic_torque_needs_an_actuator() -> None:
    dynamics = SpacecraftDynamics(OrbitDynamics(eop=EOP), BODY, magnetic=True)
    y0 = [A, 0, 0, 0, SPEED, 0, 0, 0, 0, 1, 0, 0, 0]
    integrator = DOP853(1e-10, ATOL)
    with pytest.raises(ValueError, match="Nadie produce MagneticMoment"):
        Simulation(dynamics, y0, integrator, [], T0, 60.0, 60.0)


def test_dates_without_earth_orientation_are_rejected() -> None:
    dynamics = SpacecraftDynamics(OrbitDynamics(j2=False, eop=EOP), BODY, magnetic=True)
    late = tt_from_utc(datetime(2026, 6, 1, tzinfo=UTC))
    with pytest.raises(ValueError, match="fuera de los datos EOP"):
        dynamics.validate(late, late + 60.0)
