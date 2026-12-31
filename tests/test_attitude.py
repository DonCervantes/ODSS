"""Comparación de la rotación libre con sus soluciones exactas."""

import math
from datetime import UTC, datetime

import numpy as np
import pytest
from scipy.special import ellipj, ellipk

from odss.core.bus import Bus
from odss.core.constants import MU_EARTH, R_EARTH
from odss.core.integrators import DOP853, RK4
from odss.core.messages import Array, AttitudeState, OrbitState
from odss.core.quaternion import quaternion_to_dcm
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.attitude import (
    Matrix,
    RigidBody,
    SpacecraftDynamics,
    quaternion_rate,
)
from odss.models.orbit import OrbitDynamics

T0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
A = R_EARTH + 400e3
SPEED = math.sqrt(MU_EARTH / A)
ORBIT = [A, 0.0, 0.0, 0.0, 0.6 * SPEED, 0.8 * SPEED]
ATOL = (1e-8,) * 3 + (1e-12,) * 10


def diagonal(x: float, y: float, z: float) -> Matrix:
    return (x, 0.0, 0.0), (0.0, y, 0.0), (0.0, 0.0, z)


def simulate(
    inertia: Matrix, q: Array, omega: Array, duration: float, step: float = 10.0
) -> tuple[Array, Array, Array, Array]:
    """Devolver tiempos, cuaterniones, velocidades angulares y posiciones."""
    rows: list[tuple[float, Array, Array, Array]] = []

    def record(t: float, bus: Bus) -> None:
        state = bus.latest(AttitudeState)
        rows.append((t - T0, state.q, state.omega, bus.latest(OrbitState).r_eci))

    dynamics = SpacecraftDynamics(OrbitDynamics(j2=False), RigidBody(inertia))
    y0 = np.concatenate((ORBIT, q, omega))
    integrator = DOP853(1e-11, ATOL, first_step=step)
    Simulation(dynamics, y0, integrator, [], T0, duration, step).run(record)
    t, qs, omegas, r = zip(*rows, strict=True)
    return np.array(t), np.array(qs), np.array(omegas), np.array(r)


def axis_rotation(axis: Array, angle: float) -> Array:
    """Matriz que gira un vector alrededor de un eje (Rodrigues)."""
    x, y, z = axis
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    rotation: Array = np.eye(3) + math.sin(angle) * k + (1 - math.cos(angle)) * k @ k
    return rotation


def test_quaternion_rate_matches_the_matrix_equation() -> None:
    """La matriz [BN] cumple d[BN]/dt = -[omega x][BN]."""
    q = np.array([0.1, -0.5, 0.7, 0.5])
    q /= np.linalg.norm(q)
    omega = np.array([0.3, -0.2, 0.5])
    h = 1e-5
    dq = quaternion_rate(q, omega)
    rate = (quaternion_to_dcm(q + h * dq) - quaternion_to_dcm(q - h * dq)) / (2 * h)
    # Las filas de esta matriz son e_i x omega, es decir, [omega x].
    skew = np.cross(np.eye(3), omega)
    np.testing.assert_allclose(rate, -skew @ quaternion_to_dcm(q), atol=1e-9)
    assert abs(q @ dq) < 1e-16


def test_axisymmetric_body_matches_the_exact_attitude() -> None:
    """Un cuerpo con dos momentos iguales combina dos giros uniformes.

    El cuerpo gira a ``L / J1`` alrededor del momento angular, fijo en ECI, y a la
    vez a ``(1 - J3 / J1) w3`` alrededor de su propio eje de simetría.
    """
    j1, j3 = 0.042, 0.0067
    omega0 = np.array([0.05, -0.08, 0.15])
    q0 = np.array([0.5, -0.5, 0.1, 0.7])
    q0 /= np.linalg.norm(q0)
    t, q, omega, _ = simulate(diagonal(j1, j1, j3), q0, omega0, 5400.0)

    to_eci = quaternion_to_dcm(q0).T
    momentum = np.array([j1, j1, j3]) * omega0
    size = float(np.linalg.norm(momentum))
    axis = to_eci @ momentum / size
    symmetry = np.array([0.0, 0.0, 1.0])
    spin = (1.0 - j3 / j1) * omega0[2]
    for k in range(len(t)):
        exact = (
            axis_rotation(axis, size / j1 * t[k])
            @ to_eci
            @ axis_rotation(symmetry, spin * t[k])
        )
        error = quaternion_to_dcm(q[k]) @ exact
        angle = math.acos(min(1.0, (np.trace(error) - 1.0) / 2.0))
        assert angle < 1e-6
        np.testing.assert_allclose(
            omega[k], axis_rotation(symmetry, -spin * t[k]) @ omega0, atol=1e-9
        )


def test_tumbling_body_matches_jacobi_functions() -> None:
    """Tres momentos distintos: funciones elípticas de Jacobi (Landau, §37).

    El giro empieza cerca del eje intermedio, que es inestable: el cuerpo se da la
    vuelta periódicamente, y cualquier error se amplifica.
    """
    j1, j2, j3 = 0.02, 0.03, 0.045
    omega0 = np.array([0.01, 0.0, 0.1])
    energy2 = j1 * omega0[0] ** 2 + j3 * omega0[2] ** 2
    square = (j1 * omega0[0]) ** 2 + (j3 * omega0[2]) ** 2
    assert square > energy2 * j2
    rate = math.sqrt((j3 - j2) * (square - energy2 * j1) / (j1 * j2 * j3))
    m = (j2 - j1) * (energy2 * j3 - square) / ((j3 - j2) * (square - energy2 * j1))
    t, _, omega, _ = simulate(
        diagonal(j1, j2, j3), np.array([0.0, 0.0, 0.0, 1.0]), omega0, 1800.0
    )
    sn, cn, dn, _ = ellipj(rate * t, m)
    middle = math.sqrt((energy2 * j3 - square) / (j2 * (j3 - j2)))
    exact = np.column_stack((omega0[0] * cn, middle * sn, omega0[2] * dn))
    assert rate * t[-1] > 4 * ellipk(m)
    np.testing.assert_allclose(omega, exact, atol=1e-9)


def test_momentum_energy_and_norm_are_conserved_while_tumbling() -> None:
    """Matriz de inercia completa y giro de 10 grados/s durante una órbita."""
    inertia = (0.041, 0.001, -0.0005), (0.001, 0.042, 0.0003), (-0.0005, 0.0003, 0.0067)
    omega0 = np.radians([4.0, 8.0, 4.5])
    q0 = np.array([0.0, 0.0, 0.0, 1.0])
    _, q, omega, _ = simulate(inertia, q0, omega0, 5550.0)
    j = np.array(inertia)
    momentum = np.array(
        [quaternion_to_dcm(a).T @ j @ w for a, w in zip(q, omega, strict=True)]
    )
    size = np.linalg.norm(momentum[0])
    np.testing.assert_allclose(
        momentum, np.tile(momentum[0], (len(q), 1)), atol=1e-6 * size
    )
    energy = np.einsum("ni,ij,nj->n", omega, j, omega)
    np.testing.assert_allclose(energy, energy[0], rtol=1e-8)
    # Criterio de T-3.1.
    np.testing.assert_allclose(np.linalg.norm(q, axis=1), 1.0, atol=1e-12)


def test_torque_about_a_principal_axis() -> None:
    body = RigidBody(diagonal(0.02, 0.03, 0.04))
    rate = body.angular_acceleration(np.array([0, 0.5, 0]), np.array([0, 6e-3, 0]))
    np.testing.assert_allclose(rate, [0.0, 0.2, 0.0], atol=1e-15)


def test_rotation_does_not_change_the_orbit() -> None:
    q = np.array([0.0, 0.0, 0.0, 1.0])
    still = simulate(diagonal(1, 1, 1), q, np.zeros(3), 5400.0)[3]
    spinning = simulate(
        diagonal(0.02, 0.03, 0.045), q, np.array([0.1, 0.1, 0.1]), 5400.0
    )[3]
    np.testing.assert_allclose(spinning, still, atol=1e-2)


@pytest.mark.parametrize(
    ("inertia", "error"),
    [
        (diagonal(1, 1, math.nan), "finita de 3x3"),
        (((1, 0.1, 0), (0, 1, 0), (0, 0, 1)), "simétrica"),
        (diagonal(1, 1, 0), "deben ser positivos"),
        (diagonal(1, 1, 2.1), "supera la suma"),
    ],
)
def test_impossible_inertias_are_rejected(inertia: Matrix, error: str) -> None:
    with pytest.raises(ValueError, match=error):
        RigidBody(inertia)


def test_wrong_state_size_fails_before_running() -> None:
    dynamics = SpacecraftDynamics(OrbitDynamics(), RigidBody(diagonal(1, 1, 1)))
    with pytest.raises(ValueError, match="forma"):
        Simulation(dynamics, ORBIT, RK4(1.0), [], T0, 60.0, 60.0)
