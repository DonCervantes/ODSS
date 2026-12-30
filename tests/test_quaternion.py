"""Pruebas de cuaterniones y matrices de cosenos directores."""

import math

import numpy as np
import pytest

from odss.core.quaternion import dcm_to_quaternion, quaternion_to_dcm

HALF = math.sqrt(0.5)


def random_quaternions(count: int) -> np.ndarray:
    q = np.random.default_rng(7).normal(size=(count, 4))
    return np.asarray(q / np.linalg.norm(q, axis=1, keepdims=True))


@pytest.mark.parametrize(
    ("q", "v_eci", "v_body"),
    [
        # El cuerpo gira +90° en torno a un eje; un vector fijo en ECI parece
        # girar -90° visto desde el cuerpo.
        ([HALF, 0, 0, HALF], [0, 1, 0], [0, 0, -1]),
        ([0, HALF, 0, HALF], [0, 0, 1], [-1, 0, 0]),
        ([0, 0, HALF, HALF], [1, 0, 0], [0, -1, 0]),
    ],
)
def test_rotation_sense(q: list[float], v_eci: list[int], v_body: list[int]) -> None:
    np.testing.assert_allclose(quaternion_to_dcm(q) @ v_eci, v_body, atol=1e-15)


def test_convention_matches_kinematics() -> None:
    """dq/dt = ½ Ω(ω) q (sección 6.4) debe implicar dA/dt = -[ω×] A."""
    w = np.array([0.03, -0.02, 0.05])
    cross = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    omega = np.block([[-cross, w[:, None]], [-w[None, :], np.zeros((1, 1))]])
    q = random_quaternions(1)[0]
    step = 1e-3
    dq = 0.5 * omega @ q * step
    derivative = (quaternion_to_dcm(q + dq) - quaternion_to_dcm(q - dq)) / (2 * step)
    np.testing.assert_allclose(derivative, -cross @ quaternion_to_dcm(q), atol=1e-9)


def test_dcm_is_a_rotation_and_round_trips() -> None:
    for q in random_quaternions(500):
        matrix = quaternion_to_dcm(q)
        np.testing.assert_allclose(matrix @ matrix.T, np.eye(3), atol=1e-14)
        assert np.linalg.det(matrix) == pytest.approx(1.0, abs=1e-14)
        back = dcm_to_quaternion(matrix)
        np.testing.assert_allclose(back, math.copysign(1, q[3]) * q, atol=1e-12)


@pytest.mark.parametrize("axis", [0, 1, 2])
@pytest.mark.parametrize("gap", [0.0, 1e-9])
def test_half_turns_are_not_singular(axis: int, gap: float) -> None:
    q = np.zeros(4)
    q[axis], q[3] = math.cos(gap), math.sin(gap)
    back = dcm_to_quaternion(quaternion_to_dcm(q))
    np.testing.assert_allclose(back, q, atol=1e-12)


def test_unnormalized_quaternion_gives_the_same_rotation() -> None:
    q = random_quaternions(1)[0]
    np.testing.assert_allclose(
        quaternion_to_dcm(3 * q), quaternion_to_dcm(q), atol=1e-15
    )


@pytest.mark.parametrize("q", [[0, 0, 0, 0], [0, 0, math.nan, 1], [0, 0, 1]])
def test_invalid_quaternions_are_rejected(q: list[float]) -> None:
    with pytest.raises(ValueError):
        quaternion_to_dcm(q)


@pytest.mark.parametrize(
    "matrix",
    [np.diag([1, 1, -1]), 2 * np.eye(3), np.full((3, 3), np.nan), np.eye(2)],
)
def test_invalid_matrices_are_rejected(matrix: np.ndarray) -> None:
    with pytest.raises(ValueError):
        dcm_to_quaternion(matrix)
