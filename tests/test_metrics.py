"""Métricas de error con valores conocidos."""

import math

import numpy as np
import pytest

from odss.validation.metrics import attitude_errors, summarize, vector_errors


def test_vector_errors() -> None:
    values = np.array([[1.0, 2.0, 3.0], [4.0, 4.0, 0.0]])
    reference = np.array([[1.0, 2.0, 3.0], [1.0, 0.0, 0.0]])
    np.testing.assert_allclose(vector_errors(values, reference), [0.0, 5.0])


@pytest.mark.parametrize("angle", [0.0, 1e-12, 1e-6, 0.3, 1.0, math.pi])
def test_attitude_errors(angle: float) -> None:
    """Dos actitudes separadas por un giro conocido, también si es diminuto."""
    axis = np.array([2.0, -3.0, 6.0]) / 7.0
    x, y, z = math.sin(angle / 2) * axis
    w = math.cos(angle / 2)
    q = np.array([0.5, -0.1, 0.7, 0.5])
    q /= np.linalg.norm(q)
    # Producto de cuaterniones con el escalar al final.
    a, b, c, d = q
    turned = np.array(
        [
            w * a + x * d + y * c - z * b,
            w * b - x * c + y * d + z * a,
            w * c + x * b - y * a + z * d,
            w * d - x * a - y * b - z * c,
        ]
    )
    for sign in (1.0, -1.0):
        errors = attitude_errors(sign * turned[None], q[None])
        np.testing.assert_allclose(errors, [angle], rtol=1e-3, atol=1e-15)


def test_summary() -> None:
    summary = summarize(np.arange(101.0))
    assert summary.rms == pytest.approx(math.sqrt(100 * 101 * 201 / 6 / 101))
    assert summary.p95 == pytest.approx(95.0)
    assert summary.maximum == 100.0


@pytest.mark.parametrize("errors", [[], [1.0, math.nan]])
def test_invalid_errors_are_rejected(errors: list[float]) -> None:
    with pytest.raises(ValueError, match="deben ser finitos"):
        summarize(np.array(errors))


def test_series_of_different_length_are_rejected() -> None:
    with pytest.raises(ValueError, match="no son comparables"):
        vector_errors(np.zeros((2, 3)), np.zeros((3, 3)))
