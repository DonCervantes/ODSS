"""Pruebas de la conversión de elementos orbitales."""

import math

import numpy as np
import pytest

from odss.core.constants import MU_EARTH, R_EARTH
from odss.core.elements import (
    OrbitalElements,
    elements_to_state,
    state_to_elements,
)
from odss.core.integrators import DOP853, Array
from odss.models.gravity import central_gravity

TAU = 2 * math.pi


def angle_error(a: float, b: float) -> float:
    return abs(math.remainder(a - b, TAU))


def assert_same_state(elements: OrbitalElements, r: Array, v: Array) -> None:
    r_back, v_back = elements_to_state(elements)
    np.testing.assert_allclose(r_back, r, rtol=0, atol=1e-9 * np.linalg.norm(r))
    np.testing.assert_allclose(v_back, v, rtol=0, atol=1e-9 * np.linalg.norm(v))


def test_vallado_example() -> None:
    """Vallado (2013), ejemplo 2-5."""
    r = np.array([6524.834, 6862.875, 6448.296]) * 1e3
    v = np.array([4.901327, 5.533756, -1.976341]) * 1e3
    elements = state_to_elements(r, v)
    assert elements.a == pytest.approx(36127.343e3, abs=100)
    assert elements.e == pytest.approx(0.832853, abs=1e-6)
    assert math.degrees(elements.i) == pytest.approx(87.870, abs=1e-2)
    assert math.degrees(elements.raan) == pytest.approx(227.898, abs=1e-2)
    assert math.degrees(elements.argp) == pytest.approx(53.38, abs=1e-2)
    assert math.degrees(elements.nu) == pytest.approx(92.335, abs=1e-2)


def test_round_trip_from_elements() -> None:
    rng = np.random.default_rng(5)
    for _ in range(500):
        original = OrbitalElements(
            a=rng.uniform(6.6e6, 4.2e7),
            e=rng.uniform(0.01, 0.9),
            i=rng.uniform(0.01, math.pi - 0.01),
            raan=rng.uniform(0, TAU),
            argp=rng.uniform(0, TAU),
            nu=rng.uniform(0, TAU),
        )
        r, v = elements_to_state(original)
        back = state_to_elements(r, v)
        assert back.a == pytest.approx(original.a, rel=1e-9)
        assert back.e == pytest.approx(original.e, abs=1e-9)
        assert back.i == pytest.approx(original.i, abs=1e-9)
        assert angle_error(back.raan, original.raan) < 1e-9
        assert angle_error(back.argp, original.argp) < 1e-9
        assert angle_error(back.nu, original.nu) < 1e-9
        assert_same_state(back, r, v)


@pytest.mark.parametrize("e", [0.0, 1e-13, 1e-10, 1e-6, 0.3])
@pytest.mark.parametrize(
    "i", [0.0, 1e-13, 1e-10, 1e-6, 0.9, math.pi / 2, math.pi - 1e-10, math.pi]
)
@pytest.mark.parametrize("nu", [0.0, 2.0, math.pi, 5.0])
def test_singular_orbits_recover_the_state(e: float, i: float, nu: float) -> None:
    r, v = elements_to_state(OrbitalElements(7e6, e, i, 1.0, 4.0, nu))
    elements = state_to_elements(r, v)
    assert_same_state(elements, r, v)
    for angle in (elements.raan, elements.argp, elements.nu):
        assert 0.0 <= angle < TAU


def test_circular_equatorial_conventions() -> None:
    a = R_EARTH + 500e3
    speed = math.sqrt(MU_EARTH / a)
    angle = 0.7
    r = a * np.array([math.cos(angle), math.sin(angle), 0.0])
    v = speed * np.array([-math.sin(angle), math.cos(angle), 0.0])
    elements = state_to_elements(r, v)
    assert (elements.raan, elements.argp) == (0.0, 0.0)
    assert elements.nu == pytest.approx(angle, abs=1e-12)


def test_only_the_anomaly_changes_without_perturbations() -> None:
    start = OrbitalElements(8e6, 0.1, 0.9, 1.0, 2.0, 0.5)

    def f(t: float, y: Array) -> Array:
        return np.concatenate((y[3:], central_gravity(y[:3])))

    times = np.array([0.3, 1.0]) * start.period
    y0 = np.concatenate(elements_to_state(start))
    middle, end = (
        state_to_elements(y[:3], y[3:])
        for y in DOP853(1e-12, 1e-9).integrate(f, 0.0, y0, times)
    )
    for final in (middle, end):
        assert final.a == pytest.approx(start.a, rel=1e-9)
        for name in ("e", "i", "raan", "argp"):
            assert getattr(final, name) == pytest.approx(getattr(start, name), abs=1e-9)
    assert angle_error(middle.nu, start.nu) > 1.0
    assert angle_error(end.nu, start.nu) < 1e-8


@pytest.mark.parametrize(
    ("elements", "error"),
    [
        ((-7e6, 0.0, 0.0, 0.0, 0.0, 0.0), "semieje"),
        ((7e6, 1.0, 0.0, 0.0, 0.0, 0.0), "excentricidad"),
        ((7e6, math.nan, 0.0, 0.0, 0.0, 0.0), "excentricidad"),
        ((7e6, 0.0, 97.4, 0.0, 0.0, 0.0), "radianes"),
        ((7e6, 0.0, 0.0, math.nan, 0.0, 0.0), "finitos"),
    ],
)
def test_invalid_elements(elements: tuple[float, ...], error: str) -> None:
    with pytest.raises(ValueError, match=error):
        OrbitalElements(*elements)


@pytest.mark.parametrize(
    ("r", "v", "error"),
    [
        ([7e6, 0, 0], [0, 12e3, 0], "escape"),
        ([7e6, 0, 0], [1e3, 0, 0], "recta"),
        ([0, 0, 0], [0, 1e3, 0], "recta"),
        ([7e6, 0, math.nan], [0, 7e3, 0], "finitos"),
        ([7e6, 0], [0, 7e3], "finitos"),
    ],
)
def test_invalid_states(r: list[float], v: list[float], error: str) -> None:
    with pytest.raises(ValueError, match=error):
        state_to_elements(r, v)
