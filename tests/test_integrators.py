"""Pruebas de los integradores contra soluciones exactas."""

import math

import numpy as np
import pytest

from odss.core.constants import MU_EARTH, R_EARTH
from odss.core.integrators import DOP853, RK4, Array, IntegrationError, Integrator

DAY = 86400.0
T0 = 7.9e8  # Un tiempo interno típico: segundos TT desde J2000 en 2025.
ORBIT_ATOL = (1e-8,) * 3 + (1e-12,) * 3
BOTH = [RK4(0.01), DOP853(1e-10, 1e-12)]


def oscillator(t: float, y: Array) -> Array:
    return np.array([y[1], -y[0]])


def two_body(t: float, y: Array) -> Array:
    r = y[:3]
    return np.concatenate((y[3:], -MU_EARTH / math.sqrt(r @ r) ** 3 * r))


def kepler(a: float, e: float, t: float) -> Array:
    """Solución exacta en el plano orbital, desde el perigeo en t = 0."""
    n = math.sqrt(MU_EARTH / a**3)
    anomaly = n * t
    for _ in range(20):
        error = anomaly - e * math.sin(anomaly) - n * t
        anomaly -= error / (1 - e * math.cos(anomaly))
    b = a * math.sqrt(1 - e * e)
    rate = n / (1 - e * math.cos(anomaly))
    c, s = math.cos(anomaly), math.sin(anomaly)
    return np.array([a * (c - e), b * s, 0, -a * s * rate, b * c * rate, 0])


def orbit_error(integrator: Integrator, a: float, e: float) -> float:
    """Error máximo de posición en 24 h [m]."""
    times = np.arange(60.0, DAY + 1, 60.0)
    y = integrator.integrate(two_body, T0, kepler(a, e, 0.0), T0 + times)
    exact = np.array([kepler(a, e, t) for t in times])
    return float(np.max(np.linalg.norm((y - exact)[:, :3], axis=1)))


def test_rk4_converges_with_order_four() -> None:
    errors = []
    for step in (0.1, 0.05, 0.025):
        y = RK4(step).integrate(oscillator, 0.0, [1.0, 0.0], [10.0])[-1]
        errors.append(np.linalg.norm(y - [math.cos(10), -math.sin(10)]))
    orders = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    np.testing.assert_allclose(orders, 4.0, atol=0.1)


def test_rk4_never_exceeds_its_step() -> None:
    evaluated: list[float] = []

    def f(t: float, y: Array) -> Array:
        evaluated.append(t)
        return np.ones(1)

    y = RK4(1.0).integrate(f, 0.0, [0.0], [2.5])
    assert y[-1, 0] == pytest.approx(2.5, abs=1e-15)
    assert len(evaluated) == 4 * 3


@pytest.mark.parametrize("rtol", [1e-6, 1e-8, 1e-10, 1e-12])
def test_dop853_oscillator_error_follows_the_tolerance(rtol: float) -> None:
    times = np.linspace(0.1, 2 * math.pi, 50)
    y = DOP853(rtol, rtol).integrate(oscillator, 0.0, [1.0, 0.0], times)
    exact = np.column_stack((np.cos(times), -np.sin(times)))
    assert np.max(np.abs(y - exact)) < 10 * rtol


@pytest.mark.parametrize(
    ("a", "e", "rtol", "limit"),
    [
        (R_EARTH + 500e3, 0.0, 1e-10, 0.02),
        (R_EARTH + 500e3, 0.0, 1e-12, 0.001),
        (8.0e6, 0.1, 1e-12, 0.01),
    ],
)
def test_dop853_orbit_error_in_24_hours(
    a: float, e: float, rtol: float, limit: float
) -> None:
    assert orbit_error(DOP853(rtol, ORBIT_ATOL), a, e) < limit


def test_rk4_orbit_error_in_24_hours() -> None:
    assert orbit_error(RK4(10.0), R_EARTH + 500e3, 0.0) < 1.0


def test_dop853_conserves_energy_and_radius_on_a_circular_orbit() -> None:
    a = R_EARTH + 500e3
    times = T0 + np.linspace(600.0, DAY, 144)
    y = DOP853(1e-10, ORBIT_ATOL).integrate(two_body, T0, kepler(a, 0, 0), times)
    radius = np.linalg.norm(y[:, :3], axis=1)
    energy = np.sum(y[:, 3:] ** 2, axis=1) / 2 - MU_EARTH / radius
    np.testing.assert_allclose(radius, a, rtol=1e-9)
    # En los pasos la energía varía 6e-11; la interpolación de las salidas sube
    # esa variación a 2.4e-10.
    np.testing.assert_allclose(energy, -MU_EARTH / (2 * a), rtol=5e-10)


def test_dop853_result_does_not_depend_on_the_outputs() -> None:
    integrator = DOP853(1e-10, 1e-12)
    few = integrator.integrate(oscillator, 0.0, [1.0, 0.0], [10.0])
    many = integrator.integrate(oscillator, 0.0, [1.0, 0.0], np.linspace(0.1, 10, 100))
    np.testing.assert_array_equal(few[-1], many[-1])


@pytest.mark.parametrize("integrator", BOTH, ids=["RK4", "DOP853"])
class TestCommonBehavior:
    """Comportamiento que comparten los dos integradores."""

    def test_time_dependent_derivative(self, integrator: Integrator) -> None:
        y = integrator.integrate(lambda t, y: np.array([2 * t]), 1.0, [1.0], [2.0, 3.0])
        np.testing.assert_allclose(y[:, 0], [4.0, 9.0], rtol=1e-12)

    def test_initial_state_is_not_modified(self, integrator: Integrator) -> None:
        y0 = np.array([1.0, 0.0])
        integrator.integrate(oscillator, 0.0, y0, [1.0])
        np.testing.assert_array_equal(y0, [1.0, 0.0])

    def test_runs_are_identical(self, integrator: Integrator) -> None:
        runs = [
            integrator.integrate(oscillator, 0.0, [1.0, 0.0], [1.0, 7.0])
            for _ in range(2)
        ]
        np.testing.assert_array_equal(runs[0], runs[1])

    @pytest.mark.parametrize(
        "times", [[], [0.0], [-1.0], [2.0, 1.0], [1.0, 1.0], [math.nan], [math.inf]]
    )
    def test_invalid_times(self, integrator: Integrator, times: list[float]) -> None:
        with pytest.raises(ValueError, match="tiempo"):
            integrator.integrate(oscillator, 0.0, [1.0, 0.0], times)

    def test_invalid_state(self, integrator: Integrator) -> None:
        with pytest.raises(ValueError, match="estado"):
            integrator.integrate(oscillator, 0.0, [math.nan, 0.0], [1.0])

    def test_non_finite_derivative_stops(self, integrator: Integrator) -> None:
        def f(t: float, y: Array) -> Array:
            return np.array([math.nan if t > 0.5 else 1.0])

        with pytest.raises(IntegrationError, match="no es finita"):
            integrator.integrate(f, 0.0, [0.0], [1.0])


def test_dop853_rejects_a_first_step_that_is_too_large() -> None:
    integrator = DOP853(1e-10, ORBIT_ATOL, first_step=DAY)
    assert orbit_error(integrator, R_EARTH + 500e3, 0.0) < 0.02


def test_dop853_first_step_saves_evaluations_on_short_intervals() -> None:
    counts = []
    for first_step in (None, 1.0):
        count = 0

        def f(t: float, y: Array) -> Array:
            nonlocal count
            count += 1
            return two_body(t, y)

        integrator = DOP853(1e-10, ORBIT_ATOL, first_step)
        integrator.integrate(f, T0, kepler(R_EARTH + 500e3, 0, 0), [T0 + 1.0])
        counts.append(count)
    assert counts[1] <= 16 < counts[0]


@pytest.mark.parametrize("first_step", [0.0, -1.0, math.nan, math.inf])
def test_invalid_first_step(first_step: float) -> None:
    with pytest.raises(ValueError, match="first_step"):
        DOP853(1e-10, 1e-12, first_step)


def test_dop853_reports_failure_at_a_singularity() -> None:
    """La solución de dy/dt = y² con y(0) = 1 diverge en t = 1."""
    with pytest.raises(IntegrationError):
        DOP853(1e-10, 1e-12).integrate(lambda t, y: y * y, 0.0, [1.0], [2.0])


@pytest.mark.parametrize("step", [0.0, -1.0, math.nan, math.inf])
def test_invalid_step(step: float) -> None:
    with pytest.raises(ValueError):
        RK4(step)


@pytest.mark.parametrize(
    ("rtol", "atol"),
    [(1e-16, 1e-8), (math.nan, 1e-8), (1e-10, 0.0), (1e-10, (1e-8, math.nan))],
)
def test_invalid_tolerances(rtol: float, atol: float | tuple[float, ...]) -> None:
    with pytest.raises(ValueError):
        DOP853(rtol, atol)
