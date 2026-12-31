"""Temperatura de un nodo (VAL-THM-01)."""

import math

import numpy as np
import pytest
from circular_orbit import (
    IRRADIANCE,
    PERIOD,
    SIDE,
    SUN,
    ascending_node,
    half_shadow,
    orbit_normal,
    simulate,
)
from scipy.integrate import solve_ivp

from odss.core.bus import Bus
from odss.core.messages import Array, ThermalState
from odss.models.thermal import ThermalNode, ThermalSurface
from odss.subsystems.solar import SolarEnvironment
from odss.subsystems.thermal import ThermalSystem

SIGMA = 5.670374419e-8


def plate(capacity: float, internal: float, direction: Array = SUN) -> ThermalNode:
    """Placa con una cara hacia ``direction`` y otra hacia el lado opuesto."""
    x, y, z = direction
    front = ThermalSurface((x, y, z), 0.05, 0.7, 0.85)
    back = ThermalSurface((-x, -y, -z), 0.05, 0.3, 0.6)
    return ThermalNode(capacity, (front, back), internal)


EMISSION = SIGMA * 0.05 * (0.85 + 0.6)


def run(
    node: ThermalNode, initial: float, normal: Array, steps: int
) -> list[ThermalState]:
    states: list[ThermalState] = []

    def record(_: float, bus: Bus) -> None:
        states.append(bus.latest(ThermalState))

    system = ThermalSystem(node, initial)
    simulate([SolarEnvironment(), system], normal, steps, record)
    return states


@pytest.mark.parametrize("initial", [150.0, 400.0])
@pytest.mark.parametrize(
    ("tilt", "absorptivity"), [(0.0, 0.7), (60.0, 0.7), (180.0, 0.3)]
)
def test_equilibrium_in_sunlight(
    initial: float, tilt: float, absorptivity: float
) -> None:
    """VAL-THM-01: el calor absorbido e interno es igual al radiado."""
    angle = math.radians(tilt)
    node = plate(60.0, 3.0, math.cos(angle) * SUN + math.sin(angle) * SIDE)
    last = run(node, initial, orbit_normal(80.0), 93)[-1]
    heat = absorptivity * 0.05 * IRRADIANCE * abs(math.cos(angle)) + 3.0
    assert last.temperature == pytest.approx((heat / EMISSION) ** 0.25, abs=0.2)
    assert last.q_radiated == pytest.approx(heat, rel=5e-3)
    assert last.q_solar + last.q_internal == pytest.approx(heat, rel=5e-3)


def test_eclipses_match_an_independent_solution() -> None:
    """Una órbita con sombra, frente a SciPy con los cruces analíticos.

    La referencia supone el Sol fijo. En cada órbita se mueve 0.07 grados, que
    retrasan la sombra un segundo.
    """
    normal = SIDE
    states = run(plate(500.0, 2.0), 290.0, normal, 93)
    node = ascending_node(normal)
    toward = np.cross(normal, node)
    middle = math.atan2(-SUN @ toward, -SUN @ node) % (2 * math.pi)
    half = half_shadow(normal)
    assert half < middle < 2 * math.pi - half  # Empieza y termina con luz.
    rate = 2 * math.pi / PERIOD
    solar = 0.7 * 0.05 * IRRADIANCE
    crossings = [(middle + side * half) / rate for side in (-1, 1)]
    limits = [0.0, *crossings, PERIOD]
    temperature, step = 290.0, PERIOD / 93
    for k, (start, end) in enumerate(zip(limits, limits[1:], strict=False)):
        heat = 2.0 + (0.0 if k % 2 else solar)
        solution = solve_ivp(
            lambda _, y, q=heat: (q - EMISSION * y**4) / 500.0,
            (start, end),
            [temperature],
            rtol=1e-10,
            atol=1e-8,
            dense_output=True,
        )
        for i in range(math.ceil(start / step), math.floor(end / step) + 1):
            found = states[i].temperature
            assert found == pytest.approx(solution.sol(i * step)[0], abs=0.05)
        temperature = solution.y[0, -1]
    values = [state.temperature for state in states]
    assert max(values) - min(values) > 50.0


@pytest.mark.parametrize("duration", [1.0, 500.0, 1e5])
def test_cooling_matches_the_analytical_solution(duration: float) -> None:
    """Sin calor, ``T = (T0^-3 + 3 k t / C)^(-1/3)``."""
    found = plate(500.0, 0.0).advance(350.0, 0.0, duration)
    expected = (350.0**-3 + 3 * EMISSION * duration / 500.0) ** (-1 / 3)
    assert found == pytest.approx(expected, rel=1e-6)


@pytest.mark.parametrize("target", [200.0, 290.0, 299.9])
def test_heating_matches_the_analytical_solution(target: float) -> None:
    """Con calor constante, el tiempo hasta cada temperatura tiene forma cerrada."""
    limit = 300.0

    def time(temperature: float) -> float:
        x = temperature / limit
        shape = math.log((1 + x) / (1 - x)) + 2 * math.atan(x)
        return 500.0 / (4 * EMISSION * limit**3) * shape

    duration = time(target) - time(100.0)
    found = plate(500.0, 0.0).advance(100.0, EMISSION * limit**4, duration)
    assert found == pytest.approx(target, abs=1e-3)


@pytest.mark.parametrize("capacity", [1.0, 1e3, 1e6])
def test_any_heat_capacity_is_stable(capacity: float) -> None:
    node = plate(capacity, 5.0)
    temperature = node.advance(3.0, 100.0, 60.0)
    assert 3.0 < temperature <= node.equilibrium(100.0) * (1 + 1e-9)


@pytest.mark.parametrize(
    ("values", "error"),
    [
        (((2.0, 0.0, 0.0), 0.1, 0.5, 0.5), "vector unitario"),
        (((1.0, 0.0, 0.0), 0.0, 0.5, 0.5), "área"),
        (((1.0, 0.0, 0.0), 0.1, 1.1, 0.5), "absortividad"),
        (((1.0, 0.0, 0.0), 0.1, math.nan, 0.5), "absortividad"),
        (((1.0, 0.0, 0.0), 0.1, 0.5, 0.0), "emisividad"),
    ],
)
def test_invalid_surfaces_are_rejected(
    values: tuple[tuple[float, float, float], float, float, float], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        ThermalSurface(*values)


def test_invalid_nodes_are_rejected() -> None:
    surfaces = plate(1.0, 0.0).surfaces
    with pytest.raises(ValueError, match="capacidad térmica"):
        ThermalNode(0.0, surfaces, 1.0)
    with pytest.raises(ValueError, match="al menos una superficie"):
        ThermalNode(1.0, (), 1.0)
    with pytest.raises(ValueError, match="calor interno"):
        ThermalNode(1.0, surfaces, -1.0)
    with pytest.raises(ValueError, match="temperatura inicial"):
        ThermalSystem(plate(1.0, 0.0), 0.0)
