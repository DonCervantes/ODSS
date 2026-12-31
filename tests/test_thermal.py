"""Temperatura de los nodos del satélite (VAL-THM-01)."""

import math

import numpy as np
import pytest
from circular_orbit import (
    IRRADIANCE,
    PERIOD,
    RADIUS,
    SIDE,
    SUN,
    ascending_node,
    half_shadow,
    orbit_normal,
    simulate,
)
from scipy.integrate import solve_ivp

from odss.core.bus import Bus
from odss.core.constants import AU, R_EARTH
from odss.core.messages import Array, ThermalState
from odss.models.illumination import earth_view_factor
from odss.models.thermal import (
    Conductance,
    EarthRadiation,
    ThermalNetwork,
    ThermalNode,
    ThermalSurface,
)
from odss.subsystems.solar import SolarEnvironment
from odss.subsystems.thermal import ThermalSystem

SIGMA = 5.670374419e-8
NO_EARTH = EarthRadiation(0.0, 0.0)
H = RADIUS / R_EARTH


def plate(capacity: float, internal: float, direction: Array = SUN) -> ThermalNode:
    """Placa con una cara hacia ``direction`` y otra hacia el lado opuesto."""
    x, y, z = direction
    front = ThermalSurface((x, y, z), 0.05, 0.7, 0.85)
    back = ThermalSurface((-x, -y, -z), 0.05, 0.3, 0.6)
    return ThermalNode(capacity, (front, back), internal)


EMISSION = SIGMA * 0.05 * (0.85 + 0.6)


def advance(node: ThermalNode, initial: float, heat: float, duration: float) -> float:
    """Avanzar un solo nodo."""
    network = ThermalNetwork((node,))
    result = network.advance(np.array([initial]), np.array([heat]), duration)
    return float(result[0])


def run(
    network: ThermalNetwork,
    initial: tuple[float, ...],
    normal: Array,
    steps: int,
    earth: EarthRadiation = NO_EARTH,
    omega: Array | None = None,
) -> list[ThermalState]:
    states: list[ThermalState] = []

    def record(_: float, bus: Bus) -> None:
        states.append(bus.latest(ThermalState))

    system = ThermalSystem(network, initial, earth)
    simulate([SolarEnvironment(), system], normal, steps, record, omega=omega)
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
    last = run(ThermalNetwork((node,)), (initial,), orbit_normal(80.0), 93)[-1]
    heat = absorptivity * 0.05 * IRRADIANCE * abs(math.cos(angle)) + 3.0
    assert last.temperature[0] == pytest.approx((heat / EMISSION) ** 0.25, abs=0.2)
    assert last.q_radiated[0] == pytest.approx(heat, rel=5e-3)
    assert last.q_solar[0] + last.q_internal[0] == pytest.approx(heat, rel=5e-3)


def test_eclipses_match_an_independent_solution() -> None:
    """Una órbita con sombra, frente a SciPy con los cruces analíticos.

    La referencia supone el Sol fijo. En cada órbita se mueve 0.07 grados, que
    retrasan la sombra un segundo.
    """
    normal = SIDE
    states = run(ThermalNetwork((plate(500.0, 2.0),)), (290.0,), normal, 93)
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
            found = states[i].temperature[0]
            assert found == pytest.approx(solution.sol(i * step)[0], abs=0.05)
        temperature = solution.y[0, -1]
    values = [state.temperature[0] for state in states]
    assert max(values) - min(values) > 50.0


def test_nadir_face_and_sensitivity_to_the_albedo() -> None:
    """Una cara siempre hacia la Tierra, con y sin albedo, frente a SciPy."""
    node, area, capacity = ascending_node(SIDE), 0.05, 300.0
    toward, rate = np.cross(SIDE, node), 2 * math.pi / PERIOD
    x, y, z = -node
    body = ThermalNode(capacity, (ThermalSurface((x, y, z), area, 0.7, 0.85),), 4.0)

    def reference(albedo: float) -> Array:
        def change(t: float, temperature: Array) -> Array:
            position = math.cos(rate * t) * node + math.sin(rate * t) * toward
            zenith = float(position @ SUN)
            shadow = zenith < 0.0 and H * math.sqrt(1.0 - zenith**2) < 1.0
            light = albedo * max(0.0, zenith) / H**2
            light += 0.0 if shadow else max(0.0, -zenith)
            heat = 4.0 + area * (0.7 * IRRADIANCE * light + 0.85 * 239.7 / H**2)
            result: Array = heat - SIGMA * area * 0.85 * temperature**4
            return result / capacity

        solution = solve_ivp(
            change,
            (0.0, PERIOD),
            [280.0],
            t_eval=np.linspace(0.0, PERIOD, 187),
            rtol=1e-8,
            max_step=5.0,
        )
        values: Array = solution.y[0]
        return values

    results = []
    for albedo in (0.0, 0.29):
        earth = EarthRadiation(albedo, 239.7)
        states = run(ThermalNetwork((body,)), (280.0,), SIDE, 186, earth, rate * SIDE)
        expected = reference(albedo)
        found = [state.temperature[0] for state in states]
        np.testing.assert_allclose(found, expected, atol=0.05)
        assert states[5].q_infrared[0] == pytest.approx(0.85 * 239.7 * area / H**2)
        results.append((max(found), max(expected)))
    increase = results[1][0] - results[0][0]
    assert increase > 5.0
    assert increase == pytest.approx(results[1][1] - results[0][1], rel=0.01)


@pytest.mark.parametrize("altitude", [100e3, 400e3, 2000e3])
def test_view_factor_matches_the_numerical_integral(altitude: float) -> None:
    """Suma del coseno sobre el disco terrestre, visto desde el satélite."""
    h = 1.0 + altitude / R_EARTH
    edge = math.sqrt(1.0 - 1.0 / h**2)
    count = 400
    cosine = edge + (1.0 - edge) * (np.arange(count) + 0.5) / count
    azimuth = 2 * math.pi * (np.arange(count) + 0.5) / count
    sine = np.sqrt(1.0 - cosine**2)
    solid_angle = (1.0 - edge) / count * 2 * math.pi / count
    for degrees in range(0, 181, 10):
        tilt = math.radians(degrees)
        normal = (math.sin(tilt), 0.0, math.cos(tilt))
        incidence = np.outer(sine, np.cos(azimuth)) * normal[0]
        incidence += cosine[:, None] * normal[2]
        expected = np.clip(incidence, 0.0, None).sum() * solid_angle / math.pi
        to_earth = np.array([0.0, 0.0, h * R_EARTH])
        assert earth_view_factor(normal, to_earth) == pytest.approx(expected, abs=2e-5)


def test_albedo_follows_the_sun_over_the_ground() -> None:
    node = ThermalNode(1.0, (ThermalSurface((0.0, 0.0, 1.0), 2.0, 0.5, 0.4),), 0.0)
    to_earth = np.array([0.0, 0.0, 2 * R_EARTH])
    for degrees, factor in ((0, 1.0), (60, 0.5), (90, 0.0), (180, 0.0)):
        angle = math.radians(degrees)
        to_sun = AU * np.array([math.sin(angle), 0.0, -math.cos(angle)])
        albedo, infrared = node.earth_heat(to_sun, to_earth, EarthRadiation(0.3, 200.0))
        expected = 0.5 * 2.0 * 0.3 * 1361.0 * factor / 4
        assert albedo == pytest.approx(expected, abs=1e-9)
        assert infrared == pytest.approx(0.4 * 2.0 * 200.0 / 4)


@pytest.mark.parametrize("duration", [1.0, 500.0, 1e5])
def test_cooling_matches_the_analytical_solution(duration: float) -> None:
    """Sin calor, ``T = (T0^-3 + 3 k t / C)^(-1/3)``."""
    found = advance(plate(500.0, 0.0), 350.0, 0.0, duration)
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
    found = advance(plate(500.0, 0.0), 100.0, EMISSION * limit**4, duration)
    assert found == pytest.approx(target, abs=1e-3)


@pytest.mark.parametrize("capacity", [1.0, 1e3, 1e6])
def test_any_heat_capacity_is_stable(capacity: float) -> None:
    temperature = advance(plate(capacity, 5.0), 3.0, 100.0, 60.0)
    assert 3.0 < temperature <= (100.0 / EMISSION) ** 0.25 * (1 + 1e-9)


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
    with pytest.raises(ValueError, match="calor interno"):
        ThermalNode(1.0, surfaces, -1.0)
    with pytest.raises(ValueError, match="albedo"):
        EarthRadiation(albedo=1.1)
    with pytest.raises(ValueError, match="infrarroja"):
        EarthRadiation(infrared=math.inf)


INNER = ThermalNode(200.0, (), 3.0)


@pytest.mark.parametrize(
    ("nodes", "links", "error"),
    [
        ((INNER,), (), "nodo térmico 1 no puede perder calor"),
        (
            (plate(1.0, 0.0), INNER, INNER),
            (Conductance(1, 2, 1.0),),
            "nodo térmico 2 no puede perder calor",
        ),
        ((plate(1.0, 0.0),), (Conductance(0, 1, 1.0),), "No existe el nodo térmico 1"),
    ],
)
def test_invalid_networks_are_rejected(
    nodes: tuple[ThermalNode, ...], links: tuple[Conductance, ...], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        ThermalNetwork(nodes, links)


def test_invalid_conductances_are_rejected() -> None:
    with pytest.raises(ValueError, match="dos nodos distintos"):
        Conductance(1, 1, 1.0)
    with pytest.raises(ValueError, match="finita y positiva"):
        Conductance(0, 1, 0.0)


def test_initial_temperatures_are_checked() -> None:
    network = ThermalNetwork((plate(1.0, 0.0),))
    with pytest.raises(ValueError, match="finita y positiva"):
        ThermalSystem(network, (0.0,), NO_EARTH)
    with pytest.raises(ValueError, match="Cada nodo"):
        ThermalSystem(network, (280.0, 280.0), NO_EARTH)


def test_two_nodes_approach_each_other_exponentially() -> None:
    """Casi sin radiación, la diferencia cae como ``exp(-G t (1/C1 + 1/C2))``."""
    skin = ThermalSurface((1.0, 0.0, 0.0), 1e-6, 0.5, 0.5)
    nodes = (ThermalNode(300.0, (skin,), 0.0), ThermalNode(100.0, (), 0.0))
    # Dos uniones entre los mismos nodos se suman.
    links = (Conductance(0, 1, 0.3), Conductance(1, 0, 0.2))
    found = ThermalNetwork(nodes, links).advance(
        np.array([300.0, 260.0]), np.zeros(2), 100.0
    )
    difference = 40.0 * math.exp(-0.5 * 100.0 * (1 / 300 + 1 / 100))
    assert found[0] - found[1] == pytest.approx(difference, rel=1e-4)
    # El calor que pierde uno lo gana el otro.
    assert 300.0 * found[0] + 100.0 * found[1] == pytest.approx(116e3, rel=1e-6)


def three_nodes() -> ThermalNetwork:
    """Exterior, estructura con una cara, y un nodo interno."""
    face = ThermalSurface((0.0, 0.0, 1.0), 0.02, 0.5, 0.8)
    nodes = (plate(80.0, 0.0), ThermalNode(900.0, (face,), 2.0), INNER)
    return ThermalNetwork(nodes, (Conductance(0, 1, 0.8), Conductance(1, 2, 0.15)))


def test_steady_state_of_an_internal_node() -> None:
    """Todo el calor del nodo interno sale por su única conductancia."""
    heat = np.array([20.0, 2.0, 3.0])
    network = three_nodes()
    found = network.advance(np.full(3, 250.0), heat, 1e5)
    assert found[2] - found[1] == pytest.approx(3.0 / 0.15, rel=1e-6)
    assert sum(network.radiated(found)) == pytest.approx(25.0, rel=1e-6)
    np.testing.assert_allclose(network.conducted(found)[2], -3.0, rtol=1e-6)


def test_transient_of_three_nodes_matches_scipy() -> None:
    """REQ-THM-001: solución numérica de referencia, escrita aparte."""
    emission = [EMISSION, SIGMA * 0.02 * 0.8]

    def change(_: float, y: Array) -> list[float]:
        outer, middle, inner = y
        first, second = 0.8 * (middle - outer), 0.15 * (inner - middle)
        return [
            (40.0 + first - emission[0] * outer**4) / 80.0,
            (2.0 - first + second - emission[1] * middle**4) / 900.0,
            (3.0 - second) / 200.0,
        ]

    initial = np.array([200.0, 290.0, 320.0])
    solution = solve_ivp(change, (0.0, 3000.0), initial, "Radau", rtol=1e-9, atol=1e-9)
    network, found = three_nodes(), initial
    for _ in range(50):
        found = network.advance(found, np.array([40.0, 2.0, 3.0]), 60.0)
    np.testing.assert_allclose(found, solution.y[:, -1], atol=1e-3)


def test_energy_balance_closes_over_an_orbit() -> None:
    """El calor recibido menos el radiado es el que almacenan los nodos."""
    initial, steps = (250.0, 280.0, 300.0), 930
    network = three_nodes()
    states = run(network, initial, SIDE, steps, EarthRadiation())
    step = PERIOD / steps
    net = [
        s.q_solar + s.q_albedo + s.q_infrared + s.q_internal - s.q_radiated
        for s in states
    ]
    received = np.trapezoid(net, dx=step, axis=0)
    conducted = np.trapezoid([s.q_conducted for s in states], dx=step, axis=0)
    assert float(np.sum(conducted)) == pytest.approx(0.0, abs=1e-6)
    capacity = np.array([80.0, 900.0, 200.0])
    stored = capacity * (states[-1].temperature - np.array(initial))
    solar = np.trapezoid([sum(s.q_solar) for s in states], dx=step)
    # Cada nodo cierra a menos de 0.2 % del calor solar de la órbita.
    np.testing.assert_allclose(received + conducted, stored, atol=2e-3 * solar)
