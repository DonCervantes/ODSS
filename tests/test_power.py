"""Paneles, batería y balance de energía (VAL-EPS-01 y REQ-EPS-002)."""

import math
from datetime import UTC, datetime

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.constants import AU, MU_EARTH, R_EARTH
from odss.core.eop import bundled_eop
from odss.core.integrators import DOP853
from odss.core.messages import Array, EnergyBalance, OperatingMode, PowerState
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.attitude import RigidBody, SpacecraftDynamics
from odss.models.ephemeris import sun_state
from odss.models.orbit import OrbitDynamics
from odss.models.power import Battery, SolarPanel
from odss.subsystems.eps import PowerSystem

T0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
A = R_EARTH + 400e3
PERIOD = 2 * math.pi * math.sqrt(A**3 / MU_EARTH)
SUN = sun_state(T0)[0] / np.linalg.norm(sun_state(T0)[0])
BATTERY = Battery(100e3, 20e3, 0.9, 0.8)
SPHERE = RigidBody(((0.01, 0.0, 0.0), (0.0, 0.01, 0.0), (0.0, 0.0, 0.01)))


def perpendicular(axis: Array) -> Array:
    """Vector unitario perpendicular al Sol y lo más cercano posible a un eje."""
    vector: Array = axis - (axis @ SUN) * SUN
    return vector / np.linalg.norm(vector)


def simulate(
    system: PowerSystem,
    normal: Array,
    steps: int,
    omega: Array | None = None,
    events: tuple[tuple[float, int], ...] = ((0.0, 0),),
    duration: float = PERIOD,
) -> list[tuple[PowerState, EnergyBalance]]:
    """Simular una órbita circular con los ejes del cuerpo alineados con ECI."""
    node = np.cross([0.0, 0.0, 1.0], normal)
    node /= np.linalg.norm(node)
    speed = math.sqrt(MU_EARTH / A)
    spin = np.zeros(3) if omega is None else omega
    y0 = [*(A * node), *(speed * np.cross(normal, node)), 0.0, 0.0, 0.0, 1.0, *spin]
    rows = []

    def record(_: float, bus: Bus) -> None:
        rows.append((bus.latest(PowerState), bus.latest(EnergyBalance)))

    step = duration / steps
    Simulation(
        SpacecraftDynamics(OrbitDynamics(j2=False, eop=bundled_eop()), SPHERE),
        y0,
        DOP853(1e-10, (1e-6,) * 3 + (1e-9,) * 10, first_step=1.0),
        [system],
        T0,
        duration,
        step,
        events=[OperatingMode(T0 + t, mode) for t, mode in events],
    ).run(record)
    return rows


def sunlit_time(normal: Array) -> float:
    """Tiempo iluminado de una órbita circular, con la sombra cilíndrica."""
    cos_beta = math.sqrt(1.0 - (normal @ SUN) ** 2)
    ratio = math.sqrt(A**2 - R_EARTH**2) / (A * cos_beta)
    half_shadow = math.acos(ratio) if ratio < 1.0 else 0.0
    return PERIOD * (1.0 - half_shadow / math.pi)


@pytest.mark.parametrize("beta", [0.0, 40.0, 80.0])
@pytest.mark.parametrize("incidence", [0.0, 60.0, 120.0])
def test_energy_of_one_orbit_matches_the_manual_calculation(
    beta: float, incidence: float
) -> None:
    """VAL-EPS-01: potencia constante por el tiempo iluminado."""
    side = perpendicular(np.array([0.0, 0.0, 1.0]))
    angle, tilt = math.radians(beta), math.radians(incidence)
    normal = math.sin(angle) * SUN + math.cos(angle) * side
    x, y, z = math.cos(tilt) * SUN + math.sin(tilt) * side
    system = PowerSystem([SolarPanel((x, y, z), 0.02, 0.3)], BATTERY, 50e3, [0.0])
    rows = simulate(system, normal, steps=93)
    # El 1 de marzo de 2025 el Sol está a 0.9909 ua.
    power = 0.3 * 0.02 * 1361.0 / 0.9909**2 * max(0.0, math.cos(tilt))
    expected = power * sunlit_time(normal)
    assert rows[-1][1].generated == pytest.approx(expected, rel=2e-3, abs=1e-6)
    assert max(state.p_gen for state, _ in rows) == pytest.approx(power, rel=2e-3)


@pytest.mark.parametrize(("degrees", "error"), [(15.0, 0.01), (45.0, 0.06)])
def test_rotating_panel_generates_the_mean_of_the_cosine(
    degrees: float, error: float
) -> None:
    """Un panel que gira de cara al Sol recibe 1/pi de la irradiancia."""
    steps = 744
    axis = perpendicular(np.array([0.0, 0.0, 1.0]))
    omega = math.radians(degrees) / (PERIOD / steps) * axis
    normal = math.sin(math.radians(80)) * SUN + math.cos(math.radians(80)) * axis
    x, y, z = SUN
    system = PowerSystem([SolarPanel((x, y, z), 0.02, 0.3)], BATTERY, 50e3, [0.0])
    rows = simulate(system, normal, steps, omega)
    expected = 0.3 * 0.02 * 1361.0 / 0.9909**2 / math.pi * PERIOD
    assert rows[-1][1].generated == pytest.approx(expected, rel=error)


def test_energy_is_conserved_through_every_limit() -> None:
    """REQ-EPS-002, con la batería llena y agotada durante la misma órbita."""
    battery = Battery(6e3, 1e3, 0.9, 0.8)
    x, y, z = SUN
    system = PowerSystem([SolarPanel((x, y, z), 0.02, 0.3)], battery, 5e3, [2.0, 12.0])
    normal = perpendicular(np.array([0.0, 0.0, 1.0]))
    rows = simulate(system, normal, 186, events=((0.0, 0), (PERIOD / 3, 1)))
    states, balances = zip(*rows, strict=True)
    last = balances[-1]
    assert last.discarded > 100.0
    assert last.deficit > 100.0
    assert last.lost > 100.0
    assert max(s.energy for s in states) == pytest.approx(6e3)
    assert min(s.energy for s in states) == pytest.approx(1e3)
    for state, balance in rows:
        residual = (
            balance.generated
            + balance.deficit
            - balance.consumed
            - balance.lost
            - balance.discarded
            - (state.energy - 5e3)
        )
        assert abs(residual) < 1e-9 * last.generated
        assert state.soc == pytest.approx(state.energy / 6e3)
    # Integral independiente, a partir de las potencias publicadas.
    step = PERIOD / 186
    load = sum(state.p_load for state in states[:-1]) * step
    generation = np.trapezoid([state.p_gen for state in states], dx=step)
    assert last.consumed == pytest.approx(load)
    assert last.generated == pytest.approx(generation, rel=0.01)


def test_mode_changes_apply_from_their_time() -> None:
    x, y, z = -SUN
    system = PowerSystem([SolarPanel((x, y, z), 0.02, 0.3)], BATTERY, 80e3, [1.0, 5.0])
    normal = perpendicular(np.array([0.0, 0.0, 1.0]))
    rows = simulate(
        system, normal, 10, events=((0.0, 0), (30.0, 1), (70.0, 0)), duration=100.0
    )
    assert [state.p_load for state, _ in rows] == [1.0] * 3 + [5.0] * 4 + [1.0] * 4
    assert rows[-1][1].consumed == pytest.approx(60.0 + 5.0 * 40.0)
    # Sin luz, la batería entrega todo el consumo con su eficiencia de descarga.
    assert rows[-1][0].energy == pytest.approx(80e3 - 260.0 / 0.8)


def test_unknown_mode_is_rejected() -> None:
    system = PowerSystem([], BATTERY, 80e3, [1.0])
    with pytest.raises(ValueError, match="No existe el modo de operación 1"):
        simulate(system, np.array([1.0, 0.0, 0.0]), 1, events=((0.0, 1),), duration=1.0)


def test_irradiance_follows_the_inverse_square_law() -> None:
    panel = SolarPanel((0.0, 0.0, 1.0), 2.0, 0.5)
    assert panel.power(np.array([0.0, 0.0, AU])) == pytest.approx(1361.0)
    assert panel.power(np.array([0.0, 0.0, 2 * AU])) == pytest.approx(1361.0 / 4)


@pytest.mark.parametrize(
    ("energy", "net", "expected"),
    [
        (50e3, 1000.0, (900.0, 100.0, 0.0, 0.0)),
        (50e3, -800.0, (-1000.0, 200.0, 0.0, 0.0)),
        (50e3, 0.0, (0.0, 0.0, 0.0, 0.0)),
        (99.1e3, 5000.0, (900.0, 100.0, 4000.0, 0.0)),
        (21e3, -5000.0, (-1000.0, 200.0, 0.0, 4200.0)),
        (100e3, 10.0, (0.0, 0.0, 10.0, 0.0)),
        (20e3, -10.0, (0.0, 0.0, 0.0, 10.0)),
    ],
)
def test_battery_exchange(
    energy: float, net: float, expected: tuple[float, ...]
) -> None:
    generated, demanded = (net + 100.0, 100.0) if net >= 0 else (100.0, 100.0 - net)
    result = BATTERY.exchange(energy, generated, demanded)
    found = (result.stored, result.lost, result.discarded, result.deficit)
    assert found == pytest.approx(expected, abs=1e-9)


@pytest.mark.parametrize(
    ("normal", "area", "efficiency", "error"),
    [
        ((1.0, 1.0, 0.0), 0.02, 0.3, "vector unitario"),
        ((math.nan, 0.0, 0.0), 0.02, 0.3, "vector unitario"),
        ((1.0, 0.0, 0.0), 0.0, 0.3, "área"),
        ((1.0, 0.0, 0.0), math.inf, 0.3, "área"),
        ((1.0, 0.0, 0.0), 0.02, 1.1, "eficiencia"),
        ((1.0, 0.0, 0.0), 0.02, math.nan, "eficiencia"),
    ],
)
def test_invalid_panels_are_rejected(
    normal: tuple[float, float, float], area: float, efficiency: float, error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        SolarPanel(normal, area, efficiency)


@pytest.mark.parametrize(
    ("values", "error"),
    [
        ((1.0, 1.0, 0.9, 0.9), "capacidad"),
        ((math.inf, 0.0, 0.9, 0.9), "capacidad"),
        ((1.0, -0.1, 0.9, 0.9), "capacidad"),
        ((1.0, 0.0, 0.0, 0.9), "eficiencias"),
        ((1.0, 0.0, 0.9, 1.1), "eficiencias"),
    ],
)
def test_invalid_batteries_are_rejected(
    values: tuple[float, float, float, float], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        Battery(*values)


@pytest.mark.parametrize("energy", [19e3, 101e3, math.nan])
def test_initial_energy_must_be_within_the_battery(energy: float) -> None:
    with pytest.raises(ValueError, match="energía inicial"):
        PowerSystem([], BATTERY, energy, [1.0])


@pytest.mark.parametrize("load", [-1.0, math.inf, math.nan])
def test_loads_must_be_finite_and_not_negative(load: float) -> None:
    with pytest.raises(ValueError, match="consumos"):
        PowerSystem([], BATTERY, 50e3, [1.0, load])
