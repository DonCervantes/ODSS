"""Pruebas del planificador."""

import hashlib
import math
import os
import subprocess
import sys
from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.constants import MU_EARTH, R_EARTH
from odss.core.integrators import DOP853, RK4, Array, Derivative
from odss.core.messages import AttitudeState, Message, OrbitState
from odss.core.quaternion import quaternion_to_dcm
from odss.core.scheduler import MessageTypes, Simulation, execution_order

T0 = 7.9e8


@dataclass(frozen=True, slots=True, eq=False)
class Position(Message):
    x: float


@dataclass(frozen=True, slots=True, eq=False)
class Command(Message):
    u: float


@dataclass(frozen=True, slots=True, eq=False)
class Mode(Message):
    gain: float


class Integral:
    """Dinámica dx/dt = u, con solución exacta si u es constante por intervalo."""

    def inputs(self) -> MessageTypes:
        return {Command}

    def outputs(self) -> MessageTypes:
        return {Position}

    def derivative(self, bus: Bus) -> Derivative:
        u = bus.latest(Command).u
        return lambda t, y: np.array([u])

    def messages(self, t: float, y: Array) -> Iterable[Message]:
        yield Position(t, float(y[0]))


@dataclass
class Fake:
    """Subsistema configurable que registra cuándo se ejecuta."""

    name: str
    consumes: MessageTypes = field(default_factory=set)
    produces: MessageTypes = field(default_factory=set)

    def inputs(self) -> MessageTypes:
        return self.consumes

    def outputs(self) -> MessageTypes:
        return self.produces

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        self.rng = rng

    def step(self, t: float, bus: Bus) -> None:
        pass


class Controller(Fake):
    """Control proporcional con ruido: u = -ganancia * x + ruido."""

    def __init__(self, noise: float = 0.0, name: str = "control") -> None:
        super().__init__(name, {Position}, {Command})
        self.noise = noise

    def step(self, t: float, bus: Bus) -> None:
        noise = self.noise * self.rng.normal()
        bus.publish(Command(t, -0.5 * bus.latest(Position).x + noise))


def simulate(simulation: Simulation) -> list[tuple[float, float, float]]:
    rows: list[tuple[float, float, float]] = []
    simulation.run(
        lambda t, bus: rows.append((t, bus.latest(Position).x, bus.latest(Command).u))
    )
    return rows


def simulation(*extra: Fake, noise: float = 0.0, seed: int = 0) -> Simulation:
    return Simulation(
        dynamics=Integral(),
        y0=[1.0],
        integrator=RK4(0.1),
        subsystems=[*extra, Controller(noise)],
        t0=0.0,
        duration=5.0,
        step=1.0,
        seed=seed,
    )


def test_command_is_held_during_each_interval() -> None:
    """Con el comando constante, x se reduce a la mitad en cada intervalo.

    Con control continuo se reduciría en un factor exp(-0.5).
    """
    rows = simulate(simulation())
    np.testing.assert_allclose(
        rows, [(k, 0.5**k, -0.5 * 0.5**k) for k in range(6)], rtol=1e-12
    )


def test_output_interval() -> None:
    times: list[float] = []
    Simulation(
        Integral(), [1.0], RK4(1.0), [Controller()], T0, 1.0, 0.1, output_every=5
    ).run(lambda t, bus: times.append(t))
    np.testing.assert_allclose(np.array(times) - T0, [0.0, 0.5, 1.0], atol=1e-6)


def test_same_seed_gives_identical_results() -> None:
    first = simulation(noise=0.1, seed=3)
    assert simulate(first) == simulate(first) == simulate(simulation(noise=0.1, seed=3))
    assert simulate(first) != simulate(simulation(noise=0.1, seed=4))


def test_adding_a_subsystem_does_not_change_the_noise_of_others() -> None:
    alone = simulate(simulation(noise=0.1))
    assert simulate(simulation(Fake("otro"), noise=0.1)) == alone


def digest() -> str:
    """Resumen de una simulación con ruido y varios subsistemas empatados."""
    extra = [Fake(name, {Position}) for name in "dbca"]
    rows = simulate(simulation(*extra, noise=0.1, seed=11))
    return hashlib.sha256(np.array(rows).tobytes()).hexdigest()


def test_separate_processes_give_the_same_hash() -> None:
    """REQ-SYS-006, con distinta semilla de hash de Python en cada proceso."""
    code = "import test_scheduler; print(test_scheduler.digest())"
    for hash_seed in ("1", "2"):
        result = subprocess.run(
            [sys.executable, "-c", code],
            env={**os.environ, "PYTHONHASHSEED": hash_seed},
            cwd=os.path.dirname(__file__),
            capture_output=True,
            text=True,
            check=True,
        )
        assert result.stdout.strip() == digest()


def test_events_are_published_at_the_next_interval() -> None:
    gains: list[tuple[float, float]] = []

    class Reader(Fake):
        def step(self, t: float, bus: Bus) -> None:
            gains.append((t, bus.latest(Mode).gain))

    Simulation(
        Integral(),
        [1.0],
        RK4(1.0),
        [Reader("lector", {Mode}), Controller()],
        t0=0.0,
        duration=3.0,
        step=1.0,
        events=[Mode(1.5, 20.0), Mode(0.0, 10.0), Mode(3.0, 30.0)],
    ).run(lambda t, bus: None)
    assert gains == [(0.0, 10.0), (1.0, 10.0), (2.0, 20.0), (3.0, 30.0)]


def test_order_follows_the_messages() -> None:
    a = Fake("a", {Command, Mode})
    b = Fake("b", {Position}, {Mode})
    c = Controller(name="c")
    d = Fake("d", {Position})
    assert execution_order(Integral(), [a, b, c, d]) == [b, c, d, a]
    assert execution_order(Integral(), [d, a, c, b]) == [d, c, b, a]


@pytest.mark.parametrize(
    ("subsystems", "error"),
    [
        ([], "Nadie produce Command, que usa dinámica"),
        ([Controller(), Fake("x", {Mode})], "Nadie produce Mode, que usa x"),
        ([Controller(), Fake("x", set(), {Command})], "más de un productor"),
        ([Controller(), Fake("x", set(), {Position})], "más de un productor"),
        ([Controller(), Fake("control")], "mismo nombre"),
        (
            [Fake("x", {Mode}, {Command}), Fake("y", {Command}, {Mode})],
            "ciclo entre subsistemas: (x -> y -> x|y -> x -> y)",
        ),
    ],
)
def test_invalid_connections_fail_before_running(
    subsystems: list[Fake], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        Simulation(Integral(), [1.0], RK4(1.0), subsystems, 0.0, 1.0, 1.0)


@pytest.mark.parametrize(
    ("t0", "duration", "step", "every", "event", "error"),
    [
        (math.nan, 1.0, 1.0, 1, 0.0, "finitos"),
        (0.0, 0.0, 1.0, 1, 0.0, "positivos"),
        (0.0, 1.0, -1.0, 1, 0.0, "positivos"),
        (0.0, 1.0, 0.3, 1, 0.0, "múltiplo"),
        (0.0, 1.0, 1.0, 0, 0.0, "output_every"),
        (0.0, 1.0, 1.0, 1, 2.0, "fuera de la simulación"),
    ],
)
def test_invalid_times_fail_before_running(
    t0: float, duration: float, step: float, every: int, event: float, error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        Simulation(
            Integral(),
            [1.0],
            RK4(1.0),
            [Controller()],
            t0,
            duration,
            step,
            output_every=every,
            events=[Mode(event, 1.0)],
        )


class OrbitAndSpin:
    """Órbita kepleriana y giro constante en Z, en un solo estado."""

    def inputs(self) -> MessageTypes:
        return set()

    def outputs(self) -> MessageTypes:
        return {OrbitState, AttitudeState}

    def derivative(self, bus: Bus) -> Derivative:
        def f(t: float, y: Array) -> Array:
            r, q, w = y[:3], y[6:10], y[12]
            dy = np.zeros(13)
            dy[:3] = y[3:6]
            dy[3:6] = -MU_EARTH / math.sqrt(r @ r) ** 3 * r
            dy[6:10] = 0.5 * w * np.array([q[1], -q[0], q[3], -q[2]])
            return dy

        return f

    def messages(self, t: float, y: Array) -> Iterable[Message]:
        yield OrbitState(t, y[:3], y[3:6])
        yield AttitudeState(t, y[6:10], y[10:13])


def test_orbit_and_attitude_advance_together() -> None:
    """Dividir una órbita en intervalos no degrada la solución exacta."""
    a = R_EARTH + 500e3
    n = math.sqrt(MU_EARTH / a**3)
    spin = 0.01
    y0 = [a, 0, 0, 0, a * n, 0, 0, 0, 0, 1, 0, 0, spin]
    atol = (1e-8,) * 3 + (1e-12,) * 10
    checked = 0

    def check(t: float, bus: Bus) -> None:
        nonlocal checked
        orbit, attitude = bus.latest(OrbitState), bus.latest(AttitudeState)
        assert orbit.t == attitude.t == t
        dt = t - T0
        exact = [a * math.cos(n * dt), a * math.sin(n * dt), 0]
        np.testing.assert_allclose(orbit.r_eci, exact, atol=1e-2, rtol=0)
        x_body = quaternion_to_dcm(attitude.q) @ [1, 0, 0]
        exact = [math.cos(spin * dt), -math.sin(spin * dt), 0]
        np.testing.assert_allclose(x_body, exact, atol=1e-8)
        checked += 1

    Simulation(
        OrbitAndSpin(),
        y0,
        DOP853(1e-10, atol, 10.0),
        [],
        T0,
        5670.0,
        10.0,
        output_every=9,
    ).run(check)
    assert checked == 64
