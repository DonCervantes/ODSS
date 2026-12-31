"""Comparación de la actitud con Basilisk (VAL-ACT-01 y VAL-ACT-02).

La referencia se genera con `tools/generate_basilisk_attitude.py`.
"""

import json
import math
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from odss.config import load_scenario
from odss.core.bus import Bus
from odss.core.integrators import DOP853, Integrator
from odss.core.messages import (
    Array,
    AttitudeState,
    Message,
    MomentCommand,
    OrbitState,
)
from odss.core.scheduler import Simulation, Subsystem
from odss.models.attitude import SpacecraftDynamics
from odss.models.orbit import OrbitDynamics
from odss.subsystems.adcs import BdotController, MagneticEnvironment, Magnetorquer

DATA = json.loads(
    (Path(__file__).parent / "data" / "basilisk_attitude.json").read_text("utf-8")
)
SCENARIO = load_scenario(
    Path(__file__).parents[1] / "escenarios" / "frenado_bdot_3u.toml"
)
ORBIT = 5580.0
PRECISE = DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 10, first_step=1.0)


def compare(
    case: str,
    step: float,
    integrator: Integrator,
    subsystems: Sequence[Subsystem],
    events: Sequence[Message] = (),
) -> tuple[Array, Array, Array]:
    """Devolver tiempo [s], error de actitud y velocidad angular [grados y grados/s]."""
    reference = DATA[case]
    states: list[tuple[AttitudeState, OrbitState]] = []

    def record(t: float, bus: Bus) -> None:
        states.append((bus.latest(AttitudeState), bus.latest(OrbitState)))

    assert SCENARIO.attitude is not None
    setup = SCENARIO.simulation()
    orbit = OrbitDynamics(j2=False, eop=SCENARIO.dynamics.eop)
    Simulation(
        SpacecraftDynamics(orbit, SCENARIO.attitude.body, bool(subsystems)),
        setup.y0,
        integrator,
        subsystems,
        setup.t0,
        reference["t"][-1],
        step,
        output_every=round(60.0 / step),
        events=events,
    ).run(record)
    r = np.array([orbit_state.r_eci for _, orbit_state in states])
    np.testing.assert_allclose(r, reference["r_eci"], atol=1e-3)
    q = np.array([state.q for state, _ in states])
    # Especificaciones, sección 6.8.
    overlap = np.abs(np.sum(q * np.array(reference["q"]), axis=1))
    error = np.degrees(2.0 * np.arccos(np.minimum(overlap, 1.0)))
    speed = np.degrees([np.linalg.norm(state.omega) for state, _ in states])
    return np.array(reference["t"]), error, speed


def test_free_rotation() -> None:
    _, error, _ = compare("free", 60.0, PRECISE, [])
    assert max(error) < 1e-4


def test_constant_moment() -> None:
    moment = np.array(DATA["constant_moment"])
    t0 = SCENARIO.simulation().t0
    subsystems: list[Subsystem] = [
        MagneticEnvironment(SCENARIO.dynamics.eop),
        Magnetorquer(0.2),
    ]
    command = MomentCommand(t0, moment)
    _, error, _ = compare("constant", 10.0, PRECISE, subsystems, [command])
    assert max(error) < 2e-3


def test_detumbling() -> None:
    """VAL-ACT-02 en la primera órbita y VAL-ACT-01 al cabo de dos."""
    assert SCENARIO.control is not None
    subsystems: list[Subsystem] = [
        MagneticEnvironment(SCENARIO.dynamics.eop),
        BdotController(SCENARIO.control.gain),
        Magnetorquer(SCENARIO.control.max_moment),
    ]
    t, error, speed = compare("bdot", 1.0, SCENARIO.integrator, subsystems)
    assert max(error[t <= ORBIT]) < 0.03
    assert max(error) < 0.1
    final = math.degrees(float(np.linalg.norm(DATA["bdot"]["omega"][-1])))
    assert speed[0] > 10.0
    assert speed[-1] < 0.5
    assert abs(speed[-1] - final) < 1e-3
