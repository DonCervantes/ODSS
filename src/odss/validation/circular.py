"""Órbita circular de 400 km con un ángulo beta elegido, sin perturbaciones.

Sirve para comparar con cálculos manuales.
"""

import math
from collections.abc import Callable, Sequence
from datetime import UTC, datetime

import numpy as np

from odss.core.bus import Bus
from odss.core.constants import MU_EARTH, R_EARTH
from odss.core.eop import bundled_eop
from odss.core.integrators import DOP853
from odss.core.messages import Array, Message
from odss.core.scheduler import Simulation, Subsystem
from odss.core.time import tt_from_utc
from odss.models.attitude import RigidBody, SpacecraftDynamics
from odss.models.ephemeris import sun_state
from odss.models.orbit import OrbitDynamics

T0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
RADIUS = R_EARTH + 400e3
"""Radio de la órbita [m]."""
PERIOD = 2 * math.pi * math.sqrt(RADIUS**3 / MU_EARTH)
"""Periodo de la órbita [s]."""
SUN = sun_state(T0)[0] / np.linalg.norm(sun_state(T0)[0])
"""Dirección del Sol en ECI."""
IRRADIANCE = 1361.0 / 0.9909**2
"""Irradiancia [W/m²]. El 1 de marzo de 2025 el Sol está a 0.9909 ua."""
SPHERE = RigidBody(((0.01, 0.0, 0.0), (0.0, 0.01, 0.0), (0.0, 0.0, 0.01)))


def perpendicular(axis: Array) -> Array:
    """Calcular el vector perpendicular al Sol más cercano a un eje."""
    vector: Array = axis - (axis @ SUN) * SUN
    return vector / np.linalg.norm(vector)


SIDE = perpendicular(np.array([0.0, 0.0, 1.0]))
"""Dirección perpendicular al Sol, en ECI."""


def orbit_normal(beta: float) -> Array:
    """Calcular la normal de una órbita con un ángulo beta dado [grados]."""
    angle = math.radians(beta)
    normal: Array = math.sin(angle) * SUN + math.cos(angle) * SIDE
    return normal


def ascending_node(normal: Array) -> Array:
    """Calcular la posición inicial de la simulación, como vector unitario."""
    node: Array = np.cross([0.0, 0.0, 1.0], normal)
    return node / np.linalg.norm(node)


def initial_state(normal: Array) -> Array:
    """Calcular la posición y la velocidad iniciales [m, m/s]."""
    node = ascending_node(normal)
    speed = math.sqrt(MU_EARTH / RADIUS)
    return np.concatenate((RADIUS * node, speed * np.cross(normal, node)))


def half_shadow(normal: Array) -> float:
    """Calcular a mano la mitad del arco en la sombra cilíndrica [rad]."""
    cos_beta = math.sqrt(1.0 - (normal @ SUN) ** 2)
    ratio = math.sqrt(RADIUS**2 - R_EARTH**2) / (RADIUS * cos_beta)
    return math.acos(ratio) if ratio < 1.0 else 0.0


def simulate(
    subsystems: Sequence[Subsystem],
    normal: Array,
    steps: int,
    record: Callable[[float, Bus], None],
    *,
    omega: Array | None = None,
    events: Sequence[Message] = (),
    duration: float = PERIOD,
) -> None:
    """Simular la órbita, con los ejes del cuerpo alineados al inicio con ECI."""
    spin = np.zeros(3) if omega is None else omega
    Simulation(
        SpacecraftDynamics(OrbitDynamics(j2=False, eop=bundled_eop()), SPHERE),
        [*initial_state(normal), 0.0, 0.0, 0.0, 1.0, *spin],
        DOP853(1e-10, (1e-6,) * 3 + (1e-9,) * 10, first_step=1.0),
        subsystems,
        T0,
        duration,
        duration / steps,
        events=events,
    ).run(record)
