"""Elementos orbitales clásicos.

Notes
-----
Describen la órbita kepleriana con la misma posición y velocidad que el satélite.

Supuestos:

- la órbita es una elipse;
- solo actúa la gravedad central. Con perturbaciones, los elementos cambian con el
  tiempo.

References
----------
- Vallado (2013), *Fundamentals of Astrodynamics and Applications*, algoritmos 9 y 10.
- Battin (1999), *An Introduction to the Mathematics and Methods of Astrodynamics*,
  sección 4.3.
"""

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from odss.core.constants import MU_EARTH
from odss.core.vectors import cross

Array = NDArray[np.float64]

_SINGULAR = 1e-11
"""Excentricidad o seno de la inclinación por debajo de los que un ángulo deja de
estar definido."""


@dataclass(frozen=True, slots=True)
class OrbitalElements:
    """Elementos osculadores de una órbita elíptica.

    Se refieren al marco del estado del que provienen. En GCRF, la inclinación se
    mide respecto a su eje Z, que hoy se aparta unos 0.15° del polo terrestre.

    Attributes
    ----------
    a
        Semieje mayor [m].
    e
        Excentricidad [-], en [0, 1).
    i
        Inclinación [rad], en [0, π].
    raan
        Ascensión recta del nodo ascendente [rad].
    argp
        Argumento del perigeo [rad].
    nu
        Anomalía verdadera [rad].
    """

    a: float
    e: float
    i: float
    raan: float
    argp: float
    nu: float

    def __post_init__(self) -> None:
        if not all(map(math.isfinite, (self.a, self.raan, self.argp, self.nu))):
            raise ValueError("Los elementos orbitales deben ser finitos")
        if self.a <= 0.0:
            raise ValueError("El semieje mayor debe ser positivo")
        if not 0.0 <= self.e < 1.0:
            raise ValueError("La excentricidad debe estar en [0, 1)")
        if not 0.0 <= self.i <= math.pi:
            raise ValueError("La inclinación debe estar entre 0 y π radianes")

    @property
    def period(self) -> float:
        """Periodo orbital sin perturbaciones [s]."""
        return 2.0 * math.pi * math.sqrt(self.a**3 / MU_EARTH)


def elements_to_state(elements: OrbitalElements) -> tuple[Array, Array]:
    """Convertir elementos orbitales en posición [m] y velocidad [m/s].

    References
    ----------
    Vallado (2013), algoritmo 10.
    """
    node, normal = _plane(elements.i, elements.raan)
    transverse = cross(normal, node)
    p = elements.a * (1.0 - elements.e**2)
    u = elements.argp + elements.nu
    radius = p / (1.0 + elements.e * math.cos(elements.nu))
    speed = math.sqrt(MU_EARTH / p)
    radial_rate = speed * elements.e * math.sin(elements.nu)
    transverse_rate = speed * (1.0 + elements.e * math.cos(elements.nu))
    radial = math.cos(u) * node + math.sin(u) * transverse
    along = -math.sin(u) * node + math.cos(u) * transverse
    return radius * radial, radial_rate * radial + transverse_rate * along


def state_to_elements(r: ArrayLike, v: ArrayLike) -> OrbitalElements:
    """Convertir posición [m] y velocidad [m/s] en elementos orbitales.

    Los ángulos quedan en [0, 2π). Cuando uno no está definido, vale cero y el
    siguiente absorbe su valor:

    - órbita circular: ``argp = 0`` y ``nu`` se mide desde el nodo;
    - órbita ecuatorial: ``raan = 0`` y ``argp`` se mide desde el eje X.

    Raises
    ------
    ValueError
        Si la órbita no es una elipse.
    """
    r = np.asarray(r, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    finite = np.isfinite(r).all() and np.isfinite(v).all()
    if r.shape != (3,) or v.shape != (3,) or not finite:
        raise ValueError("Posición y velocidad deben ser vectores finitos de 3")
    radius = math.sqrt(r @ r)
    momentum = cross(r, v)
    h = math.sqrt(momentum @ momentum)
    if h == 0.0:
        raise ValueError("La trayectoria es una recta, no una elipse")
    inverse_a = 2.0 / radius - (v @ v) / MU_EARTH
    if inverse_a <= 0.0:
        raise ValueError("La velocidad es de escape: la órbita no es una elipse")

    # Se usa atan2 en lugar de arccos, que pierde precisión cerca de 0 y π.
    horizontal = math.hypot(momentum[0], momentum[1])
    i = math.atan2(horizontal, momentum[2])
    raan = 0.0
    if horizontal > _SINGULAR * h:
        raan = math.atan2(momentum[0], -momentum[1])
    node, _ = _plane(i, raan)
    u = math.atan2(r @ cross(momentum / h, node), r @ node)

    e_cos = h**2 / (MU_EARTH * radius) - 1.0
    e_sin = (r @ v) * h / (MU_EARTH * radius)
    e = math.hypot(e_cos, e_sin)
    nu = math.atan2(e_sin, e_cos) if e > _SINGULAR else u
    return OrbitalElements(
        a=1.0 / inverse_a, e=e, i=i, raan=_wrap(raan), argp=_wrap(u - nu), nu=_wrap(nu)
    )


def propagate_kepler(r: Array, v: Array, dt: float) -> Array:
    """Calcular la posición tras ``dt`` segundos de movimiento kepleriano [m].

    Parameters
    ----------
    r, v
        Posición [m] y velocidad [m/s] iniciales, de una órbita elíptica.
    dt
        Tiempo transcurrido [s].

    References
    ----------
    Battin (1999), sección 4.3: coeficientes de Lagrange con la diferencia de
    anomalía excéntrica.
    """
    radius = math.sqrt(r @ r)
    a = 1.0 / (2.0 / radius - float(v @ v) / MU_EARTH)
    if not a > 0.0:
        raise ValueError("La velocidad es de escape: la órbita no es una elipse")
    n = math.sqrt(MU_EARTH / a**3)
    e_cos = 1.0 - radius / a
    e_sin = float(r @ v) / math.sqrt(MU_EARTH * a)
    mean = n * dt
    x = mean
    for _ in range(50):
        sin, cos = math.sin(x), math.cos(x)
        error = x - e_cos * sin + e_sin * (1.0 - cos) - mean
        x -= error / (1.0 - e_cos * cos + e_sin * sin)
        if abs(error) < 1e-13 * max(1.0, abs(mean)):
            break
    f = 1.0 - a / radius * (1.0 - math.cos(x))
    g = dt - (x - math.sin(x)) / n
    position: Array = f * r + g * v
    return position


def _plane(i: float, raan: float) -> tuple[Array, Array]:
    """Calcular los vectores unitarios del nodo ascendente y normal a la órbita."""
    node = np.array([math.cos(raan), math.sin(raan), 0.0])
    normal = np.array(
        [
            math.sin(i) * math.sin(raan),
            -math.sin(i) * math.cos(raan),
            math.cos(i),
        ]
    )
    return node, normal


def _wrap(angle: float) -> float:
    """Llevar un ángulo a [0, 2π)."""
    wrapped = angle % (2.0 * math.pi)
    # El módulo de un negativo muy pequeño se redondea justo a 2π.
    return 0.0 if wrapped == 2.0 * math.pi else wrapped
