"""Dinámica de actitud de un cuerpo rígido, integrada junto con la órbita."""

import math
from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from odss.core.bus import Bus
from odss.core.integrators import Derivative
from odss.core.messages import AttitudeState, Message
from odss.core.scheduler import MessageTypes
from odss.models.orbit import OrbitDynamics

Array = NDArray[np.float64]
Row = tuple[float, float, float]
Matrix = tuple[Row, Row, Row]


def quaternion_rate(q: Array, omega: Array) -> Array:
    """Calcular la derivada del cuaternión de ECI a cuerpo [1/s].

    Parameters
    ----------
    q
        Cuaternión, con el escalar al final.
    omega
        Velocidad angular respecto a ECI, en ejes del cuerpo [rad/s].

    References
    ----------
    Markley y Crassidis (2014), sección 3.1.
    """
    x, y, z, w = q.tolist()
    a, b, c = omega.tolist()
    return np.array(
        [
            0.5 * (w * a - z * b + y * c),
            0.5 * (z * a + w * b - x * c),
            0.5 * (-y * a + x * b + w * c),
            0.5 * (-x * a - y * b - z * c),
        ]
    )


@dataclass(frozen=True, slots=True)
class RigidBody:
    """Cuerpo rígido.

    Attributes
    ----------
    inertia
        Matriz de inercia respecto al centro de masa, en ejes del cuerpo [kg·m²].
        Fuera de la diagonal van los productos de inercia con signo negativo.
    """

    inertia: Matrix
    _inverse: Matrix = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        matrix = np.array(self.inertia, dtype=np.float64)
        if matrix.shape != (3, 3) or not np.isfinite(matrix).all():
            raise ValueError("La inercia debe ser una matriz finita de 3x3")
        if not np.allclose(matrix, matrix.T, rtol=1e-12, atol=0.0):
            raise ValueError("La matriz de inercia debe ser simétrica")
        low, middle, high = np.linalg.eigvalsh(matrix).tolist()
        if low <= 0.0:
            raise ValueError("Los momentos principales de inercia deben ser positivos")
        # Lo cumple todo cuerpo real: Jx + Jy - Jz es la integral de 2 z² dm.
        if low + middle < high * (1.0 - 1e-9):
            raise ValueError(
                "Inercia imposible: el momento principal mayor supera la suma de "
                f"los otros dos ({low:g}, {middle:g} y {high:g} kg·m²)"
            )
        inverse = np.asarray(np.linalg.inv(matrix), dtype=np.float64)
        object.__setattr__(self, "_inverse", _rows(inverse))

    def angular_acceleration(self, omega: Array, torque: Array) -> Array:
        """Calcular la aceleración angular con la ecuación de Euler [rad/s²].

        Parameters
        ----------
        omega
            Velocidad angular respecto a ECI, en ejes del cuerpo [rad/s].
        torque
            Par externo total, en ejes del cuerpo [N·m].

        References
        ----------
        Markley y Crassidis (2014), sección 3.3.
        """
        a, b, c = omega.tolist()
        tx, ty, tz = torque.tolist()
        hx, hy, hz = _product(self.inertia, a, b, c)
        # Par menos el término giroscópico, omega x (J omega).
        tx -= b * hz - c * hy
        ty -= c * hx - a * hz
        tz -= a * hy - b * hx
        return np.array(_product(self._inverse, tx, ty, tz))


@dataclass(frozen=True, slots=True)
class SpacecraftDynamics:
    """Órbita y actitud en un solo estado ``[r, v, q, omega]``.

    El cuaternión se normaliza al publicarlo, no dentro del estado integrado. Es
    equivalente: su ecuación es lineal, así que la norma no afecta a la rotación
    que representa.

    Attributes
    ----------
    orbit
        Dinámica orbital.
    body
        Cuerpo rígido. Por ahora gira libremente, sin pares externos.
    """

    orbit: OrbitDynamics
    body: RigidBody

    def inputs(self) -> MessageTypes:
        """No consume comandos."""
        return self.orbit.inputs()

    def outputs(self) -> MessageTypes:
        """Publica el estado orbital y el de actitud."""
        return self.orbit.outputs() | {AttitudeState}

    def validate(self, t0: float, end: float) -> None:
        """Comprobar que la dinámica orbital admite las fechas."""
        self.orbit.validate(t0, end)

    def derivative(self, bus: Bus, end: float) -> Derivative:
        """Devolver la derivada del estado para el siguiente intervalo."""
        orbit = self.orbit.derivative(bus, end)
        torque = np.zeros(3)

        def f(t: float, y: Array) -> Array:
            q, omega = y[6:10], y[10:]
            return np.concatenate(
                (
                    orbit(t, y[:6]),
                    quaternion_rate(q, omega),
                    self.body.angular_acceleration(omega, torque),
                )
            )

        return f

    def messages(self, t: float, y: Array) -> Iterable[Message]:
        """Convertir el estado en un `OrbitState` y un `AttitudeState`."""
        yield from self.orbit.messages(t, y[:6])
        q = y[6:10]
        yield AttitudeState(t, q / math.sqrt(q @ q), y[10:])


def _product(matrix: Matrix, x: float, y: float, z: float) -> Row:
    (a, b, c), (d, e, f), (g, h, i) = matrix
    return (
        a * x + b * y + c * z,
        d * x + e * y + f * z,
        g * x + h * y + i * z,
    )


def _rows(matrix: Array) -> Matrix:
    first, second, third = (tuple(row) for row in matrix.tolist())
    return first, second, third
