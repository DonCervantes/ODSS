"""Arrastre atmosférico."""

import math
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import OMEGA_EARTH
from odss.models.atmosphere import ExponentialAtmosphere, geodetic_altitude

Array = NDArray[np.float64]


@dataclass(frozen=True, slots=True)
class Drag:
    """Arrastre con área constante (decisión D-12).

    La atmósfera gira con la Tierra, sin viento propio.

    Attributes
    ----------
    mass
        Masa del satélite [kg].
    area
        Área frontal media [m²].
    coefficient
        Coeficiente de arrastre [-].
    atmosphere
        Modelo de densidad.
    """

    mass: float
    area: float
    coefficient: float
    atmosphere: ExponentialAtmosphere = field(default_factory=ExponentialAtmosphere)

    def __post_init__(self) -> None:
        for value in (self.mass, self.area, self.coefficient):
            if not (math.isfinite(value) and value > 0.0):
                raise ValueError(
                    "La masa, el área y el coeficiente de arrastre deben ser positivos"
                )

    def acceleration(self, r: Array, v: Array, pole: Array) -> Array:
        """Calcular la aceleración [m/s²] en un marco inercial.

        Parameters
        ----------
        r, v
            Posición [m] y velocidad [m/s] respecto al centro de la Tierra.
        pole
            Vector unitario del polo norte terrestre, en el mismo marco.

        References
        ----------
        Vallado (2013), sección 8.6.2.
        """
        x, y, z = r.tolist()
        vx, vy, vz = v.tolist()
        px, py, pz = pole.tolist()
        # Velocidad relativa al aire: v - omega x r.
        vx -= OMEGA_EARTH * (py * z - pz * y)
        vy -= OMEGA_EARTH * (pz * x - px * z)
        vz -= OMEGA_EARTH * (px * y - py * x)
        speed = math.sqrt(vx * vx + vy * vy + vz * vz)
        density = self.atmosphere.density(geodetic_altitude(r, pole))
        factor = -0.5 * density * self.coefficient * self.area / self.mass * speed
        return np.array([factor * vx, factor * vy, factor * vz])
