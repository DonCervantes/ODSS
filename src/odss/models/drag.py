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
        # Producto vectorial explícito: np.cross es lento con vectores de 3.
        x, y, z = r.tolist()
        a, b, c = pole.tolist()
        wind = OMEGA_EARTH * np.array([b * z - c * y, c * x - a * z, a * y - b * x])
        relative = v - wind
        speed = math.sqrt(relative @ relative)
        density = self.atmosphere.density(geodetic_altitude(r, pole))
        factor = -0.5 * density * self.coefficient * self.area / self.mass * speed
        acceleration: Array = factor * relative
        return acceleration
