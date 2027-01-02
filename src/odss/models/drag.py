"""Arrastre atmosférico.

Notes
-----
``a = -½ ρ (C_D A / m) |v_r| v_r``, con la velocidad respecto al aire
``v_r = v - ω × r``.

Supuestos:

- el área, la masa y el coeficiente son constantes (decisión D-12): no dependen de la
  actitud;
- la atmósfera gira con la Tierra, sin viento propio;
- no hay sustentación.

References
----------
Montenbruck y Gill (2000), *Satellite Orbits*, capítulo 3.
"""

import math
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import OMEGA_EARTH
from odss.models.atmosphere import ExponentialAtmosphere
from odss.models.nrlmsise import Nrlmsise00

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
    atmosphere: ExponentialAtmosphere | Nrlmsise00 = field(
        default_factory=ExponentialAtmosphere
    )

    def __post_init__(self) -> None:
        for value in (self.mass, self.area, self.coefficient):
            if not (math.isfinite(value) and value > 0.0):
                raise ValueError(
                    "La masa, el área y el coeficiente de arrastre deben ser positivos"
                )

    def field(
        self, t0: float, rotation: Array
    ) -> Callable[[Array, Array, float], Array]:
        """Devolver la aceleración para tiempos cercanos a ``t0``.

        Es una función de la posición [m] y la velocidad [m/s] en GCRF, y del tiempo
        desde ``t0`` [s]. ``rotation`` es la matriz de GCRF a ITRF en ``t0``.
        """
        density, pole = self.atmosphere.field(t0, rotation), rotation[2]

        def acceleration(r: Array, v: Array, elapsed: float) -> Array:
            return self.acceleration(r, v, pole, density(r, elapsed))

        return acceleration

    def acceleration(self, r: Array, v: Array, pole: Array, density: float) -> Array:
        """Calcular la aceleración [m/s²] en un marco inercial.

        Parameters
        ----------
        r, v
            Posición [m] y velocidad [m/s] respecto al centro de la Tierra.
        pole
            Vector unitario del polo norte terrestre, en el mismo marco.
        density
            Densidad del aire [kg/m³].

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
        factor = -0.5 * density * self.coefficient * self.area / self.mass * speed
        return np.array([factor * vx, factor * vy, factor * vz])
