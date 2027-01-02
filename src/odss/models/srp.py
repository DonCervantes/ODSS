"""Presión de radiación solar y sombra de la Tierra.

Notes
-----
``a = f P (1 ua / d)² C_R (A / m) u``, con ``u`` del Sol al satélite y la fracción
iluminada ``f`` del intervalo.

Supuestos:

- el área, la masa y el coeficiente son constantes (decisión D-12), y la fuerza apunta
  en dirección contraria al Sol;
- la sombra es un cilindro con el radio ecuatorial: no tiene penumbra ni considera el
  achatamiento de la Tierra;
- se omite la luz que refleja y emite la Tierra.

References
----------
Montenbruck y Gill (2000), *Satellite Orbits*, capítulo 3.
"""

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import AU, P_SUN, R_EARTH
from odss.core.elements import propagate_kepler

Array = NDArray[np.float64]

_SHADOW_SAMPLING = 60.0
"""Separación máxima entre comprobaciones de sombra [s]."""
_SHADOW_TOLERANCE = 1e-3
"""Precisión del instante de cruce de la sombra [s]."""


def in_cylindrical_shadow(r: Array, sun: Array) -> bool:
    """Indicar si una posición está en la sombra cilíndrica de la Tierra.

    La sombra es un cilindro con el radio ecuatorial, sin penumbra.

    Parameters
    ----------
    r, sun
        Posiciones geocéntricas del satélite y del Sol, en el mismo marco [m].
    """
    along = float(r @ sun) / math.sqrt(sun @ sun)
    return along < 0.0 and float(r @ r) - along * along < R_EARTH * R_EARTH


def sunlit_fraction(r: Array, v: Array, sun: Array, duration: float) -> float:
    """Calcular la fracción iluminada del siguiente intervalo [-].

    La órbita se predice con movimiento kepleriano. En 60 s, J2 la aparta unos
    20 m de esa predicción, es decir, unos milisegundos en el cruce de la sombra.
    Los tramos de luz o sombra de menos de un minuto pueden pasar inadvertidos.

    Parameters
    ----------
    r, v
        Estado geocéntrico al inicio del intervalo [m, m/s].
    sun
        Posición geocéntrica del Sol [m], fija durante el intervalo.
    duration
        Duración del intervalo [s].
    """
    count = math.ceil(duration / _SHADOW_SAMPLING)
    step = duration / count
    lit = 0.0
    before = in_cylindrical_shadow(r, sun)
    for k in range(count):
        low, high = k * step, (k + 1) * step
        start, end = low, high
        after = in_cylindrical_shadow(propagate_kepler(r, v, end), sun)
        if before != after:
            while high - low > _SHADOW_TOLERANCE:
                middle = 0.5 * (low + high)
                if in_cylindrical_shadow(propagate_kepler(r, v, middle), sun) == before:
                    low = middle
                else:
                    high = middle
            lit += end - high if before else high - start
        elif not before:
            lit += step
        before = after
    return lit / duration


@dataclass(frozen=True, slots=True)
class SolarPressure:
    """Presión de radiación solar con área constante (decisión D-12).

    Attributes
    ----------
    mass
        Masa del satélite [kg].
    area
        Área media expuesta al Sol [m²].
    coefficient
        Coeficiente de presión de radiación [-]: 1 si absorbe toda la luz y 2 si
        la refleja de vuelta.
    """

    mass: float
    area: float
    coefficient: float

    def __post_init__(self) -> None:
        for value in (self.mass, self.area, self.coefficient):
            if not (math.isfinite(value) and value > 0.0):
                raise ValueError(
                    "La masa, el área y el coeficiente de radiación deben ser positivos"
                )

    def acceleration(self, r: Array, sun: Array) -> Array:
        """Calcular la aceleración [m/s²] a plena luz.

        Parameters
        ----------
        r, sun
            Posiciones geocéntricas del satélite y del Sol, en el mismo marco [m].

        References
        ----------
        Montenbruck y Gill (2000), sección 3.4.
        """
        away = r - sun
        distance = math.sqrt(away @ away)
        pressure = P_SUN * (AU / distance) ** 2
        factor = pressure * self.coefficient * self.area / self.mass / distance
        acceleration: Array = factor * away
        return acceleration
