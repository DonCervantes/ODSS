"""Luz solar sobre superficies planas."""

import math

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import AU, SOLAR_IRRADIANCE

Array = NDArray[np.float64]
Normal = tuple[float, float, float]


def incident_power(normal: Normal, area: float, to_sun: Array) -> float:
    """Calcular la luz que llega a una superficie sin sombra [W].

    Parameters
    ----------
    normal
        Vector unitario hacia fuera de la superficie, en ejes del cuerpo.
    area
        Área [m²].
    to_sun
        Vector del satélite al Sol, en ejes del cuerpo [m]. La irradiancia
        disminuye con el cuadrado de su magnitud.
    """
    distance = math.sqrt(to_sun @ to_sun)
    irradiance = SOLAR_IRRADIANCE * (AU / distance) ** 2
    cosine = float(np.dot(normal, to_sun)) / distance
    return area * irradiance * max(0.0, cosine)


def check_surface(normal: Normal, area: float) -> None:
    """Lanzar `ValueError` si la normal no es unitaria o el área no es positiva."""
    # Escrito para que un valor no finito tampoco cumpla.
    if not abs(math.hypot(*normal) - 1.0) < 1e-9:
        raise ValueError("La normal de una superficie debe ser un vector unitario")
    if not 0.0 < area < math.inf:
        raise ValueError("El área de una superficie debe ser finita y positiva")
