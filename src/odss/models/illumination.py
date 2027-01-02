"""Radiación del Sol y de la Tierra sobre superficies planas.

Notes
-----
Luz solar: ``P = A G (1 ua / d)² cos θ``, o cero si el Sol está detrás. Radiación de la
Tierra: factor de vista de una superficie pequeña a una esfera difusa, que vale
``(R / d)² cos θ`` si la superficie ve la Tierra completa.

Supuestos:

- las superficies son planas, pequeñas frente a su distancia a la Tierra, y no se dan
  sombra entre ellas;
- los rayos del Sol son paralelos;
- la Tierra es una esfera con el radio ecuatorial y radia de forma difusa.

References
----------
- Cunningham (1961), *Power Input to a Small Flat Plate from a Diffusely Radiating
  Sphere, with Application to Earth Satellites*, NASA TN D-710.
- Gilmore (2002), *Spacecraft Thermal Control Handbook*, capítulo 2.
"""

import math

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import AU, R_EARTH, SOLAR_IRRADIANCE

Array = NDArray[np.float64]
Normal = tuple[float, float, float]


def irradiance(to_sun: Array) -> float:
    """Calcular la irradiancia solar [W/m²] a la distancia del vector [m]."""
    return SOLAR_IRRADIANCE * AU**2 / float(to_sun @ to_sun)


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
    cosine = float(np.dot(normal, to_sun)) / math.sqrt(to_sun @ to_sun)
    return area * irradiance(to_sun) * max(0.0, cosine)


def earth_view_factor(normal: Normal, to_earth: Array) -> float:
    """Calcular el factor de vista de una superficie pequeña a la Tierra [-].

    Es la fracción de la radiación difusa de la superficie que llega a la Tierra,
    supuesta esférica. Incluye el caso en que el plano de la superficie corta a la
    Tierra y solo ve una parte.

    Parameters
    ----------
    normal
        Vector unitario hacia fuera de la superficie, en ejes del cuerpo.
    to_earth
        Vector del satélite al centro de la Tierra, en ejes del cuerpo [m].
    """
    distance = math.sqrt(to_earth @ to_earth)
    h = distance / R_EARTH
    cosine = float(np.dot(normal, to_earth)) / distance
    if cosine >= 1.0 / h:
        return cosine / h**2
    if cosine <= -1.0 / h:
        return 0.0
    sine = math.sqrt(1.0 - cosine**2)
    root = math.sqrt(h**2 - 1.0)
    visible = cosine * math.acos(-root * cosine / sine)
    visible -= root * math.sqrt(1.0 - (h * cosine) ** 2)
    return 0.5 - math.asin(root / (h * sine)) / math.pi + visible / (math.pi * h**2)


def check_surface(normal: Normal, area: float) -> None:
    """Lanzar `ValueError` si la normal no es unitaria o el área no es positiva."""
    # Escrito para que un valor no finito tampoco cumpla.
    if not abs(math.hypot(*normal) - 1.0) < 1e-9:
        raise ValueError("La normal de una superficie debe ser un vector unitario")
    if not 0.0 < area < math.inf:
        raise ValueError("El área de una superficie debe ser finita y positiva")
