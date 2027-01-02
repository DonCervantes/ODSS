"""Atmósfera exponencial por capas.

Notes
-----
En cada capa, ``ρ = ρ0 exp(-(h - h0) / H)``, con la altitud ``h`` sobre el elipsoide
WGS84.

Supuestos:

- la densidad solo depende de la altitud, y no de la actividad solar, la hora ni la
  estación;
- la altura de escala ``H`` es constante en cada capa.

References
----------
- Vallado (2013), *Fundamentals of Astrodynamics and Applications*, tabla 8-4: valores
  de las capas.
- Bowring (1976), *Transformation from Spatial to Geographical Coordinates*, Survey
  Review 23(181), 323-327: altitud geodésica.
"""

import math
from bisect import bisect_right
from collections.abc import Callable
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import FLATTENING, R_EARTH

Array = NDArray[np.float64]

_E2 = FLATTENING * (2.0 - FLATTENING)
_POLAR_RADIUS = R_EARTH * (1.0 - FLATTENING)


class Layer(NamedTuple):
    """Capa con densidad exponencial.

    Attributes
    ----------
    base
        Altitud de referencia [m].
    density
        Densidad en la altitud de referencia [kg/m³].
    scale
        Altura de escala [m].
    """

    base: float
    density: float
    scale: float


VALLADO_LAYERS = tuple(
    Layer(base * 1e3, density, scale * 1e3)
    for base, density, scale in (
        (0, 1.225, 7.249),
        (25, 3.899e-2, 6.349),
        (30, 1.774e-2, 6.682),
        (40, 3.972e-3, 7.554),
        (50, 1.057e-3, 8.382),
        (60, 3.206e-4, 7.714),
        (70, 8.770e-5, 6.549),
        (80, 1.905e-5, 5.799),
        (90, 3.396e-6, 5.382),
        (100, 5.297e-7, 5.877),
        (110, 9.661e-8, 7.263),
        (120, 2.438e-8, 9.473),
        (130, 8.484e-9, 12.636),
        (140, 3.845e-9, 16.149),
        (150, 2.070e-9, 22.523),
        (180, 5.464e-10, 29.740),
        (200, 2.789e-10, 37.105),
        (250, 7.248e-11, 45.546),
        (300, 2.418e-11, 53.628),
        (350, 9.518e-12, 53.298),
        (400, 3.725e-12, 58.515),
        (450, 1.585e-12, 60.828),
        (500, 6.967e-13, 63.822),
        (600, 1.454e-13, 71.835),
        (700, 3.614e-14, 88.667),
        (800, 1.170e-14, 124.64),
        (900, 5.245e-15, 181.05),
        (1000, 3.019e-15, 268.00),
    )
)
"""Vallado (2013), tabla 8-4: actividad solar moderada."""


@dataclass(frozen=True, slots=True)
class ExponentialAtmosphere:
    """Densidad que solo depende de la altitud.

    No representa la actividad solar, el ciclo día y noche ni las estaciones, que
    pueden cambiar la densidad varias veces a estas altitudes (riesgo R-05).

    Attributes
    ----------
    layers
        Capas en orden de altitud. Por debajo de la primera y por encima de la
        última se extrapola con esas mismas capas.
    """

    layers: tuple[Layer, ...] = VALLADO_LAYERS

    def __post_init__(self) -> None:
        if not self.layers:
            raise ValueError("La atmósfera necesita al menos una capa")
        if not all(map(math.isfinite, (v for layer in self.layers for v in layer))):
            raise ValueError("Los valores de la atmósfera deben ser finitos")
        if any(layer.density <= 0 or layer.scale <= 0 for layer in self.layers):
            raise ValueError("La densidad y la altura de escala deben ser positivas")
        bases = [layer.base for layer in self.layers]
        if any(b <= a for a, b in zip(bases, bases[1:], strict=False)):
            raise ValueError("Las capas deben estar en orden de altitud")

    def density(self, altitude: float) -> float:
        """Calcular la densidad [kg/m³] a una altitud geodésica [m].

        Bajo la superficie devuelve la densidad de la superficie.
        """
        altitude = max(altitude, 0.0)
        index = bisect_right(self.layers, altitude, key=lambda layer: layer.base)
        layer = self.layers[max(index - 1, 0)]
        return layer.density * math.exp((layer.base - altitude) / layer.scale)

    def field(self, t0: float, rotation: Array) -> Callable[[Array, float], float]:
        """Devolver la densidad [kg/m³] según la posición en GCRF [m] y el tiempo.

        Tiene la forma que usa `Drag`. Esta atmósfera no cambia con el tiempo.
        ``rotation`` es la matriz de GCRF a ITRF.
        """
        pole = rotation[2]

        def density(r: Array, elapsed: float) -> float:
            return self.density(geodetic_altitude(r, pole))

        return density


def geodetic_altitude(r: Array, pole: Array) -> float:
    """Calcular la altitud sobre el elipsoide WGS84 [m].

    Parameters
    ----------
    r
        Posición respecto al centro de la Tierra [m].
    pole
        Vector unitario del polo norte terrestre, en el mismo marco.
    """
    z = float(r @ pole)
    return geodetic_coordinates(math.sqrt(max(float(r @ r) - z * z, 0.0)), z)[1]


def geodetic_coordinates(p: float, z: float) -> tuple[float, float]:
    """Calcular la latitud [rad] y la altitud [m] sobre el elipsoide WGS84.

    Parameters
    ----------
    p, z
        Distancia al eje de la Tierra y al plano del ecuador [m].

    References
    ----------
    Bowring (1976). Su error es menor a 1 mm en órbita baja.
    """
    reduced = math.atan2(z * R_EARTH, p * _POLAR_RADIUS)
    latitude = math.atan2(
        z + _E2 / (1.0 - _E2) * _POLAR_RADIUS * math.sin(reduced) ** 3,
        p - _E2 * R_EARTH * math.cos(reduced) ** 3,
    )
    sin, cos = math.sin(latitude), math.cos(latitude)
    altitude = p * cos + z * sin - R_EARTH * math.sqrt(1.0 - _E2 * sin * sin)
    return latitude, altitude
