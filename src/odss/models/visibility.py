"""Visibilidad del satélite desde estaciones terrenas.

Notes
-----
La elevación ``E`` cumple ``sen E = u · n``, donde ``u`` apunta de la estación al
satélite y ``n`` es la vertical del elipsoide WGS84.

Supuestos:

- la señal viaja en línea recta y al instante: se omiten la refracción y el tiempo que
  tarda la luz;
- no hay montañas ni edificios: la elevación mínima es igual en todas las direcciones.

References
----------
- Vallado (2013), *Fundamentals of Astrodynamics and Applications*, capítulo 4.
- Wertz y Larson (1999), *Space Mission Analysis and Design*, sección 5.3.
"""

import math
from collections.abc import Callable
from dataclasses import dataclass, field

import erfa
import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

from odss.core.constants import FLATTENING, R_EARTH

Array = NDArray[np.float64]

MAX_SPACING = 120.0
"""Tiempo máximo entre muestras al buscar pases [s].

Los extremos de los 49 pases de referencia cambian entonces menos de 0.01 s. El error
crece rápido con la separación: con 300 s llega a 0.5 s en un pase rasante.
"""


@dataclass(frozen=True, slots=True, eq=False)
class GroundStation:
    """Estación terrena.

    Attributes
    ----------
    name
        Nombre.
    latitude, longitude
        Coordenadas geodésicas WGS84 [rad].
    height
        Altura sobre el elipsoide [m].
    min_elevation
        Elevación mínima para comunicarse [rad].
    """

    name: str
    latitude: float
    longitude: float
    height: float
    min_elevation: float
    position: Array = field(init=False, repr=False)
    """Posición en ECEF [m]."""
    up: Array = field(init=False, repr=False)
    """Vector unitario vertical en ECEF, perpendicular al elipsoide."""

    def __post_init__(self) -> None:
        if not abs(self.latitude) <= math.pi / 2:
            raise ValueError("La latitud debe estar entre -90 y 90 grados")
        if not math.isfinite(self.longitude) or not math.isfinite(self.height):
            raise ValueError("La longitud y la altura deben ser finitas")
        if not 0.0 <= self.min_elevation < math.pi / 2:
            raise ValueError("La elevación mínima debe estar entre 0 y 90 grados")
        position = erfa.gd2gce(
            R_EARTH, FLATTENING, self.longitude, self.latitude, self.height
        )
        horizontal = math.cos(self.latitude)
        up = np.array(
            [
                horizontal * math.cos(self.longitude),
                horizontal * math.sin(self.longitude),
                math.sin(self.latitude),
            ]
        )
        for name, value in (("position", np.array(position)), ("up", up)):
            value.setflags(write=False)
            object.__setattr__(self, name, value)

    @classmethod
    def from_degrees(
        cls,
        name: str,
        latitude: float,
        longitude: float,
        height: float,
        min_elevation: float,
    ) -> "GroundStation":
        """Crear una estación con los ángulos en grados y la altura en metros."""
        angles = [math.radians(x) for x in (latitude, longitude, min_elevation)]
        return cls(name, angles[0], angles[1], height, angles[2])

    def look(self, r_ecef: Array) -> tuple[Array, Array]:
        """Calcular la elevación [rad] y la distancia [m] del satélite.

        La elevación es geométrica: no incluye la refracción de la atmósfera.

        Parameters
        ----------
        r_ecef
            Una posición en ECEF, o una por fila [m].
        """
        line = r_ecef - self.position
        vertical = line @ self.up
        horizontal = np.linalg.norm(
            line - np.multiply.outer(vertical, self.up), axis=-1
        )
        return np.arctan2(vertical, horizontal), np.linalg.norm(line, axis=-1)


@dataclass(frozen=True, slots=True)
class Pass:
    """Periodo en que el satélite supera la elevación mínima de una estación.

    Attributes
    ----------
    start, end
        Inicio y fin [s].
    culmination
        Instante de elevación máxima [s].
    max_elevation
        Elevación máxima [rad].
    distance
        Distancia en ese instante [m].
    start_distance, end_distance
        Distancia al inicio y al fin [m].
    complete
        Indica si el pase empieza y termina dentro de los datos.
    """

    start: float
    end: float
    culmination: float
    max_elevation: float
    distance: float
    start_distance: float
    end_distance: float
    complete: bool


def find_passes(
    t: Array, r_ecef: Array, v_ecef: Array, station: GroundStation
) -> list[Pass]:
    """Buscar los pases del satélite sobre una estación.

    Entre dos muestras, la órbita se interpola con un polinomio cúbico que respeta
    la posición y la velocidad de ambas. También encuentra los pases que caen por
    completo entre dos muestras.

    Parameters
    ----------
    t
        Tiempo de cada muestra [s]. Los pases usan el mismo origen.
    r_ecef, v_ecef
        Posición [m] y velocidad relativa a la Tierra [m/s], una por fila.
    station
        Estación terrena.

    Raises
    ------
    ValueError
        Si hay menos de dos muestras o están demasiado separadas.
    """
    if len(t) < 2 or np.max(np.diff(t)) > MAX_SPACING:
        raise ValueError(
            f"Para buscar pases hacen falta al menos dos muestras, separadas "
            f"{MAX_SPACING:.0f} s como máximo"
        )
    # Con el origen en la primera muestra no se pierde precisión.
    origin = float(t[0])
    time = t - origin
    orbit = CubicHermiteSpline(time, r_ecef, v_ecef)
    velocity = orbit.derivative()

    def margin(at: float | Array) -> Array:
        return station.look(orbit(at))[0] - station.min_elevation

    def climb(at: float | Array) -> Array:
        """Calcular un valor con el mismo signo que el cambio de elevación."""
        line, speed = orbit(at) - station.position, velocity(at)
        square, closing = np.sum(line * line, axis=-1), np.sum(line * speed, axis=-1)
        rate: Array = (speed @ station.up) * square - (line @ station.up) * closing
        return rate

    # Entre dos instantes consecutivos de esta lista, la elevación solo sube o baja.
    turns = _roots(climb, time)
    knots = np.union1d(time, turns)
    crossings = _roots(margin, knots)
    limits = np.concatenate(([time[0]], crossings, [time[-1]]))
    passes = []
    for start, end in zip(limits[:-1], limits[1:], strict=True):
        if end <= start or margin(0.5 * (start + end)) <= 0.0:
            continue
        inside = knots[(knots > start) & (knots < end)]
        candidates = np.concatenate(([start], inside, [end]))
        elevation, distance = station.look(orbit(candidates))
        best = int(np.argmax(elevation))
        passes.append(
            Pass(
                start=origin + float(start),
                end=origin + float(end),
                culmination=origin + float(candidates[best]),
                max_elevation=float(elevation[best]),
                distance=float(distance[best]),
                start_distance=float(distance[0]),
                end_distance=float(distance[-1]),
                complete=bool(start > time[0] and end < time[-1]),
            )
        )
    return passes


def _roots(function: Callable[[float | Array], Array], at: Array) -> Array:
    """Buscar un cambio de signo entre cada par de instantes consecutivos."""
    positive = function(at) > 0.0
    changes = np.flatnonzero(positive[1:] != positive[:-1]).tolist()
    roots = [brentq(function, at[k], at[k + 1], xtol=1e-6) for k in changes]
    return np.array(roots, dtype=np.float64)
