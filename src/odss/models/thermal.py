"""Balance térmico de una red de nodos.

Notes
-----
En cada nodo,
``C dT/dt = Q_sol + Q_albedo + Q_infrarrojo + Q_interno + Σ G (T_j - T) - ε σ A T⁴``.

Supuestos:

- cada nodo tiene una sola temperatura, y sus propiedades no cambian con ella;
- las superficies son grises y no intercambian radiación entre ellas. El espacio está a
  0 K;
- el albedo y el infrarrojo de la Tierra son iguales en toda su superficie. El calor
  del albedo es proporcional al coseno del ángulo del Sol en el punto bajo el satélite.

References
----------
- Gilmore (2002), *Spacecraft Thermal Control Handbook*, capítulos 2 y 15.
- Wertz y Larson (1999), *Space Mission Analysis and Design*, sección 11.5.
"""

import math
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import EARTH_ALBEDO, EARTH_INFRARED, SIGMA_SB
from odss.core.integrators import RK4
from odss.models.illumination import (
    Normal,
    check_surface,
    earth_view_factor,
    incident_power,
    irradiance,
)

Array = NDArray[np.float64]

_RELATIVE_STEP = 0.2
"""Paso de integración, como fracción del tiempo de respuesta más corto."""
_MAX_HEATING = 0.1
"""Aumento máximo de la temperatura más alta en un paso, como fracción de ella."""


@dataclass(frozen=True, slots=True)
class ThermalSurface:
    """Superficie exterior plana, fija al cuerpo.

    Attributes
    ----------
    normal
        Vector unitario hacia fuera de la superficie, en ejes del cuerpo.
    area
        Área [m²].
    absorptivity
        Fracción de la luz solar que se convierte en calor [-]. En una celda solar
        no incluye la que se convierte en electricidad.
    emissivity
        Emisividad infrarroja [-].
    """

    normal: Normal
    area: float
    absorptivity: float
    emissivity: float

    def __post_init__(self) -> None:
        check_surface(self.normal, self.area)
        if not 0.0 <= self.absorptivity <= 1.0:
            raise ValueError("La absortividad debe estar entre 0 y 1")
        if not 0.0 < self.emissivity <= 1.0:
            raise ValueError("La emisividad debe ser mayor que 0 y hasta 1")


@dataclass(frozen=True, slots=True)
class EarthRadiation:
    """Radiación que llega de la Tierra, igual en toda su superficie.

    Attributes
    ----------
    albedo
        Fracción de la luz solar que refleja [-].
    infrared
        Radiación infrarroja que emite [W/m²].
    """

    albedo: float = EARTH_ALBEDO
    infrared: float = EARTH_INFRARED

    def __post_init__(self) -> None:
        if not 0.0 <= self.albedo <= 1.0:
            raise ValueError("El albedo debe estar entre 0 y 1")
        if not 0.0 <= self.infrared < math.inf:
            raise ValueError(
                "La radiación infrarroja de la Tierra debe ser finita y no negativa"
            )


@dataclass(frozen=True, slots=True)
class ThermalNode:
    """Masa con una sola temperatura.

    Attributes
    ----------
    heat_capacity
        Capacidad térmica [J/K].
    surfaces
        Superficies exteriores, que absorben y radian. Un nodo interno no tiene.
    internal_heat
        Potencia disipada en el interior [W].
    """

    heat_capacity: float
    surfaces: tuple[ThermalSurface, ...]
    internal_heat: float

    def __post_init__(self) -> None:
        if not 0.0 < self.heat_capacity < math.inf:
            raise ValueError("La capacidad térmica debe ser finita y positiva")
        if not 0.0 <= self.internal_heat < math.inf:
            raise ValueError("El calor interno debe ser finito y no negativo")

    def absorbed(self, to_sun: Array) -> float:
        """Calcular el calor solar absorbido sin sombra [W].

        ``to_sun`` es el vector del satélite al Sol, en ejes del cuerpo [m].
        """
        return sum(
            surface.absorptivity * incident_power(surface.normal, surface.area, to_sun)
            for surface in self.surfaces
        )

    def earth_heat(
        self, to_sun: Array, to_earth: Array, earth: EarthRadiation
    ) -> tuple[float, float]:
        """Calcular el calor absorbido por albedo y por infrarrojo terrestre [W].

        El albedo es proporcional al coseno del ángulo del Sol sobre el punto que
        está debajo del satélite, y nulo cuando allí es de noche.

        Parameters
        ----------
        to_sun, to_earth
            Vectores del satélite al Sol y al centro de la Tierra, en ejes del
            cuerpo [m].
        earth
            Radiación de la Tierra.
        """
        distances = math.sqrt((to_sun @ to_sun) * (to_earth @ to_earth))
        daylight = max(0.0, -float(to_sun @ to_earth) / distances)
        reflected = earth.albedo * irradiance(to_sun) * daylight
        albedo = infrared = 0.0
        for surface in self.surfaces:
            seen = surface.area * earth_view_factor(surface.normal, to_earth)
            albedo += surface.absorptivity * reflected * seen
            infrared += surface.emissivity * earth.infrared * seen
        return albedo, infrared


@dataclass(frozen=True, slots=True)
class Conductance:
    """Unión térmica entre dos nodos.

    Attributes
    ----------
    first, second
        Posición de cada nodo en la red.
    value
        Calor que pasa por cada kelvin de diferencia [W/K].
    """

    first: int
    second: int
    value: float

    def __post_init__(self) -> None:
        if self.first == self.second:
            raise ValueError("Una conductancia debe unir dos nodos distintos")
        if not 0.0 < self.value < math.inf:
            raise ValueError("La conductancia debe ser finita y positiva")


@dataclass(frozen=True, slots=True, eq=False)
class ThermalNetwork:
    """Nodos térmicos unidos por conductancias.

    Attributes
    ----------
    nodes
        Nodos.
    conductances
        Uniones entre ellos. Si varias unen los mismos nodos, se suman.
    """

    nodes: tuple[ThermalNode, ...]
    conductances: tuple[Conductance, ...] = ()
    _capacity: Array = field(init=False, repr=False)
    _emission: Array = field(init=False, repr=False)
    _exchange: Array = field(init=False, repr=False)

    def __post_init__(self) -> None:
        count = len(self.nodes)
        exchange = np.zeros((count, count))
        for link in self.conductances:
            i, j = link.first, link.second
            if not (0 <= i < count and 0 <= j < count):
                raise ValueError(f"No existe el nodo térmico {max(i, j)}")
            exchange[[i, j], [j, i]] += link.value
            exchange[[i, j], [i, j]] -= link.value
        cooled = {i for i, node in enumerate(self.nodes) if node.surfaces}
        for _ in self.nodes:
            cooled |= {j for i in cooled for j in range(count) if exchange[i, j] > 0.0}
        if len(cooled) < count:
            isolated = min(set(range(count)) - cooled)
            raise ValueError(
                f"El nodo térmico {isolated + 1} no puede perder calor: no tiene "
                "superficies ni está unido a un nodo que las tenga"
            )
        emission = [
            SIGMA_SB * sum(s.emissivity * s.area for s in node.surfaces)
            for node in self.nodes
        ]
        capacity = [node.heat_capacity for node in self.nodes]
        object.__setattr__(self, "_capacity", np.array(capacity))
        object.__setattr__(self, "_emission", np.array(emission))
        object.__setattr__(self, "_exchange", exchange)

    def radiated(self, temperature: Array) -> Array:
        """Calcular el calor que cada nodo radia al espacio [W]."""
        heat: Array = self._emission * temperature**4
        return heat

    def conducted(self, temperature: Array) -> Array:
        """Calcular el calor que cada nodo recibe de los demás [W]."""
        heat: Array = self._exchange @ temperature
        return heat

    def advance(self, temperature: Array, heat: Array, duration: float) -> Array:
        """Calcular las temperaturas después de un intervalo con calor constante [K].

        Parameters
        ----------
        temperature
            Temperatura inicial de cada nodo [K].
        heat
            Calor externo e interno que recibe cada nodo [W].
        duration
            Duración del intervalo [s].

        Notes
        -----
        El paso de RK4 es una fracción del tiempo de respuesta más corto, así que
        siempre es estable. Un nodo con muy poca capacidad térmica exige muchos pasos.
        """

        def rate(_: float, y: Array) -> Array:
            change: Array = heat + self.conducted(y) - self.radiated(y)
            return change / self._capacity

        # Ningún nodo puede calentarse más rápido que con todo su calor retenido.
        heating = float(np.max(heat / self._capacity))
        links = -2.0 * np.diag(self._exchange)
        remaining = duration
        while remaining > 0.0:
            hottest = float(np.max(temperature))
            limit = (1.0 + _MAX_HEATING) * hottest
            response = (4.0 * self._emission * limit**3 + links) / self._capacity
            step = min(remaining, _RELATIVE_STEP / float(np.max(response)))
            if heating > 0.0:
                step = min(step, _MAX_HEATING * hottest / heating)
            temperature = RK4(step).integrate(rate, 0.0, temperature, [step])[0]
            remaining -= step
        return temperature
