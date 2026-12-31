"""Balance térmico de un nodo."""

import math
from dataclasses import dataclass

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

_RELATIVE_STEP = 0.1
"""Paso de integración, como fracción del tiempo de respuesta del nodo."""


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
        Superficies que absorben luz y radian al espacio.
    internal_heat
        Potencia disipada en el interior [W].
    """

    heat_capacity: float
    surfaces: tuple[ThermalSurface, ...]
    internal_heat: float

    def __post_init__(self) -> None:
        if not 0.0 < self.heat_capacity < math.inf:
            raise ValueError("La capacidad térmica debe ser finita y positiva")
        if not self.surfaces:
            raise ValueError("El nodo térmico necesita al menos una superficie")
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

    def radiated(self, temperature: float) -> float:
        """Calcular el calor radiado al espacio [W]."""
        return self._emission * temperature**4

    def equilibrium(self, heat: float) -> float:
        """Calcular la temperatura que radia todo el calor recibido [K]."""
        return float((heat / self._emission) ** 0.25)

    def advance(self, temperature: float, heat: float, duration: float) -> float:
        """Calcular la temperatura después de un intervalo con calor constante [K].

        El paso de integración se ajusta al tiempo de respuesta del nodo a la
        temperatura más alta que puede alcanzar, así que siempre es estable. Un nodo
        con muy poca capacidad térmica exige muchos pasos.
        """
        hottest = max(temperature, self.equilibrium(heat))
        response = self.heat_capacity / (4.0 * self._emission * hottest**3)

        def rate(_: float, y: Array) -> Array:
            change: Array = (heat - self._emission * y**4) / self.heat_capacity
            return change

        solver = RK4(_RELATIVE_STEP * response)
        return float(solver.integrate(rate, 0.0, [temperature], [duration])[0, 0])

    @property
    def _emission(self) -> float:
        """Calor radiado entre la cuarta potencia de la temperatura [W/K⁴]."""
        return SIGMA_SB * sum(s.emissivity * s.area for s in self.surfaces)
