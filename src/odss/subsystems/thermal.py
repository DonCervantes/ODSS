"""Temperatura del satélite.

Notes
-----
En cada intervalo integra el balance de `odss.models.thermal` con el calor externo
promedio de sus extremos. El del Sol se multiplica por la fracción iluminada.

Supuestos:

- el calor externo cambia de forma casi lineal en cada intervalo, y el interno es
  constante;
- la temperatura no afecta a los demás subsistemas: no enciende calentadores ni cambia
  la eficiencia de los paneles.

References
----------
Las de `odss.models.thermal`.
"""

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from odss.core.bus import Bus
from odss.core.messages import (
    AttitudeState,
    OrbitState,
    SolarIllumination,
    ThermalState,
)
from odss.core.quaternion import quaternion_to_dcm
from odss.core.scheduler import MessageTypes
from odss.models.thermal import EarthRadiation, ThermalNetwork

Array = NDArray[np.float64]


@dataclass(frozen=True, slots=True, eq=False)
class _Sample:
    """Calor externo de cada nodo en un instante [W], con el del Sol sin sombra."""

    t: float
    solar: Array
    earth: Array


@dataclass(slots=True)
class ThermalSystem:
    """Calcula la temperatura de los nodos del satélite.

    Cada nodo recibe calor del Sol, del albedo y del infrarrojo de la Tierra, de su
    interior y de los nodos vecinos. Radia al espacio. El calor externo de cada
    intervalo es el promedio de sus extremos. El del Sol se calcula sin sombra y se
    multiplica por la fracción iluminada.

    Attributes
    ----------
    network
        Nodos y conductancias.
    initial_temperature
        Temperatura inicial de cada nodo [K].
    earth
        Radiación de la Tierra.
    name
        Nombre del subsistema.
    """

    network: ThermalNetwork
    initial_temperature: tuple[float, ...]
    earth: EarthRadiation
    name: str = "térmico"
    _temperature: Array = field(init=False, repr=False)
    _internal: Array = field(init=False, repr=False)
    _previous: _Sample | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        self._temperature = np.array(self.initial_temperature, dtype=np.float64)
        if self._temperature.shape != (len(self.network.nodes),):
            raise ValueError("Cada nodo térmico necesita una temperatura inicial")
        if not (np.isfinite(self._temperature) & (self._temperature > 0.0)).all():
            raise ValueError("La temperatura inicial debe ser finita y positiva")
        self._internal = np.array([node.internal_heat for node in self.network.nodes])

    def inputs(self) -> MessageTypes:
        """Consume la iluminación solar y los estados orbital y de actitud."""
        return {SolarIllumination, OrbitState, AttitudeState}

    def outputs(self) -> MessageTypes:
        """Publica la temperatura y los flujos de calor."""
        return {ThermalState}

    def validate(self, t0: float, end: float) -> None:
        """Funciona en cualquier fecha."""

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """Volver a la temperatura inicial."""
        self._temperature = np.array(self.initial_temperature, dtype=np.float64)
        self._previous = None

    def step(self, t: float, bus: Bus) -> None:
        """Integrar el intervalo que termina y publicar el estado actual."""
        light, nodes = bus.latest(SolarIllumination), self.network.nodes
        to_sun = light.to_sun_body
        to_body = quaternion_to_dcm(bus.latest(AttitudeState).q)
        to_earth = -to_body @ bus.latest(OrbitState).r_eci
        solar = np.array([node.absorbed(to_sun) for node in nodes])
        albedo, infrared = np.array(
            [node.earth_heat(to_sun, to_earth, self.earth) for node in nodes]
        ).T
        now, before = _Sample(t, solar, albedo + infrared), self._previous
        if before is not None:
            heat = 0.5 * light.lit_fraction * (before.solar + now.solar)
            heat = heat + 0.5 * (before.earth + now.earth) + self._internal
            self._temperature = self.network.advance(
                self._temperature, heat, t - before.t
            )
        self._previous = now
        bus.publish(
            ThermalState(
                t,
                temperature=self._temperature,
                q_solar=light.lit * solar,
                q_albedo=albedo,
                q_infrared=infrared,
                q_internal=self._internal,
                q_conducted=self.network.conducted(self._temperature),
                q_radiated=self.network.radiated(self._temperature),
            )
        )
