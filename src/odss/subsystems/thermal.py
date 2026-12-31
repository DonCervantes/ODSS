"""Temperatura del satélite."""

import math
from dataclasses import dataclass, field

import numpy as np

from odss.core.bus import Bus
from odss.core.messages import (
    AttitudeState,
    OrbitState,
    SolarIllumination,
    ThermalState,
)
from odss.core.quaternion import quaternion_to_dcm
from odss.core.scheduler import MessageTypes
from odss.models.thermal import EarthRadiation, ThermalNode


@dataclass(frozen=True, slots=True)
class _Sample:
    """Calor externo en un instante [W], con el del Sol sin sombra."""

    t: float
    solar: float
    earth: float


@dataclass(slots=True)
class ThermalSystem:
    """Calcula la temperatura de un nodo.

    Recibe calor del Sol, del albedo y del infrarrojo de la Tierra, y del interior.
    Radia al espacio. El calor de cada intervalo es el promedio de sus extremos. El
    del Sol se calcula sin sombra y se multiplica por la fracción iluminada.

    Attributes
    ----------
    node
        Nodo térmico.
    initial_temperature
        Temperatura inicial [K].
    earth
        Radiación de la Tierra.
    name
        Nombre del subsistema.
    """

    node: ThermalNode
    initial_temperature: float
    earth: EarthRadiation
    name: str = "térmico"
    _temperature: float = field(default=0.0, init=False, repr=False)
    _previous: _Sample | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        if not 0.0 < self.initial_temperature < math.inf:
            raise ValueError("La temperatura inicial debe ser finita y positiva")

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
        self._temperature = self.initial_temperature
        self._previous = None

    def step(self, t: float, bus: Bus) -> None:
        """Integrar el intervalo que termina y publicar el estado actual."""
        node, light = self.node, bus.latest(SolarIllumination)
        to_body = quaternion_to_dcm(bus.latest(AttitudeState).q)
        to_earth = -to_body @ bus.latest(OrbitState).r_eci
        solar = node.absorbed(light.to_sun_body)
        albedo, infrared = node.earth_heat(light.to_sun_body, to_earth, self.earth)
        now, before = _Sample(t, solar, albedo + infrared), self._previous
        if before is not None:
            heat = 0.5 * light.lit_fraction * (before.solar + now.solar)
            heat += 0.5 * (before.earth + now.earth) + node.internal_heat
            self._temperature = node.advance(self._temperature, heat, t - before.t)
        self._previous = now
        bus.publish(
            ThermalState(
                t,
                temperature=self._temperature,
                q_solar=light.lit * solar,
                q_albedo=albedo,
                q_infrared=infrared,
                q_internal=node.internal_heat,
                q_radiated=node.radiated(self._temperature),
            )
        )
