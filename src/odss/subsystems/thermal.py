"""Temperatura del satélite."""

import math
from dataclasses import dataclass, field

import numpy as np

from odss.core.bus import Bus
from odss.core.messages import SolarIllumination, ThermalState
from odss.core.scheduler import MessageTypes
from odss.models.thermal import ThermalNode


@dataclass(slots=True)
class ThermalSystem:
    """Calcula la temperatura de un nodo con luz solar, calor interno y radiación.

    El calor solar de cada intervalo es el promedio del absorbido sin sombra en sus
    extremos, por la fracción iluminada.

    Attributes
    ----------
    node
        Nodo térmico.
    initial_temperature
        Temperatura inicial [K].
    name
        Nombre del subsistema.
    """

    node: ThermalNode
    initial_temperature: float
    name: str = "térmico"
    _temperature: float = field(default=0.0, init=False, repr=False)
    _previous: tuple[float, float] | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        if not 0.0 < self.initial_temperature < math.inf:
            raise ValueError("La temperatura inicial debe ser finita y positiva")

    def inputs(self) -> MessageTypes:
        """Consume la iluminación solar."""
        return {SolarIllumination}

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
        absorbed = node.absorbed(light.to_sun_body)
        if self._previous is not None:
            before, previous = self._previous
            solar = 0.5 * light.lit_fraction * (previous + absorbed)
            heat = solar + node.internal_heat
            self._temperature = node.advance(self._temperature, heat, t - before)
        self._previous = (t, absorbed)
        bus.publish(
            ThermalState(
                t,
                temperature=self._temperature,
                q_solar=light.lit * absorbed,
                q_internal=node.internal_heat,
                q_radiated=node.radiated(self._temperature),
            )
        )
