"""Comunicaciones con estaciones terrenas."""

from dataclasses import dataclass

import numpy as np

from odss.core.bus import Bus
from odss.core.messages import EarthFixedState, StationView
from odss.core.scheduler import MessageTypes
from odss.models.visibility import GroundStation


@dataclass(frozen=True, slots=True)
class GroundStations:
    """Publica la elevación y la distancia del satélite desde cada estación.

    Attributes
    ----------
    stations
        Estaciones terrenas.
    name
        Nombre del subsistema.
    """

    stations: tuple[GroundStation, ...]
    name: str = "estaciones terrenas"

    def inputs(self) -> MessageTypes:
        """Consume la órbita en ECEF."""
        return {EarthFixedState}

    def outputs(self) -> MessageTypes:
        """Publica la geometría desde cada estación."""
        return {StationView}

    def validate(self, t0: float, end: float) -> None:
        """Funciona en cualquier fecha."""

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """No tiene estado interno."""

    def step(self, t: float, bus: Bus) -> None:
        """Calcular la geometría actual."""
        r = bus.latest(EarthFixedState).r_ecef
        views = np.array([station.look(r) for station in self.stations])
        bus.publish(StationView(t, elevation=views[:, 0], distance=views[:, 1]))
