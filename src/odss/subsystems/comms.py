"""Comunicaciones con estaciones terrenas.

Notes
-----
En cada intervalo aplica `odss.models.visibility` y `odss.models.link`.

Supuestos:

- solo hay enlace de bajada;
- el balance se calcula aunque la Tierra tape al satélite: quien lo usa comprueba la
  elevación.

References
----------
Las de `odss.models.visibility` y `odss.models.link`.
"""

from dataclasses import dataclass

import numpy as np

from odss.core.bus import Bus
from odss.core.messages import EarthFixedState, LinkBudget, StationView
from odss.core.scheduler import MessageTypes
from odss.models.link import Link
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


@dataclass(frozen=True, slots=True)
class Downlink:
    """Publica el balance del enlace de bajada con cada estación.

    Attributes
    ----------
    link
        Enlace.
    g_t
        Ganancia de cada estación entre su temperatura de ruido [dB/K].
    name
        Nombre del subsistema.
    """

    link: Link
    g_t: tuple[float, ...]
    name: str = "enlace de bajada"

    def inputs(self) -> MessageTypes:
        """Consume la distancia a las estaciones."""
        return {StationView}

    def outputs(self) -> MessageTypes:
        """Publica el balance de enlace."""
        return {LinkBudget}

    def validate(self, t0: float, end: float) -> None:
        """Funciona en cualquier fecha."""

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """No tiene estado interno."""

    def step(self, t: float, bus: Bus) -> None:
        """Calcular el balance actual."""
        distance, g_t = bus.latest(StationView).distance, np.array(self.g_t)
        bus.publish(
            LinkBudget(t, self.link.c_n0(distance, g_t), self.link.eb_n0(distance, g_t))
        )
