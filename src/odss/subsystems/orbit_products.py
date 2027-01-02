"""Magnitudes derivadas del estado orbital.

Notes
-----
Aplica `odss.core.frames` y `odss.core.elements` al estado de cada intervalo.

Supuestos:

- los de esos dos módulos.

References
----------
Las de `odss.core.frames` y `odss.core.elements`.
"""

from dataclasses import dataclass

import numpy as np

from odss.core.bus import Bus
from odss.core.elements import state_to_elements
from odss.core.eop import EopTable
from odss.core.frames import gcrf_to_itrf_state
from odss.core.messages import EarthFixedState, OrbitState, OsculatingElements
from odss.core.scheduler import MessageTypes


@dataclass(frozen=True, slots=True)
class OrbitProducts:
    """Publica la órbita en ECEF y sus elementos osculadores.

    Attributes
    ----------
    eop
        Datos de orientación terrestre.
    name
        Nombre del subsistema.
    """

    eop: EopTable
    name: str = "productos orbitales"

    def inputs(self) -> MessageTypes:
        """Consume el estado orbital."""
        return {OrbitState}

    def outputs(self) -> MessageTypes:
        """Publica el estado en ECEF y los elementos."""
        return {EarthFixedState, OsculatingElements}

    def validate(self, t0: float, end: float) -> None:
        """Comprobar que hay datos de orientación terrestre para las fechas."""
        self.eop.at(t0)
        self.eop.at(end)

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """No tiene estado interno."""

    def step(self, t: float, bus: Bus) -> None:
        """Convertir el estado orbital actual."""
        orbit = bus.latest(OrbitState)
        r, v = gcrf_to_itrf_state(t, self.eop.at(t), orbit.r_eci, orbit.v_eci)
        bus.publish(EarthFixedState(t, r, v))
        k = state_to_elements(orbit.r_eci, orbit.v_eci)
        bus.publish(OsculatingElements(t, k.a, k.e, k.i, k.raan, k.argp, k.nu))
