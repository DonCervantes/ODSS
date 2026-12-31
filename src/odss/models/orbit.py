"""Dinámica orbital como componente del planificador."""

import math
from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np

from odss.core.bus import Bus
from odss.core.constants import R_EARTH
from odss.core.eop import EopTable, bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.integrators import Array, Derivative
from odss.core.messages import Message, OrbitState
from odss.core.scheduler import MessageTypes
from odss.models.drag import Drag
from odss.models.gravity import central_gravity, j2_gravity

REENTRY_ALTITUDE = 80e3
"""Altitud sobre el radio ecuatorial en la que se detiene la simulación [m]."""


class ReentryError(RuntimeError):
    """El satélite reentró en la atmósfera."""


@dataclass(frozen=True, slots=True)
class OrbitDynamics:
    """Movimiento orbital en GCRF, con estado ``[r, v]`` en m y m/s.

    Attributes
    ----------
    j2
        Activa la perturbación J2.
    drag
        Arrastre atmosférico, o ``None`` para omitirlo.
    eop
        Orientación terrestre, de la que sale la dirección del polo. El polo se
        calcula al inicio de cada intervalo y se mantiene fijo en él: en 10 min
        se mueve menos de 1e-7 rad.
    """

    j2: bool = True
    drag: Drag | None = None
    eop: EopTable = field(default_factory=bundled_eop)

    def inputs(self) -> MessageTypes:
        """No consume comandos."""
        return set()

    def outputs(self) -> MessageTypes:
        """Publica el estado orbital."""
        return {OrbitState}

    def validate(self, t0: float, end: float) -> None:
        """Comprobar que hay datos de orientación terrestre para las fechas."""
        if self._needs_pole:
            self.eop.at(t0)
            self.eop.at(end)

    def derivative(self, bus: Bus) -> Derivative:
        """Devolver la derivada del estado para el siguiente intervalo."""
        if not self._needs_pole:
            return lambda t, y: np.concatenate((y[3:], central_gravity(y[:3])))
        t0 = bus.latest(OrbitState).t
        pole = gcrf_to_itrf_matrix(t0, self.eop.at(t0))[2]

        def f(t: float, y: Array) -> Array:
            r, v = y[:3], y[3:]
            acceleration = central_gravity(r)
            if self.j2:
                acceleration = acceleration + j2_gravity(r, pole)
            if self.drag is not None:
                acceleration = acceleration + self.drag.acceleration(r, v, pole)
            return np.concatenate((v, acceleration))

        return f

    def messages(self, t: float, y: Array) -> Iterable[Message]:
        """Convertir el estado en un `OrbitState`.

        Raises
        ------
        ReentryError
            Si el satélite está por debajo de `REENTRY_ALTITUDE`.
        """
        state = OrbitState(t, y[:3], y[3:])
        altitude = math.sqrt(state.r_eci @ state.r_eci) - R_EARTH
        if altitude < REENTRY_ALTITUDE:
            raise ReentryError(
                f"El satélite reentró: está a {altitude / 1e3:.1f} km en t = {t} s"
            )
        yield state

    @property
    def _needs_pole(self) -> bool:
        return self.j2 or self.drag is not None
