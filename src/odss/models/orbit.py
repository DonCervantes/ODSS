"""Dinámica orbital como componente del planificador."""

from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np

from odss.core.bus import Bus
from odss.core.eop import EopTable, bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.integrators import Array, Derivative
from odss.core.messages import Message, OrbitState
from odss.core.scheduler import MessageTypes
from odss.models.gravity import central_gravity, j2_gravity


@dataclass(frozen=True, slots=True)
class OrbitDynamics:
    """Movimiento orbital en GCRF, con estado ``[r, v]`` en m y m/s.

    Attributes
    ----------
    j2
        Activa la perturbación J2.
    eop
        Orientación terrestre, de la que sale la dirección del polo. El polo se
        calcula al inicio de cada intervalo y se mantiene fijo en él: en 10 min
        se mueve menos de 1e-7 rad.
    """

    j2: bool = True
    eop: EopTable = field(default_factory=bundled_eop)

    def inputs(self) -> MessageTypes:
        """No consume comandos."""
        return set()

    def outputs(self) -> MessageTypes:
        """Publica el estado orbital."""
        return {OrbitState}

    def validate(self, t0: float, end: float) -> None:
        """Comprobar que hay datos de orientación terrestre para las fechas."""
        if self.j2:
            self.eop.at(t0)
            self.eop.at(end)

    def derivative(self, bus: Bus) -> Derivative:
        """Devolver la derivada del estado para el siguiente intervalo."""
        pole = None
        if self.j2:
            t0 = bus.latest(OrbitState).t
            pole = gcrf_to_itrf_matrix(t0, self.eop.at(t0))[2]

        def f(t: float, y: Array) -> Array:
            r = y[:3]
            acceleration = central_gravity(r)
            if pole is not None:
                acceleration = acceleration + j2_gravity(r, pole)
            return np.concatenate((y[3:], acceleration))

        return f

    def messages(self, t: float, y: Array) -> Iterable[Message]:
        """Convertir el estado en un `OrbitState`."""
        yield OrbitState(t, y[:3], y[3:])
