"""Determinación y control de actitud."""

import math
from dataclasses import dataclass

import numpy as np

from odss.core.bus import Bus
from odss.core.eop import EopTable
from odss.core.messages import (
    AttitudeState,
    MagneticField,
    MagneticMoment,
    MomentCommand,
    OrbitState,
)
from odss.core.quaternion import quaternion_to_dcm
from odss.core.scheduler import MessageTypes
from odss.models.magnetic import dipole_axis, dipole_field, saturate


@dataclass(frozen=True, slots=True)
class MagneticEnvironment:
    """Publica el campo magnético terrestre en la posición del satélite.

    Attributes
    ----------
    eop
        Datos de orientación terrestre.
    name
        Nombre del subsistema.
    """

    eop: EopTable
    name: str = "campo magnético"

    def inputs(self) -> MessageTypes:
        """Consume los estados orbital y de actitud."""
        return {OrbitState, AttitudeState}

    def outputs(self) -> MessageTypes:
        """Publica el campo magnético."""
        return {MagneticField}

    def validate(self, t0: float, end: float) -> None:
        """Comprobar que hay datos de orientación terrestre para las fechas."""
        self.eop.at(t0)
        self.eop.at(end)

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """No tiene estado interno."""

    def step(self, t: float, bus: Bus) -> None:
        """Calcular el campo actual en ECI y en ejes del cuerpo."""
        dipole, _ = dipole_axis(t, self.eop)
        field = dipole_field(bus.latest(OrbitState).r_eci, dipole)
        to_body = quaternion_to_dcm(bus.latest(AttitudeState).q)
        bus.publish(MagneticField(t, field, to_body @ field))


@dataclass(frozen=True, slots=True)
class Magnetorquer:
    """Actuador magnético de tres ejes con saturación.

    Alcanza al instante el momento solicitado y lo mantiene durante el intervalo.

    Attributes
    ----------
    max_moment
        Magnitud máxima del momento magnético [A·m²]. Limita el vector completo,
        no cada eje, para conservar la dirección solicitada.
    name
        Nombre del subsistema.
    """

    max_moment: float
    name: str = "actuador magnético"

    def __post_init__(self) -> None:
        if not (math.isfinite(self.max_moment) and self.max_moment > 0.0):
            raise ValueError("El momento magnético máximo debe ser finito y positivo")

    def inputs(self) -> MessageTypes:
        """Consume el momento solicitado."""
        return {MomentCommand}

    def outputs(self) -> MessageTypes:
        """Publica el momento aplicado."""
        return {MagneticMoment}

    def validate(self, t0: float, end: float) -> None:
        """Funciona en cualquier fecha."""

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """No tiene estado interno."""

    def step(self, t: float, bus: Bus) -> None:
        """Aplicar el último momento solicitado, dentro del límite."""
        requested = bus.latest(MomentCommand).m_body
        bus.publish(MagneticMoment(t, saturate(requested, self.max_moment)))
