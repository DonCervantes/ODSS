"""Determinación y control de actitud.

Notes
-----
Control B-dot: ``m = -k dB/dt``, con el campo en ejes del cuerpo.

Supuestos:

- el magnetómetro es ideal: no tiene ruido ni mide el campo del actuador;
- el actuador alcanza al instante el momento solicitado y lo mantiene durante el
  intervalo;
- la actitud no se estima: los modelos usan la que calcula la simulación.

References
----------
- Stickler y Alfriend (1976), *Elementary Magnetic Attitude Control System*, Journal of
  Spacecraft and Rockets 13(5), 282-287.
- Markley y Crassidis (2014), *Fundamentals of Spacecraft Attitude Determination
  and Control*, capítulo 7.
"""

import math
from dataclasses import dataclass, field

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
        b_eci = dipole_field(bus.latest(OrbitState).r_eci, dipole)
        to_body = quaternion_to_dcm(bus.latest(AttitudeState).q)
        bus.publish(MagneticField(t, b_eci, to_body @ b_eci))


@dataclass(slots=True)
class BdotController:
    """Control B-dot, que frena el giro del satélite.

    Solicita un momento opuesto a la derivada del campo en ejes del cuerpo,
    ``m = -k dB/dt``. La derivada es la diferencia entre los dos últimos campos.

    Attributes
    ----------
    gain
        Ganancia ``k`` [A·m²·s/T].
    name
        Nombre del subsistema.

    Notes
    -----
    La derivada y el momento, juntos, van un intervalo por detrás del giro. Si el
    satélite gira más de 90 grados por intervalo, el control lo acelera en lugar de
    frenarlo.

    References
    ----------
    Markley y Crassidis (2014), sección 7.5.
    """

    gain: float
    name: str = "control B-dot"
    _previous: MagneticField | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        if not (math.isfinite(self.gain) and self.gain > 0.0):
            raise ValueError("La ganancia de B-dot debe ser finita y positiva")

    def inputs(self) -> MessageTypes:
        """Consume el campo magnético."""
        return {MagneticField}

    def outputs(self) -> MessageTypes:
        """Publica el momento solicitado."""
        return {MomentCommand}

    def validate(self, t0: float, end: float) -> None:
        """Funciona en cualquier fecha."""

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """Olvidar el campo anterior."""
        self._previous = None

    def step(self, t: float, bus: Bus) -> None:
        """Solicitar el momento. En el primer intervalo es cero."""
        current, previous = bus.latest(MagneticField), self._previous
        moment = np.zeros(3)
        if previous is not None:
            change = current.b_body - previous.b_body
            moment = -self.gain / (current.t - previous.t) * change
        self._previous = current
        bus.publish(MomentCommand(t, moment))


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
