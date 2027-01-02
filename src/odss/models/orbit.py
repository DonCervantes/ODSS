"""Dinámica orbital como componente del planificador.

Notes
-----
``d²r/dt²`` es la suma de las aceleraciones de los modelos activos, y se integra
directamente (método de Cowell).

Supuestos:

- el satélite es un punto de masa constante, sin maniobras;
- en cada intervalo, el polo terrestre está fijo, el Sol y la Luna avanzan en línea
  recta, y la presión solar se multiplica por la fracción iluminada;
- se omiten las mareas, la relatividad y la presión de la luz que refleja la Tierra.

References
----------
- Montenbruck y Gill (2000), *Satellite Orbits*, capítulo 3.
- Vallado (2013), *Fundamentals of Astrodynamics and Applications*, capítulo 8.
"""

import math
from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np

from odss.core.bus import Bus
from odss.core.constants import MU_MOON, MU_SUN, R_EARTH
from odss.core.eop import EopTable, bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.integrators import Array, Derivative
from odss.core.messages import Message, OrbitState
from odss.core.scheduler import MessageTypes
from odss.models.drag import Drag
from odss.models.ephemeris import moon_state, sun_state
from odss.models.geopotential import Geopotential
from odss.models.gravity import central_gravity, j2_gravity
from odss.models.srp import SolarPressure, sunlit_fraction
from odss.models.third_body import third_body_gravity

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
    geopotential
        Otros términos de la gravedad terrestre, o ``None`` para omitirlos.
    drag
        Arrastre atmosférico, o ``None`` para omitirlo.
    solar_pressure
        Presión de radiación solar, o ``None`` para omitirla.
    sun_gravity, moon_gravity
        Activan la gravedad del Sol y de la Luna.
    eop
        Orientación terrestre, de la que sale la dirección del polo. El polo se
        calcula al inicio de cada intervalo y se mantiene fijo en él: en 10 min
        se mueve menos de 1e-7 rad.

    Notes
    -----
    El Sol y la Luna se calculan al inicio de cada intervalo y avanzan en línea
    recta en él. En 60 s, la Luna se aparta 5 m de esa recta, y en 10 min, 500 m:
    mucho menos que el error de la efeméride.

    La presión solar se multiplica por la fracción iluminada del intervalo. Así
    conserva el impulso total sin introducir un salto en los cruces de sombra, que
    el integrador resolvería mal: con el salto, el error en 24 h era de hasta 0.8 m.
    """

    j2: bool = True
    geopotential: Geopotential | None = None
    drag: Drag | None = None
    solar_pressure: SolarPressure | None = None
    sun_gravity: bool = False
    moon_gravity: bool = False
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

    def derivative(self, bus: Bus, end: float) -> Derivative:
        """Devolver la derivada del estado para el siguiente intervalo."""
        orbit = bus.latest(OrbitState)
        t0 = orbit.t
        zero = np.zeros(3)
        rotation = np.zeros((3, 3))
        sun0 = sun_velocity = moon0 = moon_velocity = zero
        if self._needs_pole:
            rotation = gcrf_to_itrf_matrix(t0, self.eop.at(t0))
        pole = rotation[2]
        drag = None if self.drag is None else self.drag.field(t0, rotation)
        needs_sun = self.sun_gravity or self.solar_pressure is not None
        if needs_sun:
            sun0, sun_velocity = sun_state(t0)
        lit = 0.0
        if self.solar_pressure is not None:
            middle = sun0 + 0.5 * (end - t0) * sun_velocity
            lit = sunlit_fraction(orbit.r_eci, orbit.v_eci, middle, end - t0)
        if self.moon_gravity:
            moon0, moon_velocity = moon_state(t0)

        def f(t: float, y: Array) -> Array:
            r, v = y[:3], y[3:]
            acceleration = central_gravity(r)
            if self.j2:
                acceleration = acceleration + j2_gravity(r, pole)
            if self.geopotential is not None:
                acceleration = acceleration + self.geopotential.acceleration(
                    r, rotation, t - t0
                )
            if drag is not None:
                acceleration = acceleration + drag(r, v, t - t0)
            if needs_sun:
                sun = sun0 + (t - t0) * sun_velocity
                if self.sun_gravity:
                    acceleration = acceleration + third_body_gravity(r, sun, MU_SUN)
                if self.solar_pressure is not None and lit > 0.0:
                    pressure = self.solar_pressure.acceleration(r, sun)
                    acceleration = acceleration + lit * pressure
            if self.moon_gravity:
                moon = moon0 + (t - t0) * moon_velocity
                acceleration = acceleration + third_body_gravity(r, moon, MU_MOON)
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
        return self.j2 or self.geopotential is not None or self.drag is not None
