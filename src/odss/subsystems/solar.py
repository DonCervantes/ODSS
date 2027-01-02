"""Iluminación solar del satélite.

Notes
-----
Publica el vector al Sol en ejes del cuerpo y la fracción iluminada del intervalo que
termina, con `odss.models.ephemeris` y `odss.models.srp`.

Supuestos:

- la sombra es un cilindro, sin penumbra;
- entre dos intervalos, la órbita es kepleriana y el Sol no se mueve.

References
----------
Las de `odss.models.ephemeris` y `odss.models.srp`.
"""

from dataclasses import dataclass, field

import numpy as np

from odss.core.bus import Bus
from odss.core.messages import AttitudeState, OrbitState, SolarIllumination
from odss.core.quaternion import quaternion_to_dcm
from odss.core.scheduler import MessageTypes
from odss.models.ephemeris import sun_state
from odss.models.srp import in_cylindrical_shadow, sunlit_fraction


@dataclass(slots=True)
class SolarEnvironment:
    """Publica la dirección del Sol y la sombra de la Tierra.

    Attributes
    ----------
    name
        Nombre del subsistema.
    """

    name: str = "iluminación solar"
    _previous: OrbitState | None = field(default=None, init=False, repr=False)

    def inputs(self) -> MessageTypes:
        """Consume los estados orbital y de actitud."""
        return {OrbitState, AttitudeState}

    def outputs(self) -> MessageTypes:
        """Publica la iluminación."""
        return {SolarIllumination}

    def validate(self, t0: float, end: float) -> None:
        """Funciona en cualquier fecha."""

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """Olvidar la órbita anterior."""
        self._previous = None

    def step(self, t: float, bus: Bus) -> None:
        """Calcular la iluminación actual y la del intervalo que termina."""
        orbit, previous = bus.latest(OrbitState), self._previous
        sun, _ = sun_state(t)
        to_body = quaternion_to_dcm(bus.latest(AttitudeState).q)
        lit = 0.0 if in_cylindrical_shadow(orbit.r_eci, sun) else 1.0
        fraction = lit
        if previous is not None:
            fraction = sunlit_fraction(
                previous.r_eci, previous.v_eci, sun, t - previous.t
            )
        self._previous = orbit
        to_sun = to_body @ (sun - orbit.r_eci)
        bus.publish(SolarIllumination(t, to_sun, lit, fraction))
