"""Energía: generación solar, batería y consumos.

Notes
-----
La energía generada en un intervalo es ``f Δt (P1 + P2) / 2``, con la potencia sin
sombra en sus extremos y la fracción iluminada ``f``. Alimenta primero las cargas, y
solo la diferencia pasa por la batería de `odss.models.power`.

Supuestos:

- la potencia cambia de forma casi lineal en cada intervalo;
- cada modo tiene un consumo constante. El del actuador magnético no se calcula aparte;
- la energía de los paneles llega a las cargas sin más pérdidas que las de su
  eficiencia.

References
----------
Las de `odss.models.power`.
"""

import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np

from odss.core.bus import Bus
from odss.core.messages import (
    EnergyBalance,
    OperatingMode,
    PowerState,
    SolarIllumination,
)
from odss.core.scheduler import MessageTypes
from odss.models.power import Battery, SolarPanel


@dataclass(frozen=True, slots=True)
class _Sample:
    """Valores al inicio del intervalo en curso."""

    t: float
    clear_power: float
    load: float


@dataclass(slots=True)
class PowerSystem:
    """Genera, almacena y consume energía eléctrica.

    La generación de cada intervalo es el promedio de la potencia sin sombra en sus
    extremos, por la fracción iluminada. El consumo es constante en el intervalo.

    Attributes
    ----------
    panels
        Superficies solares.
    battery
        Batería.
    initial_energy
        Energía inicial de la batería [J].
    loads
        Consumo en cada modo de operación [W].
    name
        Nombre del subsistema.

    Notes
    -----
    Si el satélite gira mucho en un intervalo, los extremos no representan la
    potencia media. Con 15 grados, el error de un panel es menor al 1 %.

    El consumo del actuador magnético no se calcula: debe incluirse en los modos.
    Los paneles no se dan sombra entre ellos.
    """

    panels: Sequence[SolarPanel]
    battery: Battery
    initial_energy: float
    loads: Sequence[float]
    name: str = "energía"
    _energy: float = field(default=0.0, init=False, repr=False)
    _totals: dict[str, float] = field(default_factory=dict, init=False, repr=False)
    _previous: _Sample | None = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        if not self.battery.minimum <= self.initial_energy <= self.battery.capacity:
            raise ValueError(
                "La energía inicial debe estar en los límites de la batería"
            )
        if not all(0.0 <= load < math.inf for load in self.loads):
            raise ValueError("Los consumos deben ser finitos y no negativos")

    def inputs(self) -> MessageTypes:
        """Consume la iluminación solar y el modo de operación."""
        return {SolarIllumination, OperatingMode}

    def outputs(self) -> MessageTypes:
        """Publica la potencia y el balance acumulado."""
        return {PowerState, EnergyBalance}

    def validate(self, t0: float, end: float) -> None:
        """Funciona en cualquier fecha."""

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """Volver a la energía inicial y poner el balance en cero."""
        self._energy = self.initial_energy
        self._totals = dict.fromkeys(
            ("generated", "consumed", "lost", "discarded", "deficit"), 0.0
        )
        self._previous = None

    def step(self, t: float, bus: Bus) -> None:
        """Contabilizar el intervalo que termina y publicar el estado actual."""
        light, mode = bus.latest(SolarIllumination), bus.latest(OperatingMode).index
        if not 0 <= mode < len(self.loads):
            raise ValueError(f"No existe el modo de operación {mode}")
        clear_power = sum(panel.power(light.to_sun_body) for panel in self.panels)
        previous = self._previous
        if previous is not None:
            duration = t - previous.t
            mean_power = 0.5 * light.lit_fraction * (previous.clear_power + clear_power)
            self._account(mean_power * duration, previous.load * duration)
        self._previous = _Sample(t, clear_power, self.loads[mode])
        bus.publish(
            PowerState(
                t,
                p_gen=light.lit * clear_power,
                p_load=self.loads[mode],
                energy=self._energy,
                soc=self._energy / self.battery.capacity,
            )
        )
        bus.publish(EnergyBalance(t, **self._totals))

    def _account(self, generated: float, consumed: float) -> None:
        exchange = self.battery.exchange(self._energy, generated, consumed)
        self._energy += exchange.stored
        self._totals["generated"] += generated
        self._totals["consumed"] += consumed
        self._totals["lost"] += exchange.lost
        self._totals["discarded"] += exchange.discarded
        self._totals["deficit"] += exchange.deficit
