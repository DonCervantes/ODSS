"""Paneles solares y batería.

Notes
-----
Panel: ``P = η A G (1 ua / d)² cos θ``. Batería: al cargar con una energía ``E`` guarda
``η_c E``, y para entregar ``E`` gasta ``E / η_d``.

Supuestos:

- las eficiencias son constantes: no dependen de la temperatura, la corriente ni el
  envejecimiento;
- cada panel trabaja en su punto de máxima potencia;
- la batería no limita la potencia de carga ni la de descarga, y su voltaje no se
  calcula.

References
----------
- Wertz y Larson (1999), *Space Mission Analysis and Design*, sección 11.4.
- Patel (2004), *Spacecraft Power Systems*.
"""

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from odss.models.illumination import Normal, check_surface, incident_power

Array = NDArray[np.float64]


@dataclass(frozen=True, slots=True)
class SolarPanel:
    """Superficie solar plana, fija al cuerpo.

    Attributes
    ----------
    normal
        Vector unitario hacia fuera de la superficie, en ejes del cuerpo.
    area
        Área de celdas [m²].
    efficiency
        Fracción de la luz que llega al satélite como potencia eléctrica [-].
        Incluye la celda, su temperatura y el convertidor.
    """

    normal: Normal
    area: float
    efficiency: float

    def __post_init__(self) -> None:
        check_surface(self.normal, self.area)
        if not 0.0 < self.efficiency <= 1.0:
            raise ValueError("La eficiencia del panel debe estar entre 0 y 1")

    def power(self, to_sun: Array) -> float:
        """Calcular la potencia generada sin sombra [W].

        Parameters
        ----------
        to_sun
            Vector del satélite al Sol, en ejes del cuerpo [m].
        """
        return self.efficiency * incident_power(self.normal, self.area, to_sun)


@dataclass(frozen=True, slots=True)
class Exchange:
    """Reparto de la energía durante un intervalo [J].

    Attributes
    ----------
    stored
        Aumento de la energía de la batería. Es negativo al descargarse.
    lost
        Pérdidas al cargar y descargar.
    discarded
        Generación que no cabe en la batería.
    deficit
        Demanda que la batería no puede cubrir.
    """

    stored: float
    lost: float
    discarded: float
    deficit: float


@dataclass(frozen=True, slots=True)
class Battery:
    """Batería con eficiencia constante de carga y de descarga.

    Attributes
    ----------
    capacity
        Energía máxima [J].
    minimum
        Energía por debajo de la cual deja de entregar [J].
    charge_efficiency, discharge_efficiency
        Eficiencias [-].
    """

    capacity: float
    minimum: float
    charge_efficiency: float
    discharge_efficiency: float

    def __post_init__(self) -> None:
        if not 0.0 <= self.minimum < self.capacity < math.inf:
            raise ValueError(
                "La capacidad de la batería debe ser finita y mayor que su mínimo"
            )
        for value in (self.charge_efficiency, self.discharge_efficiency):
            if not 0.0 < value <= 1.0:
                raise ValueError(
                    "Las eficiencias de la batería deben estar entre 0 y 1"
                )

    def exchange(self, energy: float, generated: float, demanded: float) -> Exchange:
        """Repartir la energía de un intervalo.

        La generación alimenta primero la demanda. Solo la diferencia pasa por la
        batería.

        Parameters
        ----------
        energy
            Energía de la batería al inicio del intervalo [J].
        generated, demanded
            Energía generada y demandada durante el intervalo [J].
        """
        net = generated - demanded
        # Los límites evitan que el redondeo dé energías negativas.
        if net >= 0.0:
            room = max(0.0, self.capacity - energy)
            accepted = min(net, room / self.charge_efficiency)
            stored = self.charge_efficiency * accepted
            return Exchange(stored, accepted - stored, net - accepted, 0.0)
        available = self.discharge_efficiency * max(0.0, energy - self.minimum)
        delivered = min(-net, available)
        drawn = delivered / self.discharge_efficiency
        return Exchange(-drawn, drawn - delivered, 0.0, -net - delivered)
