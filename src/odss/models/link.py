"""Balance del enlace de radio entre el satélite y una estación.

Notes
-----
En decibelios, ``C/N0 = EIRP - L_fs - L + G/T - k`` y ``Eb/N0 = C/N0 - R_b``. La
pérdida en espacio libre es ``L_fs = (4π d f / c)²``.

Supuestos:

- la antena del satélite radia igual en todas las direcciones: el enlace no depende de
  la actitud;
- las otras pérdidas y la temperatura de ruido son constantes: no cambian con la
  elevación ni con la lluvia;
- no hay interferencias, y el receptor compensa el efecto Doppler.

References
----------
Wertz y Larson (1999), *Space Mission Analysis and Design*, sección 13.3.
"""

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import C_LIGHT, K_BOLTZMANN

Array = NDArray[np.float64]


def decibels(ratio: float) -> float:
    """Convertir una razón de potencias a decibelios."""
    return 10.0 * math.log10(ratio)


def free_space_loss(distance: float | Array, frequency: float) -> Array:
    """Calcular la pérdida en espacio libre como razón de potencias, ``(4πdf/c)²``.

    Parameters
    ----------
    distance
        Distancia [m].
    frequency
        Frecuencia [Hz].
    """
    loss: Array = np.square(4.0 * math.pi * frequency / C_LIGHT * np.asarray(distance))
    return loss


@dataclass(frozen=True, slots=True)
class Transmitter:
    """Transmisor del satélite.

    La ganancia de la antena es la misma en todas las direcciones: el balance no
    depende de la actitud.

    Attributes
    ----------
    frequency
        Frecuencia [Hz].
    power
        Potencia de transmisión [W].
    antenna_gain
        Ganancia de la antena [dBi].
    line_loss
        Pérdida entre el transmisor y la antena [dB].
    bit_rate
        Tasa de bits [bit/s].
    """

    frequency: float
    power: float
    antenna_gain: float
    line_loss: float
    bit_rate: float

    def __post_init__(self) -> None:
        for name, value in (
            ("frecuencia", self.frequency),
            ("potencia", self.power),
            ("tasa de bits", self.bit_rate),
        ):
            if not 0.0 < value < math.inf:
                raise ValueError(f"La {name} debe ser finita y positiva")
        if not math.isfinite(self.antenna_gain):
            raise ValueError("La ganancia de la antena debe ser finita")
        if not 0.0 <= self.line_loss < math.inf:
            raise ValueError("La pérdida de línea debe ser finita y no negativa")

    @property
    def eirp(self) -> float:
        """Potencia isotrópica radiada equivalente [dBW]."""
        return decibels(self.power) + self.antenna_gain - self.line_loss


@dataclass(frozen=True, slots=True)
class Link:
    """Enlace de bajada, del satélite a la estación.

    Attributes
    ----------
    transmitter
        Transmisor del satélite.
    other_losses
        Otras pérdidas, como las de polarización, apuntamiento y atmósfera [dB].
    required_eb_n0
        Eb/N0 que necesita el receptor [dB].
    """

    transmitter: Transmitter
    other_losses: float
    required_eb_n0: float

    def __post_init__(self) -> None:
        if not 0.0 <= self.other_losses < math.inf:
            raise ValueError("Las otras pérdidas deben ser finitas y no negativas")
        if not math.isfinite(self.required_eb_n0):
            raise ValueError("El Eb/N0 requerido debe ser finito")

    def c_n0(self, distance: float | Array, g_t: float | Array) -> Array:
        """Calcular la relación de portadora a densidad de ruido [dBHz].

        Parameters
        ----------
        distance
            Distancia [m].
        g_t
            Ganancia de la estación entre su temperatura de ruido [dB/K].
        """
        loss = 10.0 * np.log10(free_space_loss(distance, self.transmitter.frequency))
        ratio: Array = (
            self.transmitter.eirp
            - loss
            - self.other_losses
            + g_t
            - decibels(K_BOLTZMANN)
        )
        return ratio

    def eb_n0(self, distance: float | Array, g_t: float | Array) -> Array:
        """Calcular la relación de energía por bit a densidad de ruido [dB]."""
        return self.c_n0(distance, g_t) - decibels(self.transmitter.bit_rate)

    def margin(self, distance: float | Array, g_t: float | Array) -> Array:
        """Calcular cuánto supera Eb/N0 al valor requerido [dB]."""
        return self.eb_n0(distance, g_t) - self.required_eb_n0
