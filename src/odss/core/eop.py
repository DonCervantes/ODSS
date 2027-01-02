"""Parámetros de orientación terrestre (EOP) del IERS.

El paquete incluye la serie EOP 20 C04 de 2024 y 2025, para que las
simulaciones sean reproducibles y no dependan de la red. Para otras fechas se
puede cargar un archivo del IERS con el mismo formato.

Notes
-----
Cada valor sale de un polinomio de Lagrange con los cuatro días más cercanos.

Supuestos:

- se omiten las variaciones de menos de un día por mareas oceánicas, que equivalen a
  unos centímetros en la superficie terrestre;
- no se extrapola: una fecha fuera de la serie es un error.

References
----------
- IERS, serie EOP 20 C04.
- IERS Conventions (2010), nota técnica 36, capítulos 5 y 8.
"""

import hashlib
import math
from dataclasses import dataclass
from functools import cache
from importlib.resources import files
from pathlib import Path
from typing import Self

import erfa
import numpy as np
from numpy.typing import NDArray

from odss.core.time import julian_date_utc

_MJD_OFFSET = 2_400_000.5
_ARCSEC = np.pi / 648_000.0
_COLUMNS = (4, 5, 6, 7, 8, 9)  # MJD, x, y, UT1-UTC, dX, dY
_NODES = 4


@dataclass(frozen=True, slots=True)
class EopValues:
    """Orientación terrestre en un instante.

    Attributes
    ----------
    ut1_utc
        Diferencia UT1-UTC [s].
    xp, yp
        Coordenadas del polo [rad].
    dx, dy
        Correcciones a la precesión y nutación IAU 2006/2000A [rad].
    """

    ut1_utc: float
    xp: float
    yp: float
    dx: float
    dy: float


class EopTable:
    """Serie diaria de EOP con interpolación.

    UT1 se interpola como UT1-TAI, que es continua en los segundos intercalares.

    Attributes
    ----------
    sha256
        Huella de los valores, para identificar los datos usados.
    """

    def __init__(self, text: str) -> None:
        rows = [
            line.split()
            for line in text.splitlines()
            if line.strip() and not line.startswith("#")
        ]
        try:
            data = np.array([[float(row[i]) for i in _COLUMNS] for row in rows])
        except (ValueError, IndexError) as error:
            raise ValueError("El archivo no tiene el formato EOP C04") from error
        if len(data) < _NODES or not np.isfinite(data).all():
            raise ValueError("El archivo EOP está incompleto")
        self._last: tuple[float, EopValues] | None = None
        self.sha256 = hashlib.sha256(data.astype("<f8").tobytes()).hexdigest()
        self._mjd: NDArray[np.float64] = data[:, 0]
        if not (np.diff(self._mjd) == 1.0).all():
            raise ValueError("El archivo EOP debe tener una fila por día, sin huecos")
        self._values: NDArray[np.float64] = data[:, 1:]
        self._values[:, 2] -= [_tai_utc(mjd) for mjd in self._mjd]

    @classmethod
    def from_file(cls, path: Path) -> Self:
        """Cargar un archivo EOP C04 del IERS."""
        return cls(path.read_text(encoding="utf-8"))

    def at(self, t: float) -> EopValues:
        """Interpolar los EOP en el tiempo interno ``t`` [s TT desde J2000].

        Raises
        ------
        ValueError
            Si ``t`` no es finito o está fuera del archivo. Nunca se extrapola.
        """
        # Varios componentes piden el mismo instante en cada intervalo.
        if self._last is not None and self._last[0] == t:
            return self._last[1]
        if not math.isfinite(t):
            raise ValueError("El tiempo debe ser un número finito")
        utc1, utc2 = julian_date_utc(t)
        mjd = (utc1 - _MJD_OFFSET) + utc2
        first, last = self._mjd[0], self._mjd[-1]
        if not first <= mjd <= last:
            raise ValueError(
                f"MJD {mjd:.5f} fuera de los datos EOP ({first:.0f} a {last:.0f}); "
                "carga un archivo del IERS que cubra la fecha"
            )
        start = int(np.clip(int(mjd - first) - 1, 0, len(self._mjd) - _NODES))
        nodes = slice(start, start + _NODES)
        weights = _lagrange_weights(mjd - self._mjd[nodes])
        xp, yp, ut1_tai, dx, dy = (weights @ self._values[nodes]).tolist()
        values = EopValues(
            ut1_utc=ut1_tai + _tai_utc(mjd),
            xp=xp * _ARCSEC,
            yp=yp * _ARCSEC,
            dx=dx * _ARCSEC,
            dy=dy * _ARCSEC,
        )
        self._last = (t, values)
        return values


@cache
def bundled_eop() -> EopTable:
    """Obtener la serie incluida en el paquete (2024-01-01 a 2025-12-31)."""
    source = files("odss.core") / "data" / "eopc04_2024_2025.txt"
    return EopTable(source.read_text(encoding="utf-8"))


def _tai_utc(mjd: float) -> float:
    return _tai_utc_of_day(math.floor(mjd))


@cache
def _tai_utc_of_day(mjd: int) -> float:
    # Desde 1972, TAI-UTC solo cambia entre un día y el siguiente.
    year, month, day, _ = erfa.jd2cal(_MJD_OFFSET, mjd)
    return float(erfa.dat(year, month, day, 0.0))


def _lagrange_weights(offsets: NDArray[np.float64]) -> NDArray[np.float64]:
    """Calcular los pesos de Lagrange, dadas las distancias a cada nodo."""
    weights = np.ones(len(offsets))
    for i, own in enumerate(offsets):
        for j, other in enumerate(offsets):
            if i != j:
                weights[i] *= other / (other - own)
    return weights
