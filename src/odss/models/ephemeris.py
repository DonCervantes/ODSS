"""Posición y velocidad geocéntricas del Sol y de la Luna.

Notes
-----
Son las series de la biblioteca ERFA.

Supuestos:

- los estados son geométricos, sin corregir por el tiempo que tarda la luz ni por
  aberración: la dirección aparente del Sol difiere en unos 20 segundos de arco;
- TT sustituye a TDB, del que difiere en menos de 2 ms.

References
----------
- ERFA, funciones ``epv00`` y ``moon98``.
- Meeus (1998), *Astronomical Algorithms*, capítulo 47: Luna.
"""

from functools import lru_cache
from typing import Any

import erfa
import numpy as np
from numpy.typing import NDArray

from odss.core.constants import AU
from odss.core.time import SECONDS_PER_DAY, julian_date_tt

Array = NDArray[np.float64]


def sun_state(t: float) -> tuple[Array, Array]:
    """Calcular la posición [m] y la velocidad [m/s] del Sol en GCRF.

    Parameters
    ----------
    t
        Tiempo interno [s TT desde J2000]. Usar TT en lugar de TDB cambia la
        posición menos de 100 m.

    References
    ----------
    ERFA ``epv00``, basada en VSOP2000. Válida de 1900 a 2100.
    """
    return _sun_state(t)


@lru_cache(maxsize=8)
def _sun_state(t: float) -> tuple[Array, Array]:
    """Calcular el estado del Sol, en arreglos de solo lectura.

    Se guardan los últimos resultados porque varios componentes piden el mismo
    instante en cada intervalo.
    """
    heliocentric, _ = erfa.epv00(*julian_date_tt(t))
    r, v = _si(heliocentric)
    r, v = -r, -v
    r.setflags(write=False)
    v.setflags(write=False)
    return r, v


def moon_state(t: float) -> tuple[Array, Array]:
    """Calcular la posición [m] y la velocidad [m/s] de la Luna en GCRF.

    Parameters
    ----------
    t
        Tiempo interno [s TT desde J2000].

    References
    ----------
    ERFA ``moon98``, basada en Meeus (1998), capítulo 47. Su error máximo
    declarado es de 32 km y 18 segundos de arco, entre 1950 y 2100.
    """
    return _si(erfa.moon98(*julian_date_tt(t)))


def _si(state: Any) -> tuple[Array, Array]:
    """Convertir un estado de ERFA, en ua y ua/día, a m y m/s."""
    r = AU * np.asarray(state["p"], dtype=np.float64)
    v = AU / SECONDS_PER_DAY * np.asarray(state["v"], dtype=np.float64)
    return r, v
