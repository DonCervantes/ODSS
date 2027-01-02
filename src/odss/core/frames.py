"""Transformaciones entre marcos de referencia.

Notes
-----
``r_GCRF = Q R W r_ITRF``: ``Q`` es la precesión y nutación, ``R`` el giro de la Tierra
y ``W`` el movimiento polar.

Supuestos:

- la velocidad solo incluye el giro de la Tierra. La derivada de la precesión y la
  nutación, menor a 0,1 mm/s en órbita baja, se omite.

References
----------
- IERS Conventions (2010), nota técnica 36, capítulo 5.
- Vallado, Crawford, Hujsak y Kelso (2006), *Revisiting Spacetrack Report #3*, AIAA
  2006-6753, apéndice C: TEME.
"""

import math
from functools import lru_cache

import erfa
import numpy as np
from numpy.typing import ArrayLike, NDArray

from odss.core.constants import OMEGA_EARTH
from odss.core.eop import EopValues
from odss.core.time import julian_date_tt, julian_date_utc
from odss.core.vectors import cross


def gcrf_to_itrf_matrix(t: float, eop: EopValues) -> NDArray[np.float64]:
    """Calcular la matriz de rotación de GCRF (ECI) a ITRF (ECEF).

    Usa el método basado en el CIO con la precesión y nutación IAU 2006/2000A.

    Parameters
    ----------
    t
        Tiempo interno [s TT desde J2000].
    eop
        Orientación terrestre en ``t``.

    Returns
    -------
    ndarray
        Matriz de 3x3, de solo lectura, tal que ``r_itrf = matriz @ r_gcrf``.

    References
    ----------
    IERS Conventions (2010), nota técnica 36, capítulo 5.
    """
    return _earth_rotation(t, eop)[0]


def gcrf_to_itrf_state(
    t: float, eop: EopValues, r_gcrf: ArrayLike, v_gcrf: ArrayLike
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Convertir posición [m] y velocidad [m/s] de GCRF a ITRF.

    La velocidad resultante es relativa a la Tierra en rotación. Se omite la
    derivada de la precesión y la nutación, menor a 0.1 mm/s en órbita baja.
    """
    matrix = gcrf_to_itrf_matrix(t, eop)
    r_itrf = matrix @ np.asarray(r_gcrf, dtype=np.float64)
    v_itrf = matrix @ np.asarray(v_gcrf, dtype=np.float64)
    return r_itrf, v_itrf - cross(_earth_rotation(t, eop)[1], r_itrf)


def itrf_to_gcrf_state(
    t: float, eop: EopValues, r_itrf: ArrayLike, v_itrf: ArrayLike
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Convertir posición [m] y velocidad [m/s] de ITRF a GCRF.

    Es la inversa de `gcrf_to_itrf_state`.
    """
    matrix = gcrf_to_itrf_matrix(t, eop)
    r = np.asarray(r_itrf, dtype=np.float64)
    v = np.asarray(v_itrf, dtype=np.float64)
    return matrix.T @ r, matrix.T @ (v + cross(_earth_rotation(t, eop)[1], r))


@lru_cache(maxsize=8)
def _earth_rotation(
    t: float, eop: EopValues
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Calcular la matriz de GCRF a ITRF y la velocidad angular terrestre en ITRF.

    Se guardan los últimos resultados porque varios componentes piden la misma
    orientación en cada intervalo.
    """
    tt = julian_date_tt(t)
    ut1 = erfa.utcut1(*julian_date_utc(t), eop.ut1_utc)
    x, y, s = erfa.xys06a(*tt)
    celestial = erfa.c2ixys(x + eop.dx, y + eop.dy, s)
    polar_motion = erfa.pom00(eop.xp, eop.yp, erfa.sp00(*tt))
    matrix: NDArray[np.float64] = erfa.c2tcio(celestial, erfa.era00(*ut1), polar_motion)
    rate: NDArray[np.float64] = OMEGA_EARTH * polar_motion[:, 2]
    matrix.setflags(write=False)
    rate.setflags(write=False)
    return matrix, rate


def teme_to_gcrf_state(
    t: float, eop: EopValues, r_teme: ArrayLike, v_teme: ArrayLike
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Convertir posición [m] y velocidad [m/s] de TEME a GCRF.

    TEME es el marco de los resultados de SGP4: usa el ecuador verdadero y el
    equinoccio medio de la fecha. Se pasa a ITRF con el tiempo sidéreo medio y el
    movimiento polar.

    References
    ----------
    Vallado, Crawford, Hujsak y Kelso (2006), AIAA 2006-6753, apéndice C.
    """
    utc1, utc2 = julian_date_utc(t)
    angle = float(erfa.gmst82(*erfa.utcut1(utc1, utc2, eop.ut1_utc)))
    c, s = math.cos(angle), math.sin(angle)
    rotation = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    r = rotation @ np.asarray(r_teme, dtype=np.float64)
    v = rotation @ np.asarray(v_teme, dtype=np.float64)
    v = v - cross(np.array([0.0, 0.0, OMEGA_EARTH]), r)
    polar_motion = erfa.pom00(eop.xp, eop.yp, 0.0)
    return itrf_to_gcrf_state(t, eop, polar_motion @ r, polar_motion @ v)
