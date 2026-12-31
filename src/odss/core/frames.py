"""Transformaciones entre marcos de referencia."""

import erfa
import numpy as np
from numpy.typing import ArrayLike, NDArray

from odss.core.constants import OMEGA_EARTH
from odss.core.eop import EopValues
from odss.core.time import julian_date_tt, julian_date_utc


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
        Matriz de 3x3 tal que ``r_itrf = matriz @ r_gcrf``.

    References
    ----------
    IERS Conventions (2010), nota técnica 36, capítulo 5.
    """
    tt = julian_date_tt(t)
    ut1 = erfa.utcut1(*julian_date_utc(t), eop.ut1_utc)
    x, y, s = erfa.xys06a(*tt)
    celestial = erfa.c2ixys(x + eop.dx, y + eop.dy, s)
    polar_motion = erfa.pom00(eop.xp, eop.yp, erfa.sp00(*tt))
    matrix: NDArray[np.float64] = erfa.c2tcio(celestial, erfa.era00(*ut1), polar_motion)
    return matrix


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
    return r_itrf, v_itrf - np.cross(_earth_rate_itrf(t, eop), r_itrf)


def itrf_to_gcrf_state(
    t: float, eop: EopValues, r_itrf: ArrayLike, v_itrf: ArrayLike
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Convertir posición [m] y velocidad [m/s] de ITRF a GCRF.

    Es la inversa de `gcrf_to_itrf_state`.
    """
    matrix = gcrf_to_itrf_matrix(t, eop)
    r = np.asarray(r_itrf, dtype=np.float64)
    v = np.asarray(v_itrf, dtype=np.float64)
    return matrix.T @ r, matrix.T @ (v + np.cross(_earth_rate_itrf(t, eop), r))


def _earth_rate_itrf(t: float, eop: EopValues) -> NDArray[np.float64]:
    """Calcular la velocidad angular terrestre en ITRF, con movimiento polar."""
    polar_motion = erfa.pom00(eop.xp, eop.yp, erfa.sp00(*julian_date_tt(t)))
    rate: NDArray[np.float64] = polar_motion @ np.array([0.0, 0.0, OMEGA_EARTH])
    return rate
