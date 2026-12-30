"""Transformaciones entre marcos de referencia."""

import erfa
import numpy as np
from numpy.typing import NDArray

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
