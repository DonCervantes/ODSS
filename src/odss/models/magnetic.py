"""Campo magnético terrestre y actuador magnético.

Notes
-----
Campo: ``B = (R/r)³ [3 (g · u) u - g]``, con el dipolo ``g`` y la dirección
``u = r / |r|``. Par del actuador: ``τ = m × B``.

Supuestos:

- el campo es el de un dipolo en el centro de la Tierra, con los términos de grado 1
  de IGRF-14. En órbita baja difiere del IGRF completo 25 % en promedio y hasta 67 %;
- los coeficientes son los de 2025, y la actividad solar no los altera;
- el actuador no tiene histéresis.

References
----------
- IAGA (2024), *International Geomagnetic Reference Field*, 14.ª generación.
- Markley y Crassidis (2014), *Fundamentals of Spacecraft Attitude Determination
  and Control*, capítulo 11.
"""

import math

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import EARTH_DIPOLE, OMEGA_EARTH, R_GEOMAGNETIC
from odss.core.eop import EopTable
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.vectors import cross

Array = NDArray[np.float64]


def dipole_axis(t: float, eop: EopTable) -> tuple[Array, Array]:
    """Calcular el dipolo terrestre en ECI y su derivada.

    El dipolo está inclinado unos 9 grados respecto al eje de la Tierra y gira con
    ella. La derivada usa el eje Z de ITRF como eje de rotación: el movimiento
    polar, de menos de 1 segundo de arco, la cambia en unas partes en 100 000.

    Parameters
    ----------
    t
        Tiempo interno [s TT desde J2000].
    eop
        Datos de orientación terrestre.

    Returns
    -------
    tuple of ndarray
        Dipolo ``(g11, h11, g10)`` en GCRF [T] y su derivada [T/s].
    """
    to_itrf = gcrf_to_itrf_matrix(t, eop.at(t))
    dipole: Array = to_itrf.T @ np.array(EARTH_DIPOLE)
    return dipole, cross(OMEGA_EARTH * to_itrf[2], dipole)


def dipole_field(r: Array, dipole: Array) -> Array:
    """Calcular el campo de un dipolo centrado en la Tierra [T].

    Parameters
    ----------
    r
        Posición [m].
    dipole
        Dipolo ``(g11, h11, g10)`` en los mismos ejes que ``r`` [T].

    References
    ----------
    Markley y Crassidis (2014), sección 11.1.
    """
    x, y, z = r.tolist()
    a, b, c = dipole.tolist()
    square = x * x + y * y + z * z
    scale = R_GEOMAGNETIC**3 / (square * math.sqrt(square))
    radial = 3.0 * (a * x + b * y + c * z) / square
    return np.array(
        [scale * (radial * x - a), scale * (radial * y - b), scale * (radial * z - c)]
    )


def saturate(moment: Array, limit: float) -> Array:
    """Limitar la magnitud de un momento magnético sin cambiar su dirección.

    Parameters
    ----------
    moment
        Momento solicitado [A·m²].
    limit
        Magnitud máxima [A·m²].
    """
    size = math.hypot(*moment.tolist())
    return moment if size <= limit else moment * (limit / size)
