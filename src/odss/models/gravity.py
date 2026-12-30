"""Gravedad terrestre: término central y perturbación J2."""

import math

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import J2, MU_EARTH, R_EARTH

Array = NDArray[np.float64]


def central_gravity(r: Array) -> Array:
    """Calcular la aceleración de una Tierra esférica.

    Parameters
    ----------
    r
        Posición respecto al centro de la Tierra [m], en cualquier marco.

    Returns
    -------
    ndarray
        Aceleración [m/s²], en el mismo marco.

    References
    ----------
    Montenbruck y Gill (2000), capítulo 2.
    """
    acceleration: Array = -MU_EARTH / math.sqrt(r @ r) ** 3 * r
    return acceleration


def j2_gravity(r: Array, pole: Array) -> Array:
    """Calcular la perturbación por el achatamiento terrestre (J2).

    Es la expresión de la sección 6.3 en forma vectorial, válida en cualquier
    marco. Supone que la Tierra es simétrica alrededor de su polo.

    Parameters
    ----------
    r
        Posición respecto al centro de la Tierra [m].
    pole
        Vector unitario del polo norte terrestre, en el mismo marco que ``r``.

    Returns
    -------
    ndarray
        Aceleración [m/s²], en el mismo marco.

    References
    ----------
    Montenbruck y Gill (2000), capítulo 3.
    """
    distance = math.sqrt(r @ r)
    height = float(r @ pole)
    ratio = height / distance
    factor = -1.5 * J2 * MU_EARTH * R_EARTH**2 / distance**5
    acceleration: Array = factor * ((1 - 5 * ratio**2) * r + 2 * height * pole)
    return acceleration
