"""Perturbación gravitatoria de un tercer cuerpo."""

import math

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


def third_body_gravity(r: Array, body: Array, mu: float) -> Array:
    """Calcular la aceleración respecto a la Tierra [m/s²].

    Resta la aceleración que el cuerpo causa en la Tierra (término indirecto),
    porque el origen del marco geocéntrico también se acelera.

    Parameters
    ----------
    r, body
        Posiciones geocéntricas del satélite y del cuerpo, en el mismo marco [m].
    mu
        Parámetro gravitatorio del cuerpo [m³/s²].

    References
    ----------
    Montenbruck y Gill (2000), sección 3.3.
    """
    relative = body - r
    near = math.sqrt(relative @ relative) ** 3
    far = math.sqrt(body @ body) ** 3
    acceleration: Array = mu * (relative / near - body / far)
    return acceleration
