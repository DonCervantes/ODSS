"""Perturbación gravitatoria de un tercer cuerpo.

Notes
-----
``a = μ [(s - r) / |s - r|³ - s / |s|³]``, con la posición geocéntrica ``s`` del cuerpo.

Supuestos:

- el cuerpo y la Tierra se atraen como puntos: se omite el efecto de su achatamiento.

References
----------
Montenbruck y Gill (2000), *Satellite Orbits*, capítulo 3.
"""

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
    bx, by, bz = body.tolist()
    x, y, z = r.tolist()
    dx, dy, dz = bx - x, by - y, bz - z
    near = mu / math.sqrt(dx * dx + dy * dy + dz * dz) ** 3
    far = mu / math.sqrt(bx * bx + by * by + bz * bz) ** 3
    return np.array([near * dx - far * bx, near * dy - far * by, near * dz - far * bz])
