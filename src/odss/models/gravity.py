"""Gravedad terrestre: término central y perturbación J2.

Las fuerzas se evalúan miles de veces por órbita. Operan componente a componente
porque con vectores de tres elementos es varias veces más rápido que NumPy.

Notes
-----
Término central: ``a = -μ r / r³``. J2, con el polo ``k`` y ``z = r · k``:
``a = -(3/2) J2 μ R² / r⁵ [(1 - 5 z²/r²) r + 2 z k]``.

Supuestos:

- la Tierra es simétrica alrededor de su polo. `odss.models.geopotential` añade los
  demás términos;
- la masa del satélite es despreciable;
- la gravedad es la de Newton: se omite el efecto relativista, de unos 2e-8 m/s² en
  órbita baja.

References
----------
Montenbruck y Gill (2000), *Satellite Orbits*, capítulos 2 y 3.
"""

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
    x, y, z = r.tolist()
    factor = -MU_EARTH / math.sqrt(x * x + y * y + z * z) ** 3
    return np.array([factor * x, factor * y, factor * z])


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
    x, y, z = r.tolist()
    px, py, pz = pole.tolist()
    square = x * x + y * y + z * z
    height = x * px + y * py + z * pz
    factor = -1.5 * J2 * MU_EARTH * R_EARTH**2 / (square * square * math.sqrt(square))
    radial = factor * (1.0 - 5.0 * height * height / square)
    axial = factor * 2.0 * height
    return np.array(
        [radial * x + axial * px, radial * y + axial * py, radial * z + axial * pz]
    )
