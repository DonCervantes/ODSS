"""Cuaterniones de actitud.

Convención de Markley: escalar al final, ``q = [q1, q2, q3, q4]``. El
cuaternión representa la misma rotación que la matriz [BN], de ECI a cuerpo::

    v_cuerpo = quaternion_to_dcm(q) @ v_eci

Notes
-----
Supuestos:

- los cuaterniones y las matrices representan rotaciones, sin reflexiones;
- ``q`` y ``-q`` son la misma rotación.

References
----------
- Markley y Crassidis (2014), *Fundamentals of Spacecraft Attitude Determination
  and Control*, capítulo 2.
- Shepperd (1978), *Quaternion from Rotation Matrix*, Journal of Guidance and Control
  1(3), 223-224.
"""

import numpy as np
from numpy.typing import ArrayLike, NDArray

_DCM_TOLERANCE = 1e-9


def quaternion_to_dcm(q: ArrayLike) -> NDArray[np.float64]:
    """Convertir un cuaternión en su matriz de cosenos directores.

    Divide entre la norma al cuadrado, así que la matriz es ortogonal aunque el
    cuaternión no esté normalizado, como ocurre dentro de un paso del integrador.

    References
    ----------
    Markley y Crassidis (2014), capítulo 2.
    """
    q = np.asarray(q, dtype=np.float64)
    if q.shape != (4,):
        raise ValueError("El cuaternión debe tener cuatro componentes")
    norm_squared = float(q @ q)
    if not (np.isfinite(norm_squared) and norm_squared > 0.0):
        raise ValueError("El cuaternión debe ser finito y distinto de cero")
    x, y, z, w = q.tolist()
    matrix: NDArray[np.float64] = np.array(
        [
            [x * x - y * y - z * z + w * w, 2 * (x * y + z * w), 2 * (x * z - y * w)],
            [2 * (x * y - z * w), -x * x + y * y - z * z + w * w, 2 * (y * z + x * w)],
            [2 * (x * z + y * w), 2 * (y * z - x * w), -x * x - y * y + z * z + w * w],
        ]
    )
    matrix /= norm_squared
    return matrix


def dcm_to_quaternion(matrix: ArrayLike) -> NDArray[np.float64]:
    """Convertir una matriz de cosenos directores en un cuaternión unitario.

    Usa el método de Shepperd, que divide siempre entre la componente mayor y
    por eso no tiene singularidades. Como ``q`` y ``-q`` son la misma rotación,
    devuelve el que tiene parte escalar no negativa.

    Raises
    ------
    ValueError
        Si la matriz no es una rotación.
    """
    m = np.asarray(matrix, dtype=np.float64)
    if m.shape != (3, 3):
        raise ValueError("La matriz debe ser de 3x3")
    orthogonal = np.allclose(m @ m.T, np.eye(3), rtol=0, atol=_DCM_TOLERANCE)
    if not orthogonal or np.linalg.det(m) < 0.0:
        raise ValueError("La matriz no es una rotación")

    # K = 4 q qᵀ: cada fila es proporcional al cuaternión.
    trace = np.trace(m)
    k = np.empty((4, 4))
    k[:3, :3] = m + m.T + (1.0 - trace) * np.eye(3)
    k[:3, 3] = k[3, :3] = m[1, 2] - m[2, 1], m[2, 0] - m[0, 2], m[0, 1] - m[1, 0]
    k[3, 3] = 1.0 + trace
    q: NDArray[np.float64] = k[np.argmax(np.diag(k))]
    q = q / np.linalg.norm(q)
    return -q if q[3] < 0.0 else q
