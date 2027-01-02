"""Métricas de error de las especificaciones, sección 6.8.

Notes
-----
``rms = √(Σ e² / N)``. El error de actitud es el ángulo de la rotación entre las dos
actitudes.

Supuestos:

- las dos series tienen los mismos instantes y están en el mismo marco.

References
----------
Markley y Crassidis (2014), *Fundamentals of Spacecraft Attitude Determination
and Control*, capítulo 2.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


def vector_errors(values: Array, reference: Array) -> Array:
    """Calcular la magnitud de la diferencia entre dos series de vectores."""
    _check_shapes(values, reference)
    errors: Array = np.linalg.norm(values - reference, axis=1)
    return errors


def attitude_errors(q: Array, reference: Array) -> Array:
    """Calcular el ángulo de la rotación entre dos series de cuaterniones [rad].

    Equivale a ``2 arccos(|q · q_ref|)``, pero no pierde precisión con ángulos
    pequeños: el arcocoseno no distingue los menores de unos 1e-8 rad.

    Parameters
    ----------
    q, reference
        Cuaterniones unitarios, con el escalar al final. ``q`` y ``-q`` son la misma
        actitud.
    """
    _check_shapes(q, reference)
    v, s = q[:, :3], q[:, 3:]
    v_ref, s_ref = reference[:, :3], reference[:, 3:]
    vector = s_ref * v - s * v_ref + np.cross(v, v_ref)
    scalar = np.sum(q * reference, axis=1)
    angles: Array = 2.0 * np.arctan2(np.linalg.norm(vector, axis=1), np.abs(scalar))
    return angles


@dataclass(frozen=True, slots=True)
class ErrorSummary:
    """Resumen de una serie de errores, en la unidad de la serie.

    Attributes
    ----------
    rms
        Raíz del promedio de los cuadrados.
    p95
        Percentil 95.
    maximum
        Error máximo.
    """

    rms: float
    p95: float
    maximum: float


def summarize(errors: Array) -> ErrorSummary:
    """Resumir una serie de errores."""
    if errors.size == 0 or not np.isfinite(errors).all():
        raise ValueError("Los errores deben ser finitos y al menos uno")
    return ErrorSummary(
        rms=float(np.sqrt(np.mean(errors**2))),
        p95=float(np.percentile(errors, 95.0)),
        maximum=float(np.max(errors)),
    )


def _check_shapes(values: Array, reference: Array) -> None:
    if values.shape != reference.shape:
        raise ValueError(
            f"Las series no son comparables: {values.shape} y {reference.shape}"
        )
