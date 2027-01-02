"""Integradores numéricos de ecuaciones diferenciales ordinarias.

Los dos integradores comparten la misma interfaz, así que se pueden intercambiar
en la configuración. RK4 es predecible y sirve para pruebas; DOP853 ajusta su
paso y es el integrador de las simulaciones.

Notes
-----
RK4 avanza con ``y + h/6 (k1 + 2 k2 + 2 k3 + k4)``. DOP853 combina 12 evaluaciones por
paso y estima su error para elegir el siguiente.

Supuestos:

- la derivada no tiene saltos dentro de un intervalo: los comandos, los modos y la
  sombra solo cambian entre intervalos.

References
----------
- Hairer, Nørsett y Wanner (1993), *Solving Ordinary Differential Equations I*,
  capítulo II.
- Virtanen et al. (2020), *SciPy 1.0*, doi:10.1038/s41592-019-0686-2.
"""

import math
from collections.abc import Callable
from dataclasses import dataclass
from operator import lt
from typing import Protocol

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import integrate as scipy_integrate

Array = NDArray[np.float64]
Derivative = Callable[[float, Array], Array]
"""Función ``f(t, y)`` que devuelve ``dy/dt``."""


class IntegrationError(RuntimeError):
    """La integración no pudo continuar."""


class Integrator(Protocol):
    """Interfaz común de los integradores."""

    def integrate(
        self, f: Derivative, t0: float, y0: ArrayLike, times: ArrayLike
    ) -> Array:
        """Integrar desde ``t0`` y devolver una fila de estado por cada tiempo.

        Parameters
        ----------
        f
            Derivada del estado. Debe ser una función pura.
        t0, y0
            Tiempo y estado iniciales.
        times
            Tiempos de salida, estrictamente crecientes y posteriores a ``t0``.
        """
        ...


@dataclass(frozen=True, slots=True)
class RK4:
    """Runge-Kutta clásico de orden 4 y paso fijo.

    Attributes
    ----------
    step
        Paso máximo [s]. Cada intervalo entre salidas se divide en pasos iguales
        que no lo superan, para llegar exactamente a cada tiempo de salida.
    """

    step: float

    def __post_init__(self) -> None:
        if not (math.isfinite(self.step) and self.step > 0.0):
            raise ValueError("El paso debe ser finito y positivo")

    def integrate(
        self, f: Derivative, t0: float, y0: ArrayLike, times: ArrayLike
    ) -> Array:
        """Integrar; ver `Integrator.integrate`."""
        y, outputs = _validate(t0, y0, times)
        f = _checked(f)
        result = np.empty((len(outputs), len(y)))
        start = t0
        for row, end in enumerate(outputs):
            count = math.ceil((end - start) / self.step)
            h = (end - start) / count
            for i in range(count):
                t = start + i * h
                k1 = f(t, y)
                k2 = f(t + h / 2, y + h / 2 * k1)
                k3 = f(t + h / 2, y + h / 2 * k2)
                k4 = f(t + h, y + h * k3)
                y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            result[row] = y
            start = end
        return result


@dataclass(frozen=True, slots=True)
class DOP853:
    """Dormand-Prince de orden 8 y paso adaptativo, implementado por SciPy.

    Las salidas se interpolan dentro de cada paso, así que pedir más tiempos de
    salida no cambia los pasos ni el resultado. La interpolación añade un error
    pequeño: en una órbita circular con ``rtol=1e-10``, la energía varía 2.4e-10
    en las salidas y 6e-11 en los pasos.

    Attributes
    ----------
    rtol, atol
        Tolerancias relativa y absoluta. Limitan el error estimado de cada paso,
        no el error acumulado. ``atol`` puede ser un valor por componente.
    first_step
        Primer paso que se intenta [s], limitado al intervalo por integrar. Si es
        demasiado grande se rechaza y se reduce, así que no afecta la precisión.
        Conviene fijarlo al intervalo de control: sin él, cada intervalo gasta
        evaluaciones en buscar un paso inicial. Por defecto lo estima SciPy.
    """

    rtol: float
    atol: float | tuple[float, ...]
    first_step: float | None = None

    def __post_init__(self) -> None:
        # SciPy aumenta en silencio las tolerancias relativas menores a esta.
        minimum = 100 * np.finfo(float).eps
        if not minimum <= self.rtol < 1.0:
            raise ValueError(f"rtol debe estar entre {minimum:.1e} y 1")
        atol = np.asarray(self.atol)
        if not (np.isfinite(atol).all() and (atol > 0.0).all()):
            raise ValueError("atol debe ser finita y positiva")
        if self.first_step is not None and not 0.0 < self.first_step < math.inf:
            raise ValueError("first_step debe ser finito y positivo")

    def integrate(
        self, f: Derivative, t0: float, y0: ArrayLike, times: ArrayLike
    ) -> Array:
        """Integrar; ver `Integrator.integrate`."""
        y, outputs = _validate(t0, y0, times)
        first_step = self.first_step
        if first_step is not None:
            first_step = min(first_step, outputs[-1] - t0)
        solver = scipy_integrate.DOP853(
            _checked(f),
            t0,
            y,
            outputs[-1],
            rtol=self.rtol,
            atol=self.atol,
            first_step=first_step,
        )
        result = np.empty((len(outputs), len(y)))
        row = 0
        while row < len(outputs):
            message = solver.step()
            if solver.status == "failed":
                raise IntegrationError(f"DOP853 falló en t = {solver.t} s: {message}")
            end = int(np.searchsorted(outputs, solver.t, side="right"))
            # El final del paso ya se conoce: interpolarlo costaría evaluaciones.
            if end > row and outputs[end - 1] == solver.t:
                result[end - 1] = solver.y
                inside = end - 1
            else:
                inside = end
            if inside > row:
                result[row:inside] = solver.dense_output()(outputs[row:inside]).T
            row = end
        return result


def _validate(t0: float, y0: ArrayLike, times: ArrayLike) -> tuple[Array, Array]:
    y = np.array(y0, dtype=np.float64)
    if y.ndim != 1 or not np.isfinite(y).all():
        raise ValueError("El estado inicial debe ser un vector finito")
    outputs = np.array(times, dtype=np.float64)
    if outputs.ndim != 1 or len(outputs) == 0:
        raise ValueError("Se necesita al menos un tiempo de salida")
    limits = [t0, *outputs.tolist()]
    if not (all(map(math.isfinite, limits)) and all(map(lt, limits, limits[1:]))):
        raise ValueError("Los tiempos deben ser finitos, crecientes y mayores que t0")
    return y, outputs


def _checked(f: Derivative) -> Derivative:
    """Detener la integración si la derivada deja de ser finita."""

    def checked(t: float, y: Array) -> Array:
        dy = np.asarray(f(t, y), dtype=np.float64)
        # En vectores tan cortos, esto es más rápido que NumPy.
        if not all(map(math.isfinite, dy.ravel().tolist())):
            raise IntegrationError(f"La derivada no es finita en t = {t} s")
        return dy

    return checked
