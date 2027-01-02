"""Términos de la gravedad terrestre que completan a J2, con los coeficientes EGM96.

Notes
-----
``U = (μ/r) Σ (R/r)ⁿ Pₙₘ(sen φ) (Cₙₘ cos mλ + Sₙₘ sen mλ)``. ``P``, ``C`` y ``S``
tienen normalización completa. La aceleración es el gradiente de ``U`` en los ejes de
la Tierra.

Supuestos:

- los coeficientes son constantes: se omiten las mareas y los cambios lentos de la
  gravedad;
- los grados mayores que `MAX_DEGREE` se omiten;
- en cada intervalo, la Tierra gira con velocidad constante alrededor de un polo fijo.

References
----------
- Montenbruck y Gill (2000), *Satellite Orbits*, capítulo 3.
- Lemoine et al. (1998), EGM96, NASA/TP-1998-206861.
"""

import math
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from typing import NamedTuple

import numpy as np
from numpy.polynomial import Legendre, Polynomial
from numpy.typing import NDArray

from odss.core.constants import OMEGA_EARTH

Array = NDArray[np.float64]

MAX_DEGREE = 20
"""Mayor grado incluido en ODSS."""

MODEL_MU = 3.986004415e14
"""Parámetro gravitacional de EGM96 [m³/s²]."""

MODEL_RADIUS = 6_378_136.3
"""Radio de referencia de EGM96 [m]."""


class Coefficient(NamedTuple):
    """Término de grado ``n`` y orden ``m``, con normalización completa."""

    n: int
    m: int
    c: float
    s: float


@dataclass(frozen=True, slots=True)
class Geopotential:
    """Gravedad terrestre de grado 2 a ``degree``, sin J2.

    J2 no se incluye porque lo calcula `odss.models.gravity.j2_gravity`.

    Attributes
    ----------
    degree
        Grado y orden máximos, de 2 a `MAX_DEGREE`.

    Notes
    -----
    Cada función de Legendre se guarda como un polinomio en z/r, multiplicado por
    sus coeficientes. Así, una evaluación son unos pocos productos de matrices. Con
    grados mucho mayores que 20, esos polinomios perderían precisión.
    """

    degree: int

    def __post_init__(self) -> None:
        if not 2 <= self.degree <= MAX_DEGREE:
            raise ValueError(f"El grado debe estar entre 2 y {MAX_DEGREE}")

    def acceleration(self, r: Array, rotation: Array, elapsed: float = 0.0) -> Array:
        """Calcular la aceleración en GCRF [m/s²].

        Parameters
        ----------
        r
            Posición en GCRF [m].
        rotation
            Matriz de GCRF a ITRF en un instante cercano.
        elapsed
            Tiempo desde ese instante [s]. Se supone que la Tierra gira alrededor del
            eje Z de ITRF. Por el movimiento del polo, el error es de 7e-8 rad en
            10 min.
        """
        angle = OMEGA_EARTH * elapsed
        cosine, sine = math.cos(angle), math.sin(angle)
        x, y, z = (rotation @ r).tolist()
        fixed = self.fixed_acceleration(
            np.array([cosine * x + sine * y, cosine * y - sine * x, z])
        )
        x, y, z = fixed.tolist()
        acceleration: Array = (
            np.array([cosine * x - sine * y, sine * x + cosine * y, z]) @ rotation
        )
        return acceleration

    def fixed_acceleration(self, r: Array) -> Array:
        """Calcular la aceleración en ITRF [m/s²], con la posición en ITRF [m]."""
        size = self.degree + 1
        x, y, z = r.tolist()
        distance = math.sqrt(x * x + y * y + z * z)
        a, b, u = x / distance, y / distance, z / distance
        k = np.arange(size)
        # Suma de los grados: queda un polinomio en u por cada orden m.
        ratio = (MODEL_RADIUS / distance) ** k[2:]
        by_order = (ratio @ _terms(self.degree)).reshape(2, 2, size, size)
        real, imaginary = by_order
        polynomials = real + 1j * imaginary
        powers = u**k
        slopes = np.concatenate(([0.0], k[1:] * powers[:-1]))
        sums = polynomials @ powers
        # El término de orden m varía con la longitud como (a + ib)^m.
        longitude = complex(a, b) ** k
        derivative = np.concatenate(([0.0], k[1:] * longitude[:-1]))
        equatorial = complex(derivative @ sums[0])
        axial = float((longitude @ (polynomials[0] @ slopes)).real)
        radial = (
            -float((longitude @ sums[1]).real)
            - (equatorial * complex(a, b)).real
            - u * axial
        )
        factor = MODEL_MU / (distance * distance)
        acceleration: Array = factor * np.array(
            [
                radial * a + equatorial.real,
                radial * b - equatorial.imag,
                radial * u + axial,
            ]
        )
        return acceleration


@lru_cache(maxsize=1)
def coefficients() -> tuple[Coefficient, ...]:
    """Leer los coeficientes EGM96 incluidos en ODSS."""
    path = files("odss.core") / "data" / "egm96_20.txt"
    rows = (line.split() for line in path.read_text("utf-8").splitlines())
    return tuple(
        Coefficient(int(n), int(m), float(c), float(s))
        for n, m, c, s in (row for row in rows if row[0] != "#")
    )


@lru_cache(maxsize=8)
def _terms(degree: int) -> Array:
    """Preparar los polinomios en u de cada término, con su coeficiente.

    Las filas son los grados. Cada fila contiene la parte real y la imaginaria, el
    término y el término por ``n + 1``, el orden y la potencia de u.
    """
    size = degree + 1
    terms = np.zeros((size, 2, 2, size, size))
    for n, m, c, s in coefficients():
        if n > degree or (n, m) == (2, 0):
            continue
        norm = math.sqrt(
            (2 if m else 1)
            * (2 * n + 1)
            * math.factorial(n - m)
            / math.factorial(n + m)
        )
        legendre = Legendre.basis(n).convert(kind=Polynomial)
        polynomial = legendre.deriv(m) if m else legendre
        values = norm * np.asarray(polynomial.coef, dtype=np.float64)
        for part, value in enumerate((c, -s)):
            terms[n, part, 0, m, : len(values)] = value * values
            terms[n, part, 1, m, : len(values)] = (n + 1) * value * values
    result: Array = terms[2:].reshape(degree - 1, -1)
    result.setflags(write=False)
    return result
