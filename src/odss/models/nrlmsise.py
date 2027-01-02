"""Atmósfera NRLMSISE-00, que depende de la actividad solar y geomagnética.

Notes
-----
Suma la densidad de cada gas, que sale de un perfil de temperatura y del equilibrio
difusivo. Sus coeficientes se ajustaron a mediciones.

Supuestos:

- la actividad solar y geomagnética no cambia durante la simulación. Se usa el Ap del
  día, y no los índices de cada 3 horas;
- solo cubre altitudes mayores a 72,5 km.

References
----------
Picone et al. (2002), *NRLMSISE-00 empirical model of the atmosphere*,
doi:10.1029/2002JA009430.
"""

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from typing import Any, NamedTuple

import erfa
import numpy as np
from numpy.polynomial import Legendre, Polynomial
from numpy.typing import NDArray

from odss.core.constants import OMEGA_EARTH
from odss.core.time import SECONDS_PER_DAY, julian_date_utc
from odss.models.atmosphere import geodetic_coordinates
from odss.models.ephemeris import sun_state

Array = NDArray[np.float64]

LOWEST_ALTITUDE = 75e3
"""Menor altitud que se calcula [m]."""

# Constantes del modelo, que trabaja en km, g y cm.
_GAS = 831.4
_ATOMIC_MASS = 1.66e-27  # [kg]
_YEAR = 1.72142e-2  # [rad/día]
_BASE = 120.0
_NODES = (110.0, 100.0, 90.0, 72.5)
_MIXING_TOP = 450.0  # Sobre esta altitud, cada gas se reparte por separado.

# Parámetros que varían con el lugar y la fecha: los de la termosfera usan una
# fórmula, y los de la temperatura entre 72,5 y 110 km, otra más simple.
_UPPER = ("pt", "ps", *(f"pd{i}" for i in range(9)))
_LOWER = ("ptl0", "ptl1", "ptl2", "ptl3", "pma8")
# Ondas de `_waves`. La siguiente a cada una es el seno del mismo ángulo.
_MEAN = 0
_DAY = 1
_HALF_DAY = 3
_THIRD_DAY = 5
_LONGITUDE = 7
_UT = 9
_UT_LONGITUDE = 11
_POWERS = np.arange(8)


class Thermosphere(NamedTuple):
    """Estado del aire en un punto.

    Attributes
    ----------
    density
        Densidad que produce arrastre [kg/m³]. Incluye el oxígeno anómalo.
    temperature
        Temperatura del aire [K].
    exospheric_temperature
        Temperatura a la que tiende a gran altitud [K].
    helium, oxygen, nitrogen_2, oxygen_2, argon, hydrogen, nitrogen, hot_oxygen
        Partículas de cada especie [1/m³]. ``hot_oxygen`` es el oxígeno anómalo.
    """

    density: float
    temperature: float
    exospheric_temperature: float
    helium: float
    oxygen: float
    nitrogen_2: float
    oxygen_2: float
    argon: float
    hydrogen: float
    nitrogen: float
    hot_oxygen: float


@dataclass(frozen=True, slots=True)
class Nrlmsise00:
    """Densidad según el lugar, la fecha, la hora y la actividad solar.

    La actividad es la misma durante toda la simulación.

    Attributes
    ----------
    f107
        Flujo solar a 10,7 cm del día anterior, sin ajustar a 1 ua [sfu].
    mean_f107
        Media de ese flujo en los 81 días centrados en la fecha [sfu].
    ap
        Índice geomagnético Ap del día.

    Notes
    -----
    Es una traducción de la versión en C de Dominik Brodowski, sin la parte inferior
    a 72,5 km ni los índices de cada 3 horas. ODSS no está afiliado al Naval Research
    Laboratory, autor del modelo.

    Las variaciones son ondas en la hora solar, la longitud y la hora UTC,
    multiplicadas por polinomios en el seno de la latitud. Los polinomios solo
    cambian con el día, así que se guardan, y una evaluación es un producto de
    matrices.
    """

    f107: float
    mean_f107: float
    ap: float

    def __post_init__(self) -> None:
        for value in (self.f107, self.mean_f107):
            if not (math.isfinite(value) and value > 0.0):
                raise ValueError("El flujo solar F10.7 debe ser positivo")
        if not (math.isfinite(self.ap) and self.ap >= 0.0):
            raise ValueError("El índice Ap no puede ser negativo")

    def field(self, t0: float, rotation: Array) -> Callable[[Array, float], float]:
        """Devolver la densidad [kg/m³] para tiempos cercanos a ``t0``.

        Parameters
        ----------
        t0
            Tiempo interno [s TT desde J2000].
        rotation
            Matriz de GCRF a ITRF en ``t0``.

        Returns
        -------
        Callable
            Función de la posición en GCRF [m] y del tiempo desde ``t0`` [s]. En ese
            tiempo gira la Tierra, pero no cambian el día del año ni el Sol. Por
            debajo de `LOWEST_ALTITUDE` devuelve la densidad de esa altitud.
        """
        year, month, day, fraction = erfa.jd2cal(*julian_date_utc(t0))
        new_year = erfa.cal2jd(year, 1, 1)[1]
        day_of_year = 1 + int(erfa.cal2jd(year, month, day)[1] - new_year)
        seconds = float(fraction) * SECONDS_PER_DAY
        sun = (rotation @ sun_state(t0)[0]).tolist()
        midnight = math.atan2(-sun[1], -sun[0])

        def density(r: Array, elapsed: float) -> float:
            x, y, z = (rotation @ r).tolist()
            latitude, altitude = geodetic_coordinates(math.hypot(x, y), z)
            longitude = math.atan2(y, x)
            return self.at(
                day_of_year,
                seconds + elapsed,
                max(altitude, LOWEST_ALTITUDE),
                latitude,
                longitude - OMEGA_EARTH * elapsed,
                longitude - midnight,
            ).density

        return density

    def at(
        self,
        day_of_year: int,
        seconds: float,
        altitude: float,
        latitude: float,
        longitude: float,
        solar_time: float,
    ) -> Thermosphere:
        """Calcular el estado del aire en un punto.

        Parameters
        ----------
        day_of_year
            Día del año, desde 1.
        seconds
            Hora UTC [s].
        altitude
            Altitud geodésica [m], desde `LOWEST_ALTITUDE`.
        latitude, longitude
            Latitud geodésica y longitud [rad].
        solar_time
            Hora solar local como ángulo [rad]: 0 es medianoche y pi, mediodía.
        """
        if altitude < LOWEST_ALTITUDE:
            raise ValueError("NRLMSISE-00 solo está disponible desde 75 km")
        z = altitude / 1e3
        data = _coefficients()
        sine = math.sin(latitude)
        waves = _waves(
            math.cos(latitude),
            solar_time,
            longitude,
            math.tau * seconds / SECONDS_PER_DAY,
        )
        polynomials = _polynomials(self, day_of_year)
        variations = (polynomials @ sine**_POWERS) @ waves
        g = dict(zip(_UPPER + _LOWER, variations.tolist(), strict=True))
        column = _column(z, latitude, g)

        pdl0, pdl1 = data["pdl0"], data["pdl1"]
        solar = 1.0 + pdl0[23] * (self.mean_f107 - 150.0)
        pdm = data["pdm2"]
        mean_mass, width = pdm[4], pdm[3] * pdl1[5]

        # Nitrógeno molecular. La proporción de los demás gases en el aire mezclado
        # se mide respecto a él.
        season = math.cos(_YEAR * (day_of_year - data["pt"][13]))
        turbopause = pdm[2] * pdl1[24] * (1.0 + pdl0[24] * sine * season)
        base = pdm[0] * data["pd2"][0] * math.exp(g["pd2"])
        nitrogen_2 = column.density(z, base, 28.0, 0.0)
        n2_mixed = 0.0
        if z <= _MIXING_TOP:
            n2_mixed = column.density(turbopause, base, 28.0 - mean_mass, -1.0)
        if z <= 160.0:
            full = column.density(z, n2_mixed, mean_mass, 0.0)
            nitrogen_2 = _combine(nitrogen_2, full, width / (mean_mass - 28.0))

        def species(item: _Species) -> float:
            """Calcular la densidad de otra especie."""
            pdm = item.boundary
            base = item.amplitude * math.exp(g[item.variation])
            n = column.density(z, base, item.mass, item.diffusion)
            if z > item.top:
                return n
            excess = item.mass - mean_mass
            mixed = column.density(pdm[2], base, excess, item.diffusion - 1.0)
            full = column.density(z, mixed, mean_mass, 0.0)
            n = _combine(n, full, -width / excess)
            if item.ratio is None:
                ratio = pdm[1] * pdl1[16] * solar
            else:
                ratio = math.log(n2_mixed * pdm[1] * item.ratio / mixed)
            first, second = item.scales
            n *= _transition(
                z, ratio, pdm[4] * item.height, pdm[5] * first, pdm[5] * second
            )
            if item.chemistry is not None:
                amount, height, scale = item.chemistry
                scale *= pdm[7]
                n *= _transition(z, pdm[3] * amount, pdm[6] * height, scale, scale)
            return n

        helium, oxygen, oxygen_2, argon, hydrogen, nitrogen = map(species, _species())
        # El oxígeno molecular también se aparta del equilibrio a gran altitud.
        pdm = data["pdm3"]
        oxygen_2 *= _transition(
            z,
            pdm[3] * pdl1[23] * solar,
            pdm[6] * pdl1[21],
            pdm[7] * pdl1[22],
            pdm[7] * pdl0[22],
        )
        base = data["pdm7"][0] * data["pd8"][0] * math.exp(g["pd8"])
        hot_oxygen = column.hot_oxygen(z, base)
        numbers = [
            1e6 * n
            for n in (
                helium,
                oxygen,
                nitrogen_2,
                oxygen_2,
                argon,
                hydrogen,
                nitrogen,
                hot_oxygen,
            )
        ]
        masses = (4.0, 16.0, 28.0, 32.0, 40.0, 1.0, 14.0, 16.0)
        total = sum(mass * n for mass, n in zip(masses, numbers, strict=True))
        return Thermosphere(
            _ATOMIC_MASS * total, column.temperature(z), column.exospheric, *numbers
        )


class _Species(NamedTuple):
    """Datos de una especie.

    ``amplitude`` es la densidad media a 120 km [1/cm³]. ``ratio``, ``height`` y
    ``scales`` corrigen la proporción en el aire mezclado, y ``chemistry``, las
    reacciones químicas. ``top`` es la altitud hasta la que se aplican [km].
    """

    boundary: tuple[float, ...]
    variation: str
    amplitude: float
    mass: float
    diffusion: float
    top: float
    ratio: float | None
    height: float
    scales: tuple[float, float]
    chemistry: tuple[float, float, float] | None = None


class _Column:
    """Temperatura y densidad en la vertical de un punto, con altitudes en km.

    Sobre ``top``, la temperatura crece hacia la exosférica. Por debajo, su inversa
    es un trazador cúbico.
    """

    def __init__(
        self,
        latitude: float,
        exospheric: float,
        base: float,
        gradient: float,
        nodes: Sequence[float],
        end_gradient: float,
    ) -> None:
        wave = math.cos(2.0 * latitude)
        self._surface_gravity = 980.616 * (1.0 - 0.0026373 * wave)
        self._radius = 2e-5 * self._surface_gravity / (3.085462e-6 + 2.27e-9 * wave)
        self.exospheric = exospheric
        self._base = base
        self._slope = gradient / (exospheric - base)
        self._top = _coefficients()["pdl1"][15]
        self._nodes = nodes
        self._end_gradient = end_gradient
        self._spline: _Spline | None = None
        self._levels: dict[float, tuple[float, float]] = {}

    def _height(self, z: float, origin: float) -> float:
        """Calcular la altura geopotencial respecto a otra altitud [km]."""
        radius = self._radius
        return (z - origin) * (radius + origin) / (radius + z)

    def _gravity(self, z: float) -> float:
        return self._surface_gravity / (1.0 + z / self._radius) ** 2

    def _upper_temperature(self, z: float) -> float:
        decay = math.exp(-self._slope * self._height(z, _BASE))
        return self.exospheric - (self.exospheric - self._base) * decay

    def _lower(self, z: float) -> tuple[float, float]:
        """Calcular la temperatura y la integral de su inversa desde ``top``."""
        top, radius = self._top, self._radius
        bottom = _NODES[-1]
        depth = self._height(bottom, top)
        if self._spline is None:
            start = self._upper_temperature(top)
            slope = (
                (self.exospheric - start)
                * self._slope
                * ((radius + _BASE) / (radius + top)) ** 2
            )
            end = self._nodes[-1]
            self._spline = _Spline(
                [0.0, *(self._height(node, top) / depth for node in _NODES)],
                [1.0 / start, *(1.0 / value for value in self._nodes)],
                -slope / start**2 * depth,
                -self._end_gradient
                / end**2
                * depth
                * ((radius + bottom) / (radius + top)) ** 2,
            )
        inverse, integral = self._spline.at(self._height(z, top) / depth)
        return 1.0 / inverse, depth * integral

    def temperature(self, z: float) -> float:
        """Calcular la temperatura del aire [K]."""
        return self._lower(z)[0] if z < self._top else self._upper_temperature(z)

    def density(self, z: float, base: float, mass: float, diffusion: float) -> float:
        """Calcular la densidad de un gas a partir de la que tiene a 120 km."""
        if z not in self._levels:
            self._levels[z] = self._level(z)
        ratio, weight = self._levels[z]
        return base * math.exp((1.0 + diffusion) * ratio - mass * weight)

    def _level(self, z: float) -> tuple[float, float]:
        """Calcular lo que necesita `density` y no depende del gas.

        Son el logaritmo del cociente entre la temperatura a 120 km y la de ``z``, y
        el peso del aire entre ambas altitudes, por unidad de masa molecular.
        """
        upper = max(z, self._top)
        t = self._upper_temperature(upper)
        ratio = math.log(self._base / t)
        scale = self._slope * self.exospheric * _GAS / self._gravity(_BASE)
        weight = (self._slope * self._height(upper, _BASE) - ratio) / scale
        if z < self._top:
            below, integral = self._lower(z)
            ratio += math.log(t / below)
            weight += self._gravity(self._top) * integral / _GAS
        return ratio, weight

    def hot_oxygen(self, z: float, base: float) -> float:
        """Calcular la densidad del oxígeno anómalo, con su propia temperatura."""
        if z < self._top:
            return 0.0  # La fórmula da menos de 1e-35 partículas por cm³.
        data = _coefficients()
        pdm = data["pdm7"]
        temperature = pdm[9] * data["pdl0"][6]
        weight = 16.0 / (_GAS * temperature)
        center, scale = pdm[4], pdm[5]
        falloff = math.exp(-(z - center) / scale) - 1.0
        return base * math.exp(
            -weight * self._gravity(_BASE) * self._height(z, _BASE)
            - scale * weight * self._gravity(center) * falloff
        )


class _Spline:
    """Trazador cúbico con las pendientes de los extremos dadas."""

    def __init__(
        self, x: Sequence[float], y: Sequence[float], first: float, last: float
    ) -> None:
        n = len(x)
        h = [b - a for a, b in zip(x, x[1:], strict=False)]
        d = [(b - a) / c for a, b, c in zip(y, y[1:], h, strict=False)]
        # Sistema tridiagonal para las segundas derivadas.
        rights = [
            d[0] - first,
            *(d[i] - d[i - 1] for i in range(1, n - 1)),
            last - d[-1],
        ]
        diagonals = [h[0], *(h[i - 1] + h[i] for i in range(1, n - 1)), h[-1]]
        upper, right = [0.0], [0.0]
        for i in range(n):
            left = h[i - 1] / 6.0 if i else 0.0
            pivot = diagonals[i] / 3.0 - left * upper[-1]
            right.append((rights[i] - left * right[-1]) / pivot)
            upper.append(h[i] / 6.0 / pivot if i < n - 1 else 0.0)
        curvature = [0.0] * (n + 1)
        for i in reversed(range(n)):
            curvature[i] = right[i + 1] - upper[i + 1] * curvature[i + 1]
        self._x, self._y, self._h, self._curvature = x, y, h, curvature

    def at(self, x: float) -> tuple[float, float]:
        """Calcular el valor y la integral desde el primer nodo."""
        integral = 0.0
        last = len(self._h) - 1
        for i, h in enumerate(self._h):
            y0, y1 = self._y[i], self._y[i + 1]
            m0, m1 = self._curvature[i], self._curvature[i + 1]
            inside = x <= self._x[i + 1] or i == last
            b = (x - self._x[i]) / h if inside else 1.0
            a = 1.0 - b
            a2, b2 = a * a, b * b
            integral += h * (
                (1.0 - a2) * y0 / 2.0
                + b2 * y1 / 2.0
                + h
                * h
                / 6.0
                * (
                    (a2 / 2.0 - (1.0 + a2 * a2) / 4.0) * m0
                    + (b2 * b2 / 4.0 - b2 / 2.0) * m1
                )
            )
            if inside:
                break
        curved = (a * a2 - a) * m0 + (b * b2 - b) * m1
        return a * y0 + b * y1 + curved * h * h / 6.0, integral


def _column(z: float, latitude: float, g: dict[str, float]) -> _Column:
    """Preparar la columna de aire a partir de las variaciones."""
    data = _coefficients()
    ptm = data["ptm"]
    # Las variaciones que no influyen a la altitud pedida se omiten, como en el
    # modelo original.
    high = g["pt"] if z > data["pdl1"][15] else 0.0
    low = [g[name] if z < 300.0 else 0.0 for name in _LOWER]
    means = [
        ptm[k] * data[name][0] for k, name in zip((6, 2, 7, 4), _LOWER, strict=False)
    ]
    nodes = [mean / (1.0 - v) for mean, v in zip(means, low, strict=False)]
    return _Column(
        latitude,
        exospheric=ptm[0] * data["pt"][0] * (1.0 + high),
        base=ptm[1] * data["pd3"][0] * (1.0 + g["pd3"]),
        gradient=ptm[3] * data["ps"][0] * (1.0 + g["ps"]),
        nodes=nodes,
        end_gradient=ptm[8]
        * data["pma8"][0]
        * (1.0 + low[4])
        * (nodes[3] / means[3]) ** 2,
    )


def _combine(diffusive: float, mixed: float, exponent: float) -> float:
    """Unir la densidad en equilibrio difusivo con la del aire mezclado."""
    ratio = exponent * math.log(mixed / diffusive)
    if ratio < -10.0:
        return diffusive
    if ratio > 10.0:
        return mixed
    return float(diffusive * (1.0 + math.exp(ratio)) ** (1.0 / exponent))


def _transition(
    z: float, amount: float, height: float, first: float, second: float
) -> float:
    """Calcular un factor que pasa de ``exp(amount)`` a 1 alrededor de una altitud."""
    a, b = (z - height) / first, (z - height) / second
    if max(a, b) > 70.0:
        return 1.0
    return math.exp(amount / (1.0 + 0.5 * (math.exp(a) + math.exp(b))))


def _waves(cosine: float, solar_time: float, longitude: float, ut: float) -> Array:
    """Calcular las ondas, con la potencia del coseno de la latitud de cada una."""
    values = [1.0]
    for factor, angle in (
        (cosine, solar_time),
        (cosine**2, 2.0 * solar_time),
        (cosine**3, 3.0 * solar_time),
        (cosine, longitude),
        (1.0, ut),
        (cosine**2, ut + 2.0 * longitude),
    ):
        values += [factor * math.cos(angle), factor * math.sin(angle)]
    return np.array(values)


@lru_cache(maxsize=1)
def _coefficients() -> dict[str, tuple[float, ...]]:
    """Leer los coeficientes del modelo."""
    path = files("odss.core") / "data" / "nrlmsise00.txt"
    tables: dict[str, list[float]] = {}
    for line in path.read_text("utf-8").splitlines():
        if line.startswith("["):
            values = tables.setdefault(line[1:-1], [])
        elif not line.startswith("#"):
            values.extend(map(float, line.split()))
    return {name: tuple(values) for name, values in tables.items()}


@lru_cache(maxsize=1)
def _species() -> tuple[_Species, ...]:
    """Reunir los datos de He, O, O2, Ar, H y N, en ese orden."""
    data = _coefficients()
    low, high = data["pdl0"], data["pdl1"]

    def item(k: int, variation: str, mass: float, *others: Any) -> _Species:
        boundary = data[f"pdm{k}"]
        amplitude = boundary[0] * data[variation][0]
        return _Species(boundary, variation, amplitude, mass, *others)

    return (
        item(0, "pd0", 4.0, -0.38, 200.0, 1.0, high[0], (high[1],) * 2),
        item(
            1,
            "pd1",
            16.0,
            0.0,
            300.0,
            None,
            high[2],
            (high[3], high[4]),
            (high[14], high[12], high[13]),
        ),
        item(3, "pd4", 32.0, 0.0, 250.0, 1.0, high[6], (high[7],) * 2),
        item(4, "pd5", 40.0, 0.17, 240.0, 1.0, high[8], (high[9],) * 2),
        item(
            5,
            "pd6",
            1.0,
            -0.38,
            320.0,
            abs(high[17]),
            high[10],
            (high[11],) * 2,
            (high[20], high[18], high[19]),
        ),
        item(
            6,
            "pd7",
            14.0,
            0.0,
            450.0,
            abs(low[2]),
            low[0],
            (low[1],) * 2,
            (low[5], low[3], low[4]),
        ),
    )


@lru_cache(maxsize=8)
def _polynomials(model: Nrlmsise00, day: int) -> Array:
    """Preparar los polinomios de cada parámetro, onda y potencia del seno."""
    data = _coefficients()
    # En la atmósfera baja, el modelo usa el efecto de Ap calculado para ``pd3``.
    ap = _magnetic(data["pd3"], model.ap)
    rows = [_upper_variation(data[name], model, day) for name in _UPPER]
    rows += [_lower_variation(data[name], model, day, ap) for name in _LOWER]
    result: Array = np.array(rows)
    result.setflags(write=False)
    return result


class _Variation:
    """Suma de ondas multiplicadas por funciones de Legendre."""

    def __init__(self) -> None:
        self.values = np.zeros((13, len(_POWERS)))

    def add(
        self, wave: int, order: int, terms: dict[int, float], factor: float = 1.0
    ) -> None:
        """Sumar a una onda los términos de varios grados."""
        for degree, value in terms.items():
            polynomial = _legendre(degree, order)
            self.values[wave, : len(polynomial)] += factor * value * polynomial

    def add_phase(
        self,
        wave: int,
        order: int,
        terms: dict[int, float],
        phase: float,
        modulation: Sequence[float] = (1.0,),
    ) -> None:
        """Sumar ``cos(x - phase)`` por un polinomio en el seno de la latitud."""
        for k, trigonometric in enumerate((math.cos(phase), math.sin(phase))):
            for degree, value in terms.items():
                polynomial = np.convolve(_legendre(degree, order), modulation)
                self.values[wave + k, : len(polynomial)] += (
                    trigonometric * value * polynomial
                )


@lru_cache(maxsize=32)
def _legendre(degree: int, order: int) -> Array:
    """Calcular una función asociada de Legendre, sin la potencia del coseno."""
    polynomial = Legendre.basis(degree).convert(kind=Polynomial)
    if order:
        polynomial = polynomial.deriv(order)
    return np.asarray(polynomial.coef, dtype=np.float64)


def _magnetic(p: Sequence[float], ap: float) -> float:
    """Calcular el efecto del índice Ap, que se atenúa en las tormentas."""
    excess, rate = ap - 4.0, p[43]
    return excess + (p[44] - 1.0) * (excess + math.expm1(-rate * excess) / rate)


def _upper_variation(p: Sequence[float], model: Nrlmsise00, day: int) -> Array:
    """Preparar las variaciones de un parámetro de la termosfera.

    Los índices de ``p`` son los del código original.
    """
    change = model.f107 - model.mean_f107
    mean = model.mean_f107 - 150.0
    ap = _magnetic(p, model.ap)
    annual = math.cos(_YEAR * (day - p[13]))
    semiannual = math.cos(2.0 * _YEAR * (day - p[17]))
    daily = p[19] * change + p[20] * change**2
    f1 = 1.0 + p[47] * mean + daily
    f2 = 1.0 + p[49] * mean + daily
    result = _Variation()

    constant = (
        p[19] * change * (1.0 + p[59] * mean)
        + p[20] * change**2
        + p[21] * mean
        + p[29] * mean**2
        + p[18] * math.cos(_YEAR * (day - p[31]))
        + p[15] * semiannual
        + ap * p[32]
    )
    zonal = {
        0: constant,
        1: p[26]
        + f1 * p[9] * annual
        + p[37] * math.cos(2.0 * _YEAR * (day - p[38]))
        + ap * p[100] * annual,
        2: p[1] + p[14] * mean + p[16] * semiannual + ap * p[45],
        3: (f1 * p[10] + ap * p[101]) * annual,
        4: p[2] + ap * p[34],
        5: ap * p[102] * annual,
        6: p[22],
    }
    result.add(_MEAN, 0, zonal)

    day_terms = (
        {1: p[3], 2: p[11] * annual, 3: p[4], 5: p[27]},
        {1: p[6], 2: p[12] * annual, 3: p[7], 5: p[28]},
    )
    half_day_terms = (
        {2: p[5], 3: p[23] * annual, 4: p[41], 5: p[35] * annual},
        {2: p[8], 3: p[33] * annual, 4: p[42], 5: p[36] * annual},
    )
    third_day_terms = (
        {3: p[40], 4: p[94] * annual, 6: p[48] * annual},
        {3: p[39], 4: p[93] * annual, 6: p[46] * annual},
    )
    for k in range(2):
        result.add(_DAY + k, 1, day_terms[k], f2)
        result.add(_HALF_DAY + k, 2, half_day_terms[k], f2)
        result.add(_THIRD_DAY + k, 3, third_day_terms[k], f2)
    hour = math.tau / 24.0
    result.add_phase(
        _DAY, 1, {1: ap * p[121], 3: ap * p[122], 5: ap * p[123]}, hour * p[124]
    )

    longitude_factor = 1.0 + p[80] * mean
    for k, (even, odd, seasonal) in enumerate(((64, 103, 109), (90, 106, 112))):
        terms = {2 * i + 2: p[even + i] for i in range(3)}
        terms |= {2 * i + 1: p[odd + i] + p[seasonal + i] * annual for i in range(3)}
        result.add(_LONGITUDE + k, 1, terms, longitude_factor)
    storm = [1.0, p[120]]
    terms = {2 * i + 2: ap * p[60 + i] for i in range(3)}
    result.add_phase(_LONGITUDE, 1, terms, math.radians(p[63]), storm)
    terms = {2 * i + 1: ap * p[115 + i] * annual for i in range(3)}
    result.add_phase(_LONGITUDE, 1, terms, math.radians(p[118]))

    second = math.tau / SECONDS_PER_DAY
    universal = np.convolve([1.0, p[95]], [1.0, p[119] * annual])
    terms = {2 * i + 1: p[68 + i] * (1.0 + p[81] * mean) for i in range(3)}
    result.add_phase(_UT, 0, terms, second * p[71], universal.tolist())
    terms = {2 * i + 1: ap * p[83 + i] for i in range(3)}
    result.add_phase(_UT, 0, terms, second * p[75])
    terms = {2 * i + 3: p[76 + i] * (1.0 + p[137] * mean) for i in range(3)}
    result.add_phase(_UT_LONGITUDE, 2, terms, second * p[79])
    return result.values


def _lower_variation(
    p: Sequence[float], model: Nrlmsise00, day: int, ap: float
) -> Array:
    """Preparar las variaciones de un parámetro de la parte baja."""
    annual = math.cos(_YEAR * (day - p[13]))
    symmetric = math.cos(_YEAR * (day - p[31]))
    semiannual = math.cos(2.0 * _YEAR * (day - p[17]))
    result = _Variation()
    zonal = {
        0: p[21] * (model.mean_f107 - 150.0)
        + p[18] * symmetric
        + p[15] * semiannual
        + ap * p[32],
        1: p[26] + p[9] * annual + p[37] * math.cos(2.0 * _YEAR * (day - p[38])),
        2: p[1] + p[47] * symmetric + p[16] * semiannual + ap * p[45],
        3: p[14] + p[10] * annual,
        4: p[2] + p[29] * symmetric + p[30] * semiannual,
        5: p[59] + p[20] * annual,
        6: p[22],
    }
    result.add(_MEAN, 0, zonal)
    day_terms = (
        {1: p[3], 2: p[11] * annual, 3: p[4]},
        {1: p[6], 2: p[12] * annual, 3: p[7]},
    )
    half_day_terms = (
        {2: p[5], 3: p[23] * annual, 4: p[41], 5: p[35] * annual},
        {2: p[8], 3: p[33] * annual, 4: p[42], 5: p[36] * annual},
    )
    for k, third in enumerate((p[40], p[39])):
        result.add(_DAY + k, 1, day_terms[k])
        result.add(_HALF_DAY + k, 2, half_day_terms[k])
        result.add(_THIRD_DAY + k, 3, {3: third})
    modulation = [
        1.0
        + p[83] * math.cos(_YEAR * (day - p[84]))
        + p[87] * math.cos(2.0 * _YEAR * (day - p[88])),
        p[80] * math.cos(_YEAR * (day - p[81]))
        + p[85] * math.cos(2.0 * _YEAR * (day - p[86])),
    ]
    for k, (even, odd) in enumerate(((64, 74), (90, 77))):
        terms = {2 * i + 2: p[even + i] for i in range(3)}
        terms |= {2 * i + 1: p[odd + i] for i in range(3)}
        result.add_phase(_LONGITUDE + k, 1, terms, 0.0, modulation)
    return result.values
