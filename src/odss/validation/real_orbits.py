"""Comparación con las órbitas medidas de CubeSats reales (VAL-ORB-05).

Los datos no están en el repositorio, por su licencia. `tools/compare_real_orbits.py`
indica cómo obtenerlos.
"""

import math
import platform
import tarfile
from collections.abc import Callable, Iterable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from datetime import UTC, datetime, timedelta
from functools import partial
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import least_squares

from odss.core.bus import Bus
from odss.core.constants import MU_EARTH, R_EARTH
from odss.core.eop import bundled_eop
from odss.core.frames import itrf_to_gcrf_state
from odss.core.integrators import DOP853
from odss.core.messages import OrbitState
from odss.core.scheduler import Simulation
from odss.io.reports import Chart, Criterion, Report, Series, Table, format_number
from odss.models.drag import Drag
from odss.models.orbit import OrbitDynamics
from odss.models.srp import SolarPressure

Array = NDArray[np.float64]

PLANE_LIMIT = 1000.0
"""Separación máxima de los planos orbitales en 24 h [m].

Es el límite de VAL-ORB-02. Se fijó antes de descargar los datos.
"""

ALTITUDES = (400e3, 600e3)
"""Altitudes que se comparan [m]: las de REQ-ORB-003."""

TYPICAL_BALLISTIC = 4.0 / (2.2 * 0.039)
"""Coeficiente balístico de los escenarios ``mision_*.toml`` [kg/m²]."""

_TYPICAL_AREA_TO_MASS = 0.039 / 4.0
_STEP = 60.0
_GPS_TO_TT = 51.184


@dataclass(frozen=True, slots=True, eq=False)
class Arc:
    """Tramo de una órbita medida: tiempos TT desde J2000 [s] y estados en GCRF."""

    t: Array
    states: Array


@dataclass(frozen=True, slots=True, eq=False)
class RealOrbit:
    """Órbita medida de un satélite.

    Attributes
    ----------
    source, name
        Fuente y nombre del satélite.
    arcs
        Tramos, en orden. ODSS parte del primer estado del primero.
    ballistic
        Masa entre área y coeficiente de arrastre [kg/m²].
    """

    source: str
    name: str
    arcs: tuple[Arc, ...]
    ballistic: float

    @property
    def altitude(self) -> float:
        """Altitud media del primer tramo, a partir de su energía [m]."""
        states = self.arcs[0].states
        r = np.linalg.norm(states[:, :3], axis=1)
        v2 = np.sum(states[:, 3:] ** 2, axis=1)
        return float(np.mean(1.0 / (2.0 / r - v2 / MU_EARTH))) - R_EARTH

    @property
    def inclination(self) -> float:
        """Inclinación inicial en GCRF [rad]."""
        h = np.cross(self.arcs[0].states[0, :3], self.arcs[0].states[0, 3:])
        return math.acos(h[2] / float(np.linalg.norm(h)))


@dataclass(frozen=True, slots=True, eq=False)
class RealComparison:
    """Diferencia entre ODSS y una órbita medida.

    Attributes
    ----------
    orbit
        Órbita medida.
    t
        Tiempo desde el estado inicial [s].
    plane
        Separación de los dos planos orbitales a la distancia del satélite [m].
    difference
        Posición de ODSS menos la medida: radial, a lo largo de la órbita y
        perpendicular al plano [m].
    fitted
        Distancia a la posición medida si ODSS parte del estado que mejor se ajusta
        al primer tramo [m], o ``None`` si el tramo tiene un solo estado.
    """

    orbit: RealOrbit
    t: Array
    plane: Array
    difference: Array
    fitted: Array | None

    @property
    def distance(self) -> Array:
        """Distancia entre las dos posiciones [m]."""
        distance: Array = np.linalg.norm(self.difference, axis=1)
        return distance


def parse_sp3(text: str) -> Arc:
    """Leer un tramo en formato SP3-c, con velocidades, y convertirlo a GCRF.

    El marco IGS08 se toma como ITRF: difieren en centímetros.

    Raises
    ------
    ValueError
        Si el archivo no usa tiempo GPS o no incluye velocidades.
    """
    lines = text.splitlines()
    if not lines or not lines[0].startswith("#cV"):
        raise ValueError("El archivo no es SP3-c con velocidades")
    if next(x for x in lines if x.startswith("%c"))[9:12] != "GPS":
        raise ValueError("El archivo SP3 no usa tiempo GPS")
    eop = bundled_eop()
    times, states = [], []
    for k, line in enumerate(lines):
        if not line.startswith("*"):
            continue
        *date, seconds = line[1:].split()
        year, month, day, hour, minute = map(int, date)
        start = datetime(year, month, day, hour, minute, tzinfo=UTC)
        t = _tt_from_gps(start + timedelta(seconds=float(seconds)))
        r, v = (
            np.array([float(row[4 + 14 * j : 18 + 14 * j]) for j in range(3)])
            for row in lines[k + 1 : k + 3]
        )
        # El formato usa kilómetros y decímetros por segundo.
        state = itrf_to_gcrf_state(t, eop.at(t), 1e3 * r, 0.1 * v)
        times.append(t)
        states.append(np.concatenate(state))
    return Arc(np.array(times), np.array(states))


def read_spire(path: Path) -> list[RealOrbit]:
    """Leer el archivo diario ``leoOrb`` de UCAR, con un tramo por cada SP3."""
    arcs: dict[str, list[Arc]] = {}
    with tarfile.open(path) as archive:
        for member in archive:
            content = archive.extractfile(member)
            if content is not None:
                satellite = member.name.rpartition("/")[2].split(".")[2]
                arc = parse_sp3(content.read().decode("ascii"))
                arcs.setdefault(satellite, []).append(arc)
    return [
        RealOrbit(
            "Spire",
            name,
            tuple(sorted(arcs[name], key=lambda arc: arc.t[0])),
            TYPICAL_BALLISTIC,
        )
        for name in sorted(arcs)
    ]


def read_planet(first: Path, second: Path, status: Path) -> list[RealOrbit]:
    """Leer los estados de dos días de los satélites Flock de Planet.

    ``status`` da el nombre de cada satélite. Los que no aparecen en él se omiten.
    """
    flock = {
        line.split()[0]
        for line in status.read_text("utf-8").splitlines()
        if not line.startswith("#") and line.split()[1:2] == ["Flock"]
    }
    start, end = _read_states(first), _read_states(second)
    return [
        RealOrbit(
            "Planet",
            name,
            tuple(Arc(row[:1], row[None, 1:7]) for row in (start[name], end[name])),
            float(start[name][7]),
        )
        for name in sorted(flock & start.keys() & end.keys())
    ]


def select(orbits: Iterable[RealOrbit]) -> list[RealOrbit]:
    """Elegir las órbitas dentro de ``ALTITUDES``."""
    low, high = ALTITUDES
    return [orbit for orbit in orbits if low <= orbit.altitude <= high]


def propagate(
    ballistic: float, t0: float, y0: Array, duration: float
) -> Callable[[Array], Array]:
    """Propagar con todas las fuerzas y devolver una función de los tiempos TT.

    Entre los pasos de 60 s interpola la posición y la velocidad. El error es menor
    que 1 m.
    """
    times: list[float] = []
    rows: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        orbit = bus.latest(OrbitState)
        times.append(t)
        rows.append(np.concatenate((orbit.r_eci, orbit.v_eci)))

    dynamics = OrbitDynamics(
        drag=Drag(ballistic, 1.0, 1.0),
        solar_pressure=SolarPressure(1.0, _TYPICAL_AREA_TO_MASS, 1.5),
        sun_gravity=True,
        moon_gravity=True,
    )
    integrator = DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 3, first_step=_STEP)
    steps = max(1, math.ceil(duration / _STEP))
    Simulation(dynamics, y0, integrator, [], t0, steps * _STEP, _STEP).run(record)
    states = np.array(rows)
    position = CubicHermiteSpline(np.array(times) - t0, states[:, :3], states[:, 3:])
    velocity = position.derivative()

    def evaluate(t: Array) -> Array:
        return np.hstack((position(t - t0), velocity(t - t0)))

    return evaluate


def plane_separation(states: Array, reference: Array) -> Array:
    """Calcular la separación de dos planos orbitales a la distancia del satélite [m].

    Incluye la diferencia de nodo y la de inclinación.
    """
    normals = []
    for values in (states, reference):
        h = np.cross(values[:, :3], values[:, 3:])
        normals.append(h / np.linalg.norm(h, axis=1, keepdims=True))
    sine = np.linalg.norm(np.cross(normals[0], normals[1]), axis=1)
    cosine = np.sum(normals[0] * normals[1], axis=1)
    separation: Array = np.arctan2(sine, cosine) * np.linalg.norm(
        reference[:, :3], axis=1
    )
    return separation


def orbital_components(states: Array, reference: Array) -> Array:
    """Descomponer la diferencia de posición en los ejes de la órbita medida [m]."""
    r, v = reference[:, :3], reference[:, 3:]
    radial = r / np.linalg.norm(r, axis=1, keepdims=True)
    normal = np.cross(r, v)
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    axes = np.stack((radial, np.cross(normal, radial), normal), axis=1)
    components: Array = np.einsum("kij,kj->ki", axes, states[:, :3] - r)
    return components


def fit_initial_state(orbit: RealOrbit) -> Array:
    """Buscar el estado inicial que mejor sigue las posiciones del primer tramo."""
    arc = orbit.arcs[0]
    t0, duration = float(arc.t[0]), float(arc.t[-1] - arc.t[0])
    # Metros y milímetros por segundo: los dos mueven la órbita algo parecido.
    scale = np.array([1.0] * 3 + [1e-3] * 3)

    def residuals(x: Array) -> Array:
        y0 = arc.states[0] + scale * x
        ours = propagate(orbit.ballistic, t0, y0, duration)(arc.t)
        return (ours[:, :3] - arc.states[:, :3]).ravel()

    solution = least_squares(residuals, np.zeros(6), method="lm", diff_step=1e-2)
    fitted: Array = arc.states[0] + scale * solution.x
    return fitted


def compare(orbit: RealOrbit, *, fit: bool = True) -> RealComparison:
    """Propagar con ODSS desde el primer estado medido y comparar los demás."""
    t = np.concatenate([arc.t for arc in orbit.arcs])
    reference = np.concatenate([arc.states for arc in orbit.arcs])
    t0, duration = float(t[0]), float(np.max(t) - t[0])
    ours = propagate(orbit.ballistic, t0, reference[0], duration)(t)
    fitted = None
    if fit and len(orbit.arcs[0].t) > 1:
        start = fit_initial_state(orbit)
        best = propagate(orbit.ballistic, t0, start, duration)(t)
        fitted = np.linalg.norm(best[:, :3] - reference[:, :3], axis=1)
    return RealComparison(
        orbit=orbit,
        t=t - t0,
        plane=plane_separation(ours, reference),
        difference=orbital_components(ours, reference),
        fitted=fitted,
    )


def compare_all(
    orbits: Sequence[RealOrbit], workers: int = 4, *, fit: bool = True
) -> list[RealComparison]:
    """Comparar varias órbitas en procesos separados."""
    with ProcessPoolExecutor(workers) as pool:
        return list(pool.map(partial(compare, fit=fit), orbits))


def overlap_differences(orbit: RealOrbit) -> Array:
    """Comparar entre sí los tramos medidos que se solapan [m].

    Da una idea de la exactitud de la referencia. No detecta los errores comunes a
    dos tramos.
    """
    differences = [np.empty(0)]
    for first, second in zip(orbit.arcs, orbit.arcs[1:], strict=False):
        common = (second.t >= first.t[0]) & (second.t <= first.t[-1])
        if np.array_equal(first.states[0], second.states[0]) or not np.any(common):
            continue
        curve = CubicHermiteSpline(
            first.t - first.t[0], first.states[:, :3], first.states[:, 3:]
        )
        gap = curve(second.t[common] - first.t[0]) - second.states[common, :3]
        differences.append(np.linalg.norm(gap, axis=1))
    return np.concatenate(differences)


def drag_effect(
    orbits: Sequence[RealOrbit],
    factors: Sequence[float] = (0.0, 1.0, 3.0),
    workers: int = 4,
) -> Table:
    """Repetir la comparación con el arrastre multiplicado por varios factores.

    Separa la diferencia común a todos los satélites, que es la media, de la que
    cambia de uno a otro. Si es negativa, ODSS va por detrás.
    """
    rows = []
    for factor in factors:
        # Un arrastre mil millones de veces menor equivale a no tenerlo.
        changed = [
            replace(orbit, ballistic=orbit.ballistic / max(factor, 1e-9))
            for orbit in orbits
        ]
        along = [
            float(item.difference[-1, 1]) / 1e3
            for item in compare_all(changed, workers, fit=False)
        ]
        label = f"× {factor:g}" if factor else "Sin arrastre"
        rows.append(
            [
                label,
                format_number(float(np.mean(along))),
                format_number(float(np.std(along))),
            ]
        )
    return Table(("Arrastre", "Media [km]", "Desviación estándar [km]"), rows)


def real_orbit_report(
    comparisons: Sequence[RealComparison], drag: Table, files: Iterable[Path]
) -> Report:
    """Preparar el reporte de VAL-ORB-05 con órbitas de Spire y de Planet.

    ``drag`` es el resultado de `drag_effect` con los satélites de Planet.
    """
    groups = {
        source: [item for item in comparisons if item.orbit.source == source]
        for source in ("Spire", "Planet")
    }
    spire, planet = groups["Spire"], groups["Planet"]
    overlap = np.concatenate([overlap_differences(item.orbit) for item in spire])
    begin = min(float(item.orbit.arcs[0].t[0]) for item in comparisons)
    return Report(
        title="Órbitas de satélites reales",
        summary=(
            f"Compara ODSS con las órbitas medidas de {len(spire)} CubeSats de Spire "
            f"y {len(planet)} de Planet durante un día. ODSS parte de un estado medido "
            "y predice el resto sin más ajustes."
        ),
        criteria=[
            Criterion(
                "VAL-ORB-05",
                f"Mayor separación de los planos orbitales, {source}",
                max(float(np.max(item.plane)) for item in items),
                PLANE_LIMIT,
                "m",
            )
            for source, items in groups.items()
        ],
        metrics=Table(
            ("Diferencia al final", "Mediana", "Percentil 95", "Máximo"),
            [
                row
                for source, items in groups.items()
                for row in _summary(source, items)
            ],
        ),
        details=[
            (
                "Satélites de Spire",
                Table(
                    (
                        "Satélite",
                        "Altitud [km]",
                        "Inclinación [°]",
                        "Duración [h]",
                        "Planos, máximo [m]",
                        "Posición, máximo [km]",
                        "Posición con ajuste, máximo [km]",
                    ),
                    [_row(item) for item in spire],
                ),
            ),
            ("Efecto del arrastre a lo largo de la órbita, en Planet", drag),
        ],
        charts=[
            Chart(
                name="reales_planos",
                title="Separación de los planos orbitales entre ODSS y la órbita real",
                x_label="Tiempo [h]",
                y_label="Separación [m]",
                series=[
                    _points(f"{source}, {len(items)} satélites", items, "plane")
                    for source, items in groups.items()
                ],
                limits=[("Límite", PLANE_LIMIT)],
            ),
            Chart(
                name="reales_posicion",
                title="Distancia entre la posición de ODSS y la real",
                x_label="Tiempo [h]",
                y_label="Distancia [km]",
                series=[
                    _points("Spire", spire, "distance", 1e-3),
                    _points("Spire, con ajuste", spire, "fitted", 1e-3),
                    _points("Planet", planet, "distance", 1e-3),
                ],
            ),
        ],
        model=[
            "ODSS: J2, arrastre, presión solar y gravedad del Sol y la Luna.",
            "Spire: órbitas calculadas por UCAR con el GPS de cada satélite, en tramos "
            "de unas 2 horas con un estado por minuto. Donde dos tramos se solapan, "
            f"difieren {format_number(_percentile(overlap, 50))} m de mediana y "
            f"{format_number(_percentile(overlap, 95))} m en el percentil 95.",
            "Planet: un estado al día de cada satélite, calculado por Planet con GPS y "
            "radio. En 2015, su error medio en un satélite fue de 0,45 km.",
            "La separación de los planos incluye el nodo, la inclinación y sus "
            "oscilaciones, a la distancia del satélite. En Planet solo se conoce al "
            "cabo de 24 horas, sin las oscilaciones intermedias.",
            "«Con ajuste» parte del estado que mejor sigue el primer tramo, de unas 2 "
            "horas, en lugar del primer estado medido.",
            "En el efecto del arrastre, una media negativa indica que ODSS va por "
            "detrás del satélite real. La media es la parte común a todos, y la "
            "desviación, la que cambia de uno a otro.",
            "El adelanto o retraso es la diferencia a lo largo de la órbita "
            "dividida entre la velocidad del satélite.",
        ],
        assumptions=[
            "El límite se fijó antes de descargar los datos. Solo se aplica a los "
            "planos orbitales.",
            "Se comparan todos los satélites de Spire y los Flock de Planet, que son "
            "CubeSats 3U, con una altitud de 400 a 600 km.",
            "No se conocen la masa ni el área de los de Spire: se usan las de los "
            "escenarios `mision_*.toml`. En los de Planet se usa el coeficiente de "
            "arrastre que publica. La presión solar es la misma en todos.",
            "No se descartan los satélites que maniobraron, si los hay.",
            "Solo valida la órbita, en un único día.",
            "Datos de Planet: © Planet Labs PBC, [CC BY-NC 4.0]"
            "(https://creativecommons.org/licenses/by-nc/4.0/deed.es), de "
            "[sus órbitas públicas](https://ephemerides.planet-labs.com/). Aquí solo "
            "se publican diferencias calculadas con ellos.",
            "Datos de Spire: [UCAR COSMIC]"
            "(https://data.cosmic.ucar.edu/gnss-ro/spire/noaa/nrt/), del 1 de marzo "
            "de 2025.",
        ],
        configuration={
            **{
                f"{path.name} (SHA-256)": (
                    f"`{sha256(path.read_bytes()).hexdigest()[:16]}`"
                )
                for path in files
            },
            "Orientación terrestre (SHA-256)": f"`{bundled_eop().sha256[:16]}`",
            "Primer estado (TT desde J2000)": f"{begin:.3f} s",
            "Integrador": "DOP853, con tolerancia relativa de 1e-10",
            "ODSS": version("odss"),
            "Python": platform.python_version(),
            "NumPy": version("numpy"),
            "SciPy": version("scipy"),
        },
    )


def _tt_from_gps(moment: datetime) -> float:
    """Convertir una fecha en tiempo GPS, que no tiene segundos intercalares."""
    # La diferencia entre TT y GPS es constante, así que basta contar desde J2000.
    j2000 = datetime(2000, 1, 1, 12, tzinfo=UTC)
    return (moment - j2000).total_seconds() + _GPS_TO_TT


def _read_states(path: Path) -> dict[str, Array]:
    """Leer los estados de Planet: tiempo TT, posición, velocidad y arrastre."""
    rows = (line.split() for line in path.read_text("utf-8").splitlines())
    return {row[0]: np.array([float(x) for x in row[1:9]]) for row in rows if row}


def _percentile(values: Array, percent: float) -> float:
    return float(np.percentile(values, percent)) if len(values) else math.nan


def _summary(source: str, items: Sequence[RealComparison]) -> list[list[str]]:
    speed = [float(np.linalg.norm(x.orbit.arcs[0].states[0, 3:])) for x in items]
    along = np.array([abs(item.difference[-1, 1]) for item in items])
    values = {
        "planos orbitales [m]": np.array([item.plane[-1] for item in items]),
        "radial [km]": np.array([abs(x.difference[-1, 0]) for x in items]) / 1e3,
        "a lo largo de la órbita [km]": along / 1e3,
        "adelanto o retraso [s]": along / np.array(speed),
    }
    return [
        [
            f"{source}: {label}",
            *(format_number(_percentile(data, q)) for q in (50, 95, 100)),
        ]
        for label, data in values.items()
    ]


def _row(item: RealComparison) -> list[str]:
    fitted = math.nan if item.fitted is None else float(np.max(item.fitted))
    return [
        item.orbit.name,
        f"{item.orbit.altitude / 1e3:.0f}",
        f"{math.degrees(item.orbit.inclination):.1f}".replace(".", ","),
        f"{np.max(item.t) / 3600.0:.1f}".replace(".", ","),
        format_number(float(np.max(item.plane))),
        format_number(float(np.max(item.distance)) / 1e3),
        format_number(fitted / 1e3),
    ]


def _points(
    label: str, items: Sequence[RealComparison], name: str, scale: float = 1.0
) -> Series:
    """Reunir en una serie los puntos de varios satélites, uno cada 20 minutos."""
    x, y = [], []
    for item in items:
        every = 20 if len(item.t) > 20 else 1
        x.append(item.t[::every] / 3600.0)
        y.append(scale * getattr(item, name)[::every])
    return Series(label, np.concatenate(x), np.concatenate(y), points=True)
