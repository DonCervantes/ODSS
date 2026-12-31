"""Validación de la sombra y de los pases frente a GMAT (VAL-ORB-04 y VAL-COM-02)."""

import json
import math
import platform
from dataclasses import dataclass
from datetime import datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import CubicHermiteSpline

from odss.core.constants import R_EARTH
from odss.core.elements import OrbitalElements, elements_to_state
from odss.core.eop import bundled_eop
from odss.core.frames import gcrf_to_itrf_state
from odss.core.time import tt_from_utc
from odss.io.reports import (
    Chart,
    Criterion,
    Report,
    Series,
    Table,
    fingerprint,
    format_number,
)
from odss.models.ephemeris import sun_state
from odss.models.srp import in_cylindrical_shadow
from odss.models.visibility import GroundStation, find_passes
from odss.validation.orbit import propagate

Array = NDArray[np.float64]

PASS_LIMIT = 1.0
"""Diferencia máxima en el inicio y el fin de un pase [s]."""

_STEP = 60.0


@dataclass(frozen=True, slots=True, eq=False)
class ShadowComparison:
    """Sombra de ODSS frente a la de GMAT, con una forma de la Tierra.

    Attributes
    ----------
    umbra, penumbra
        Cuánto sobresale la sombra de ODSS de la umbra y de la penumbra de GMAT, en
        cada entrada y cada salida [s]. Es negativo donde la de ODSS es más corta.
    """

    umbra: Array
    penumbra: Array

    @property
    def excess(self) -> float:
        """Sombra de más por órbita, frente a la mitad de la penumbra [s]."""
        return float(np.mean(self.umbra) + np.mean(self.penumbra))


@dataclass(frozen=True, slots=True, eq=False)
class EventComparison:
    """Diferencias entre ODSS y GMAT en una órbita.

    Attributes
    ----------
    name
        Órbita.
    beta
        Ángulo medio entre el Sol y el plano orbital, sin signo [rad].
    duration
        Duración media de la sombra en ODSS [s].
    position
        Diferencia de posición al terminar [m].
    sphere, ellipsoid
        Sombra frente a GMAT, con una Tierra esférica y con el elipsoide WGS84.
    passes
        Diferencia en el inicio y el fin de cada pase [s], por estación. Hay una fila
        por pase, y ninguna si el satélite no pasa.
    """

    name: str
    beta: float
    duration: float
    position: float
    sphere: ShadowComparison
    ellipsoid: ShadowComparison
    passes: dict[str, Array]


def shadow_crossings(t0: float, t: Array, states: Array) -> tuple[Array, Array]:
    """Buscar las entradas y las salidas de la sombra cilíndrica [s desde ``t0``].

    Las sombras o los tramos de luz más cortos que el tiempo entre estados pueden
    pasar inadvertidos.
    """
    orbit = CubicHermiteSpline(t, states[:, :3], states[:, 3:])

    def dark(at: float) -> bool:
        return in_cylindrical_shadow(orbit(at), sun_state(t0 + at)[0])

    samples = [dark(at) for at in t.tolist()]
    entries: list[float] = []
    exits: list[float] = []
    for k in range(len(t) - 1):
        if samples[k] == samples[k + 1]:
            continue
        low, high = float(t[k]), float(t[k + 1])
        while high - low > 1e-4:
            middle = 0.5 * (low + high)
            if dark(middle) == samples[k]:
                low = middle
            else:
                high = middle
        (exits if samples[k] else entries).append(high)
    return np.array(entries), np.array(exits)


def compare_events(reference: Path) -> list[EventComparison]:
    """Propagar con ODSS las órbitas de GMAT y comparar la sombra y los pases."""
    data = json.loads(reference.read_text(encoding="utf-8"))
    t0 = tt_from_utc(datetime.fromisoformat(data["start"]))
    stations = [GroundStation.from_degrees(*values) for values in data["stations"]]
    return [_compare(case, t0, data["duration"], stations) for case in data["cases"]]


def _compare(
    case: dict[str, Any], t0: float, duration: float, stations: list[GroundStation]
) -> EventComparison:
    elements = OrbitalElements(
        R_EARTH + case["altitude"],
        0.0,
        math.radians(case["inclination"]),
        math.radians(case["node"]),
        0.0,
        0.0,
    )
    y0: Array = np.concatenate(elements_to_state(elements))
    states = propagate(t0, y0, _STEP, round(duration / _STEP))
    t: Array = _STEP * np.arange(len(states), dtype=np.float64)
    entries, exits = shadow_crossings(t0, t, states)

    suns = np.array([sun_state(t0 + at)[0] for at in t.tolist()])
    normals = np.cross(states[:, :3], states[:, 3:])
    sines = np.sum(suns * normals, axis=1)
    sines /= np.linalg.norm(suns, axis=1) * np.linalg.norm(normals, axis=1)

    passes = {}
    if case["passes"]:
        table = bundled_eop()
        fixed = [
            np.concatenate(gcrf_to_itrf_state(at, table.at(at), y[:3], y[3:]))
            for at, y in zip((t0 + t).tolist(), states, strict=True)
        ]
        r, v = np.hsplit(np.array(fixed), 2)
        for station in stations:
            found = [[p.start, p.end] for p in find_passes(t, r, v, station)]
            expected = case["passes"][station.name]
            if len(found) != len(expected):
                raise ValueError(
                    f"{case['name']}, {station.name}: ODSS encuentra {len(found)} "
                    f"pases y GMAT {len(expected)}"
                )
            passes[station.name] = (np.array(found) - np.array(expected)).reshape(-1, 2)
    return EventComparison(
        name=case["name"],
        beta=float(np.mean(np.abs(np.arcsin(sines)))),
        duration=_mean_duration(entries, exits),
        position=float(np.linalg.norm(states[-1, :3] - case["final"][:3])),
        sphere=_shadow(entries, exits, case["sphere"]),
        ellipsoid=_shadow(entries, exits, case["ellipsoid"]),
        passes=passes,
    )


def _mean_duration(entries: Array, exits: Array) -> float:
    """Promediar las sombras completas."""
    following = exits[exits > entries[0]]
    count = min(len(entries), len(following))
    return float(np.mean(following[:count] - entries[:count]))


def _shadow(
    entries: Array, exits: Array, reference: dict[str, Any]
) -> ShadowComparison:
    """Comparar cada cruce. Falla si no hay los mismos en ambos programas."""
    # La penumbra empieza antes que la umbra y termina después.
    into, out = np.array(reference["entries"]), np.array(reference["exits"])
    return ShadowComparison(
        umbra=np.concatenate((into[:, 1] - entries, exits - out[:, 0])),
        penumbra=np.concatenate((into[:, 0] - entries, exits - out[:, 1])),
    )


def events_report(reference: Path, comparisons: list[EventComparison]) -> Report:
    """Preparar el reporte de VAL-ORB-04 y VAL-COM-02.

    ``comparisons`` es el resultado de `compare_events` con el mismo archivo.
    """
    text = reference.read_text(encoding="utf-8")
    data = json.loads(text)
    visible = [item for item in comparisons if item.passes]
    return Report(
        title="Sombra y pases",
        summary=(
            "Compara con GMAT, el programa de diseño de misiones de la NASA, los "
            "instantes en que el satélite entra y sale de la sombra de la Tierra y los "
            "pases sobre tres estaciones, durante 24 horas."
        ),
        criteria=[
            Criterion(
                "VAL-COM-02",
                f"Diferencia máxima en el inicio o el fin de un pase, {item.name}",
                max(float(np.max(np.abs(x))) for x in item.passes.values() if len(x)),
                PASS_LIMIT,
                "s",
            )
            for item in visible
        ],
        metrics=Table(
            (
                "Órbita",
                "Ángulo beta [°]",
                "Sombra en ODSS [min]",
                "Frente a la umbra, Tierra esférica [s]",
                "Frente a la penumbra, Tierra esférica [s]",
                "Frente a la umbra, elipsoide [s]",
                "Frente a la penumbra, elipsoide [s]",
                "Sombra de más por órbita [s]",
            ),
            [_shadow_row(item) for item in comparisons],
        ),
        details=[
            (
                "Pases",
                Table(
                    (
                        "Órbita",
                        "Estación",
                        "Pases",
                        "Inicio, diferencia máxima [s]",
                        "Fin, diferencia máxima [s]",
                    ),
                    [
                        _pass_row(item.name, station, differences)
                        for item in visible
                        for station, differences in item.passes.items()
                    ],
                ),
            )
        ],
        charts=[
            Chart(
                name="eventos_sombra",
                title="Cuánto sobresale la sombra de ODSS de la umbra de GMAT",
                x_label="Ángulo beta [°]",
                y_label="Diferencia en cada cruce [s]",
                series=[
                    _points("Tierra esférica", comparisons, "sphere"),
                    _points("Elipsoide", comparisons, "ellipsoid"),
                ],
            )
        ],
        model=[
            "Ambos programas propagan la órbita solo con J2 y las mismas constantes. "
            "Al cabo de 24 horas, las posiciones difieren en "
            f"{format_number(1e3 * max(item.position for item in comparisons))} mm "
            "como máximo.",
            "ODSS: la sombra es un cilindro con el radio ecuatorial, sin penumbra.",
            "GMAT: la sombra es un cono, con umbra (sombra total) y penumbra "
            "(parcial).",
            "Las cuatro columnas centrales son el promedio de todos los cruces. Un "
            "valor positivo indica que la sombra de ODSS es más larga.",
            "«Sombra de más» compara la duración con la mitad de la penumbra del "
            "elipsoide, que es donde queda visible cerca de medio Sol.",
            "En la gráfica, los puntos de la órbita de 10° casi se superponen, porque "
            "cerca del ecuador el achatamiento no cambia la sombra.",
        ],
        assumptions=[
            "VAL-ORB-04 se reporta sin límite, porque mide un modelo simplificado y no "
            "un error de cálculo.",
            "Con una Tierra esférica, la única diferencia es la forma de la sombra. "
            "Con el elipsoide se añade el achatamiento, que ODSS no tiene en cuenta en "
            "la sombra.",
            "Ninguno de los dos corrige el tiempo que tarda la luz ni la refracción de "
            "la atmósfera.",
        ],
        configuration={
            "Referencia": data["source"],
            "Referencia (SHA-256)": fingerprint(text),
            "Orientación terrestre (SHA-256)": f"`{bundled_eop().sha256[:16]}`",
            "Inicio": data["start"],
            "Integrador": "DOP853, con tolerancia relativa de 1e-10",
            "ODSS": version("odss"),
            "Python": platform.python_version(),
            "NumPy": version("numpy"),
            "SciPy": version("scipy"),
        },
    )


def _points(label: str, comparisons: list[EventComparison], shape: str) -> Series:
    shadows = [getattr(item, shape).umbra for item in comparisons]
    betas = [
        np.full(len(shadow), math.degrees(item.beta))
        for item, shadow in zip(comparisons, shadows, strict=True)
    ]
    return Series(label, np.concatenate(betas), np.concatenate(shadows), points=True)


def _shadow_row(item: EventComparison) -> list[str]:
    values = [math.degrees(item.beta), item.duration / 60.0]
    for shadow in (item.sphere, item.ellipsoid):
        values += [float(np.mean(shadow.umbra)), float(np.mean(shadow.penumbra))]
    values.append(item.ellipsoid.excess)
    return [item.name, *(f"{value:.1f}".replace(".", ",") for value in values)]


def _pass_row(name: str, station: str, differences: Array) -> list[str]:
    if not len(differences):
        return [name, station, "0", "—", "—"]
    worst = np.max(np.abs(differences), axis=0).tolist()
    return [
        name,
        station,
        str(len(differences)),
        *(f"{value:.4f}".replace(".", ",") for value in worst),
    ]
