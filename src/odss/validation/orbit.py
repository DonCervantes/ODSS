"""Validación de la precesión del nodo frente a SGP4 (VAL-ORB-02)."""

import json
import math
import platform
from dataclasses import dataclass
from datetime import datetime
from importlib.metadata import version
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from odss.core.bus import Bus
from odss.core.eop import bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.integrators import DOP853
from odss.core.messages import OrbitState
from odss.core.scheduler import Simulation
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
from odss.models.orbit import OrbitDynamics
from odss.validation.metrics import summarize, vector_errors

Array = NDArray[np.float64]

PLANE_LIMIT = 1000.0
"""Exactitud de un TLE en su instante inicial [m]: Vallado et al. (2006), p. 30."""

_CONTROL_STEP = 60.0
_DAY = 86_400.0


@dataclass(frozen=True, slots=True, eq=False)
class NodeComparison:
    """Diferencia entre ODSS, con J2, y SGP4 en una órbita.

    Attributes
    ----------
    model
        ``"sgp4"``, o ``"sgp4_j2"`` si solo tiene J2 y las constantes de ODSS.
    name
        Órbita.
    t
        Tiempo desde el inicio [s].
    reference_rate, rate
        Precesión media del nodo en SGP4 y en ODSS [rad/s].
    separation
        Separación máxima de los dos planos orbitales por la diferencia de nodo que se
        acumula desde el inicio [m].
    position
        Diferencia de posición [m].
    drift
        Diferencia de posición si ODSS parte del primer estado de SGP4 [m].
    """

    model: str
    name: str
    t: Array
    reference_rate: float
    rate: float
    separation: Array
    position: Array
    drift: Array

    @property
    def daily_separation(self) -> float:
        """Separación de los planos que se acumula en 24 h [m]."""
        return float(np.polyfit(self.t, self.separation, 1)[0]) * _DAY


def propagate(
    t0: float,
    y0: Array,
    step: float,
    count: int,
    dynamics: OrbitDynamics | None = None,
) -> Array:
    """Propagar y devolver ``count + 1`` estados, cada ``step`` segundos.

    Si no se indican las fuerzas, usa solo J2.
    """
    rows: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        orbit = bus.latest(OrbitState)
        rows.append(np.concatenate((orbit.r_eci, orbit.v_eci)))

    integrator = DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 3, first_step=_CONTROL_STEP)
    Simulation(
        dynamics or OrbitDynamics(),
        y0,
        integrator,
        [],
        t0,
        count * step,
        _CONTROL_STEP,
        output_every=round(step / _CONTROL_STEP),
    ).run(record)
    return np.array(rows)


def node_angle(states: Array, pole: Array) -> Array:
    """Calcular el ángulo del nodo ascendente de cada estado, sin saltos [rad].

    Se mide sobre el ecuador perpendicular a ``pole``, desde la proyección del eje X
    de GCRF. El eje Z de GCRF no sirve como polo: en 2025 está a 0.14 grados, y en una
    órbita de 10 grados eso cambia la precesión un 1 %.
    """
    x = np.array([1.0, 0.0, 0.0]) - pole[0] * pole
    x /= np.linalg.norm(x)
    h = np.cross(states[:, :3], states[:, 3:])
    angle: Array = np.unwrap(np.arctan2(h @ x, -(h @ np.cross(pole, x))))
    return angle


def compare_nodes(reference: Path) -> list[NodeComparison]:
    """Propagar con ODSS las órbitas de SGP4 y compararlas."""
    data = json.loads(reference.read_text(encoding="utf-8"))
    t0, step = tt_from_utc(datetime.fromisoformat(data["start"])), data["step"]
    pole = gcrf_to_itrf_matrix(t0, bundled_eop().at(t0))[2]
    comparisons = []
    for case in data["cases"]:
        states = np.array(case["states"])
        count = len(states) - 1
        t = step * np.arange(count + 1)
        ours = propagate(t0, np.array(case["fitted"]), step, count)
        direct = propagate(t0, states[0], step, count)
        node, node_reference = node_angle(ours, pole), node_angle(states, pole)
        difference = node - node_reference
        # Dos planos con nodos distintos se separan más lejos del ecuador.
        arm = np.linalg.norm(states[0, :3]) * math.sin(
            math.radians(case["inclination_deg"])
        )
        comparisons.append(
            NodeComparison(
                model=case["model"],
                name=case["name"],
                t=t,
                reference_rate=float(np.polyfit(t, node_reference, 1)[0]),
                rate=float(np.polyfit(t, node, 1)[0]),
                separation=arm * (difference - difference[0]),
                position=vector_errors(ours[:, :3], states[:, :3]),
                drift=vector_errors(direct[:, :3], states[:, :3]),
            )
        )
    return comparisons


def node_report(reference: Path, comparisons: list[NodeComparison]) -> Report:
    """Preparar el reporte de VAL-ORB-02.

    ``comparisons`` es el resultado de `compare_nodes` con el mismo archivo.
    """
    text = reference.read_text(encoding="utf-8")
    data = json.loads(text)
    normal = [item for item in comparisons if item.model == "sgp4"]
    return Report(
        title="Precesión del nodo",
        summary=(
            "Compara la órbita con J2 de ODSS con SGP4, el modelo estándar para "
            "predecir satélites a partir de elementos TLE, durante 24 horas."
        ),
        criteria=[
            Criterion(
                "VAL-ORB-02",
                f"Separación de los planos orbitales en 24 h, {item.name}",
                abs(item.daily_separation),
                PLANE_LIMIT,
                "m",
            )
            for item in normal
        ],
        metrics=Table(
            (
                "Órbita",
                "Referencia",
                "Precesión en SGP4 [°/día]",
                "Precesión en ODSS [°/día]",
                "Separación de los planos en 24 h [m]",
                "Posición, máximo [m]",
                "Posición sin ajustar, máximo [m]",
            ),
            [_row(item) for item in comparisons],
        ),
        charts=[
            Chart(
                name="precesion_planos",
                title="Separación acumulada de los planos orbitales entre ODSS y SGP4",
                x_label="Tiempo [h]",
                y_label="Separación [m]",
                series=[
                    Series(item.name, item.t / 3600.0, np.abs(item.separation))
                    for item in normal
                ],
                limits=[("Límite", PLANE_LIMIT)],
            )
        ],
        model=[
            "ODSS: gravedad central y J2, integradas numéricamente.",
            "SGP4: teoría analítica con J2, J3 y J4 y constantes WGS72. El arrastre "
            "se anula con B* = 0.",
            "«Solo J2» es la misma teoría sin J3 ni J4 y con las constantes de ODSS. "
            "Muestra cuánto de la diferencia viene de lo que ODSS no incluye.",
            "Los estados de SGP4 se convierten de TEME a GCRF. El nodo se mide sobre "
            "el ecuador de la fecha.",
            "La separación en 24 h es la tendencia, sin la oscilación de cada órbita.",
        ],
        assumptions=[
            "El límite es la exactitud de un TLE en su instante inicial, alrededor de "
            "1 km según Vallado et al. (2006), página 30. Después empeora, pero aquí "
            "no se añade margen por ello.",
            "ODSS parte del estado que mejor se ajusta a las 24 horas de SGP4, igual "
            "que un TLE se obtiene ajustando observaciones. La última columna muestra "
            "el resultado sin ese ajuste.",
            "Las posiciones se comparan cada 10 minutos.",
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


def _row(item: NodeComparison) -> list[str]:
    rates = (math.degrees(x) * _DAY for x in (item.reference_rate, item.rate))
    return [
        item.name,
        "SGP4" if item.model == "sgp4" else "SGP4, solo J2",
        *(f"{rate:.4f}".replace(".", ",") for rate in rates),
        format_number(abs(item.daily_separation)),
        format_number(summarize(item.position).maximum),
        format_number(summarize(item.drift).maximum),
    ]
