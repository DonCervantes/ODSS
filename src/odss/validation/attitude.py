"""Validación de la actitud frente a Basilisk (VAL-ACT-01 y VAL-ACT-02)."""

import hashlib
import json
import math
import platform
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from odss.config import Scenario
from odss.core.bus import Bus
from odss.core.constants import R_EARTH
from odss.core.integrators import DOP853, Integrator
from odss.core.messages import AttitudeState, Message, MomentCommand, OrbitState
from odss.core.scheduler import Simulation, Subsystem
from odss.io.reports import (
    Chart,
    Criterion,
    Report,
    Series,
    Table,
    format_number,
)
from odss.models.attitude import SpacecraftDynamics
from odss.models.orbit import OrbitDynamics
from odss.subsystems.adcs import BdotController, MagneticEnvironment, Magnetorquer
from odss.validation.metrics import attitude_errors, summarize, vector_errors

Array = NDArray[np.float64]

ORBIT = 5580.0
"""Una órbita a 400 km, redondeada al minuto siguiente [s]."""

ATTITUDE_LIMIT = 0.1
"""Error de actitud admitido en una órbita [grados]. REQ-ACT-003."""

SPEED_LIMIT = 0.5
"""Velocidad angular admitida después de dos órbitas [grados/s]. VAL-ACT-01."""


@dataclass(frozen=True, slots=True, eq=False)
class Comparison:
    """Diferencia entre ODSS y Basilisk en un caso.

    Attributes
    ----------
    t
        Tiempo desde el inicio [s].
    attitude
        Error de actitud [grados].
    omega
        Error de velocidad angular [grados/s].
    position
        Error de posición [m].
    speed, reference_speed
        Velocidad angular en ODSS y en Basilisk [grados/s].
    """

    t: Array
    attitude: Array
    omega: Array
    position: Array
    speed: Array
    reference_speed: Array


def compare_attitude(scenario: Scenario, reference: Path) -> dict[str, Comparison]:
    """Simular los tres casos de la referencia y compararlos.

    Parameters
    ----------
    scenario
        Escenario con actitud y control B-dot con el que se generó la referencia.
    reference
        Archivo de `tools/generate_basilisk_attitude.py`.

    Returns
    -------
    dict
        Casos ``"free"`` (rotación libre), ``"constant"`` (momento magnético
        constante) y ``"bdot"`` (frenado).
    """
    if scenario.attitude is None or scenario.control is None:
        raise ValueError("El escenario debe tener actitud y control")
    data = json.loads(reference.read_text(encoding="utf-8"))
    environment = MagneticEnvironment(scenario.dynamics.eop)
    actuator = Magnetorquer(scenario.control.max_moment)
    controller = BdotController(scenario.control.gain)
    t0 = scenario.simulation().t0
    command = MomentCommand(t0, np.array(data["constant_moment"]))
    precise = DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 10, first_step=1.0)
    return {
        "free": _compare(scenario, data["free"], 60.0, precise, []),
        "constant": _compare(
            scenario, data["constant"], 10.0, precise, [environment, actuator], command
        ),
        "bdot": _compare(
            scenario,
            data["bdot"],
            scenario.step,
            scenario.integrator,
            [environment, controller, actuator],
        ),
    }


def attitude_report(
    scenario: Scenario, reference: Path, cases: dict[str, Comparison]
) -> Report:
    """Preparar el reporte de VAL-ACT-01 y VAL-ACT-02.

    ``cases`` es el resultado de `compare_attitude` con los mismos argumentos.
    """
    assert scenario.attitude is not None and scenario.control is not None
    bdot = cases["bdot"]
    first = bdot.t <= ORBIT
    data = json.loads(reference.read_text(encoding="utf-8"))
    source = data["source"]

    def row(name: str, case: Comparison, mask: Any = slice(None)) -> list[str]:
        attitude = summarize(case.attitude[mask])
        others = (summarize(x[mask]).maximum for x in (case.omega, case.position))
        values = (attitude.rms, attitude.p95, attitude.maximum, *others)
        return [name, *(format_number(value) for value in values)]

    metrics = Table(
        (
            "Caso",
            "Actitud, RMS [°]",
            "Actitud, percentil 95 [°]",
            "Actitud, máximo [°]",
            "Giro, máximo [°/s]",
            "Posición, máximo [m]",
        ),
        [
            row("Rotación libre, 1 órbita", cases["free"]),
            row("Momento constante, 1 órbita", cases["constant"]),
            row("Frenado B-dot, 1 órbita", bdot, first),
            row("Frenado B-dot, 2 órbitas", bdot),
        ],
    )
    return Report(
        title="Validación de la actitud",
        summary=(
            f"Compara la rotación del satélite en ODSS con {source}, un simulador "
            "independiente, en tres casos: rotación libre, momento magnético "
            "constante y frenado con el control B-dot."
        ),
        criteria=[
            Criterion(
                "VAL-ACT-01",
                "Velocidad angular al cabo de 2 órbitas de frenado",
                float(bdot.speed[-1]),
                SPEED_LIMIT,
                "°/s",
            ),
            Criterion(
                "VAL-ACT-02",
                "Error máximo de actitud en 1 órbita de frenado",
                summarize(bdot.attitude[first]).maximum,
                ATTITUDE_LIMIT,
                "°",
            ),
        ],
        model=[
            "Cuerpo rígido con cinemática de cuaterniones y ecuación de Euler. "
            "Basilisk usa parámetros de Rodrigues modificados.",
            "Gravedad central, sin J2 ni otras perturbaciones.",
            "Campo magnético de un dipolo inclinado que gira con la Tierra "
            "(IGRF-14, época 2025).",
            "Actuador magnético ideal, con límite en la magnitud del momento.",
            "Control B-dot con diferencias finitas, programado por separado en cada "
            "simulador.",
        ],
        assumptions=[
            "Los dos simuladores usan el mismo dipolo. La comparación valida la "
            "implementación, no la aproximación del campo.",
            "De ODSS se toman las condiciones iniciales, los coeficientes del dipolo "
            "y la orientación terrestre, ya comparada con Orekit.",
            "El magnetómetro no tiene ruido ni mide el campo del propio actuador.",
            "La inercia y el momento máximo son los de un 3U típico, no los de un "
            "satélite concreto.",
            "Los errores se miden cada 60 s.",
        ],
        configuration={
            "Escenario (SHA-256)": _digest(scenario.source),
            "Referencia": source,
            "Referencia (SHA-256)": _digest(reference.read_text("utf-8")),
            "Orientación terrestre (SHA-256)": f"`{scenario.dynamics.eop.sha256[:16]}`",
            "Inicio": scenario.start.isoformat(),
            "Altitud": f"{(scenario.elements.a - R_EARTH) / 1e3:.0f} km",
            "Inclinación": f"{math.degrees(scenario.elements.i):.1f}°".replace(
                ".", ","
            ),
            "Inercia, por filas": _vector(
                np.ravel(scenario.attitude.body.inertia), "kg·m²"
            ),
            "Velocidad angular inicial": _vector(
                np.degrees(scenario.attitude.omega), "°/s"
            ),
            "Ganancia de B-dot": f"{scenario.control.gain:g} A·m²·s/T",
            "Momento máximo": _vector([scenario.control.max_moment], "A·m²"),
            "Momento constante": _vector(data["constant_moment"], "A·m²"),
            "Intervalo de control": f"{scenario.step:g} s",
            "Integrador del frenado": f"`{scenario.integrator}`",
            "Semilla": f"{scenario.seed} (no interviene ningún proceso aleatorio)",
            "ODSS": version("odss"),
            "Python": platform.python_version(),
            "NumPy": version("numpy"),
            "SciPy": version("scipy"),
        },
        metrics=metrics,
        charts=[
            Chart(
                name="actitud_error",
                title="Diferencia de actitud entre ODSS y Basilisk",
                x_label="Tiempo [min]",
                y_label="Error de actitud [°]",
                series=[
                    Series("Frenado B-dot", bdot.t / 60.0, bdot.attitude),
                    Series(
                        "Momento constante",
                        cases["constant"].t / 60.0,
                        cases["constant"].attitude,
                    ),
                    Series(
                        "Rotación libre", cases["free"].t / 60.0, cases["free"].attitude
                    ),
                ],
                limit=("Límite en 1 órbita", ATTITUDE_LIMIT),
            ),
            Chart(
                name="actitud_frenado",
                title="Velocidad angular durante el frenado B-dot",
                x_label="Tiempo [min]",
                y_label="Velocidad angular [°/s]",
                series=[
                    Series("ODSS", bdot.t / 60.0, bdot.speed),
                    Series(
                        "Basilisk",
                        bdot.t[::6] / 60.0,
                        bdot.reference_speed[::6],
                        points=True,
                    ),
                ],
                limit=("Límite tras 2 órbitas", SPEED_LIMIT),
            ),
        ],
    )


def _digest(text: str) -> str:
    return f"`{hashlib.sha256(text.encode()).hexdigest()[:16]}`"


def _vector(values: Iterable[float], unit: str) -> str:
    # Con punto y coma, porque la coma separa los decimales.
    return "; ".join(f"{value:.4g}".replace(".", ",") for value in values) + f" {unit}"


def _compare(
    scenario: Scenario,
    reference: dict[str, Any],
    step: float,
    integrator: Integrator,
    subsystems: Sequence[Subsystem],
    *events: Message,
) -> Comparison:
    assert scenario.attitude is not None
    setup = scenario.simulation()
    t = np.array(reference["t"])
    rows: list[tuple[Array, Array, Array]] = []

    def record(_: float, bus: Bus) -> None:
        state = bus.latest(AttitudeState)
        rows.append((state.q, state.omega, bus.latest(OrbitState).r_eci))

    orbit = OrbitDynamics(j2=False, eop=scenario.dynamics.eop)
    Simulation(
        SpacecraftDynamics(orbit, scenario.attitude.body, bool(subsystems)),
        setup.y0,
        integrator,
        subsystems,
        setup.t0,
        duration=float(t[-1]),
        step=step,
        output_every=round(float(t[1]) / step),
        events=events,
    ).run(record)
    q, omega, r = (np.array(column) for column in zip(*rows, strict=True))
    reference_omega = np.array(reference["omega"])
    return Comparison(
        t=t,
        attitude=np.degrees(attitude_errors(q, np.array(reference["q"]))),
        omega=np.degrees(vector_errors(omega, reference_omega)),
        position=vector_errors(r, np.array(reference["r_eci"])),
        speed=np.degrees(np.linalg.norm(omega, axis=1)),
        reference_speed=np.degrees(np.linalg.norm(reference_omega, axis=1)),
    )
