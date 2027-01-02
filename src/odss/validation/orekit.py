"""Validación de la órbita frente a Orekit, con las mismas fuerzas (VAL-ORB-01)."""

import json
import platform
from dataclasses import dataclass
from datetime import datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from odss.core.eop import bundled_eop
from odss.core.time import tt_from_utc
from odss.io.reports import (
    Chart,
    Criterion,
    Report,
    Series,
    Table,
    fingerprint,
    format_number,
    format_values,
)
from odss.models.atmosphere import ExponentialAtmosphere, Layer
from odss.models.drag import Drag
from odss.models.geopotential import Geopotential
from odss.models.nrlmsise import Nrlmsise00
from odss.models.orbit import OrbitDynamics
from odss.models.srp import SolarPressure
from odss.validation.metrics import summarize, vector_errors
from odss.validation.orbit import propagate

Array = NDArray[np.float64]

POSITION_LIMIT = 1.0
"""Diferencia máxima de posición en 24 h [m]."""

_REFERENCES = ("j2", "gravity", "drag", "nrlmsise", "full")
"""Fuerzas de cada archivo. El último tiene todas las que ODSS usa por defecto."""
_HOUR = 3600.0


@dataclass(frozen=True, slots=True, eq=False)
class OrekitComparison:
    """Diferencia entre ODSS y Orekit en una órbita.

    Attributes
    ----------
    forces
        Fuerzas que incluyen los dos programas.
    name
        Órbita.
    t
        Tiempo desde el inicio [s].
    position, velocity
        Diferencia de posición [m] y de velocidad [m/s].
    """

    forces: str
    name: str
    t: Array
    position: Array
    velocity: Array


def same_forces(data: dict[str, Any], case: dict[str, Any]) -> OrbitDynamics:
    """Crear en ODSS las fuerzas con las que Orekit calculó una órbita.

    ``data`` es el contenido de un archivo de referencia, y ``case``, una de sus
    órbitas.
    """
    drag = solar = None
    if "mass" in data:
        atmosphere = (
            Nrlmsise00(*data["activity"])
            if "activity" in data
            else ExponentialAtmosphere((Layer(*case["layer"]),))
        )
        drag = Drag(data["mass"], data["area"], data["coefficient"], atmosphere)
    if "solar_coefficient" in data:
        solar = SolarPressure(data["mass"], data["area"], data["solar_coefficient"])
    return OrbitDynamics(
        geopotential=Geopotential(data["degree"]) if "degree" in data else None,
        drag=drag,
        solar_pressure=solar,
        sun_gravity=solar is not None,
        moon_gravity=solar is not None,
    )


def compare_orekit(folder: Path) -> list[OrekitComparison]:
    """Propagar con ODSS las órbitas de Orekit y compararlas.

    Lee los archivos que escribe ``tools/generate_orekit_orbits.py``. Todos tienen las
    mismas órbitas, cada uno con unas fuerzas distintas.
    """
    comparisons = []
    for path in _paths(folder):
        data = json.loads(path.read_text(encoding="utf-8"))
        t0 = tt_from_utc(datetime.fromisoformat(data["start"]))
        for case in data["cases"]:
            states = np.array([case["initial"], *case["hourly"]])
            count = len(states) - 1
            ours = propagate(t0, states[0], _HOUR, count, same_forces(data, case))
            comparisons.append(
                OrekitComparison(
                    forces=_forces(data),
                    name=case["name"].replace(" grados", "°").replace(".", ","),
                    t=_HOUR * np.arange(count + 1, dtype=np.float64),
                    position=vector_errors(ours[:, :3], states[:, :3]),
                    velocity=vector_errors(ours[:, 3:], states[:, 3:]),
                )
            )
    return comparisons


def orekit_report(folder: Path, comparisons: list[OrekitComparison]) -> Report:
    """Preparar el reporte de VAL-ORB-01.

    ``comparisons`` es el resultado de `compare_orekit` con la misma carpeta.
    """
    texts = {path.name: path.read_text(encoding="utf-8") for path in _paths(folder)}
    data = {name: json.loads(text) for name, text in texts.items()}
    groups: dict[str, list[OrekitComparison]] = {}
    for item in comparisons:
        groups.setdefault(item.forces, []).append(item)
    last = comparisons[-1].forces
    settings = {k: v for values in data.values() for k, v in values.items()}
    flux, mean, ap = settings["activity"]
    return Report(
        title="Órbita frente a Orekit",
        summary=(
            "Compara la órbita de ODSS con la de Orekit, una biblioteca de dinámica "
            "orbital independiente, durante 24 horas y con las mismas fuerzas."
        ),
        criteria=[
            Criterion(
                "VAL-ORB-01",
                f"Mayor diferencia de posición en 24 h, {forces}",
                max(float(np.max(item.position)) for item in items),
                POSITION_LIMIT,
                "m",
            )
            for forces, items in groups.items()
        ],
        metrics=Table(
            (
                "Fuerzas",
                "Órbita",
                "Posición, RMS [mm]",
                "Posición, máximo [mm]",
                "Velocidad, máximo [mm/s]",
            ),
            [_row(item) for item in comparisons],
        ),
        charts=[
            Chart(
                name="orekit_posicion",
                title=f"Diferencia de posición entre ODSS y Orekit, con {last}",
                x_label="Tiempo [h]",
                y_label="Diferencia [m]",
                series=[
                    Series(item.name, item.t / _HOUR, item.position)
                    for item in groups[last]
                ],
                limits=[("Límite", POSITION_LIMIT)],
                log=True,
            )
        ],
        model=[
            "ODSS integra con DOP853, una tolerancia relativa de 1e-10 e intervalos de "
            "60 s. Orekit, con DOP853 y una tolerancia relativa de 1e-14.",
            "La gravedad de grado 20 incluye J2. Los demás casos solo tienen J2.",
            "La atmósfera exponencial es de una sola capa, la de la altitud inicial, "
            "porque Orekit solo admite una. NRLMSISE-00 usa un flujo F10.7 de "
            f"{format_number(flux)} sfu, una media de {format_number(mean)} sfu y un "
            f"Ap de {ap:.0f}.",
            "La sombra que interrumpe la presión solar es cilíndrica en los dos. Ahí "
            "Orekit usa pasos de 10 s como máximo: con pasos más largos resuelve mal "
            "las entradas y salidas.",
            "Las órbitas empiezan circulares. Se compara un estado por hora.",
        ],
        assumptions=[
            "Los dos programas usan las mismas constantes, los mismos coeficientes de "
            "la gravedad, la misma orientación terrestre y las mismas posiciones del "
            "Sol y la Luna. La comparación prueba las fuerzas y la integración, no "
            "esos datos.",
            "Coincidir con Orekit muestra que las ecuaciones están bien programadas, "
            "no cuánto se acercan a la realidad. Eso se mide con los "
            "[satélites reales](reales.md).",
        ],
        configuration={
            "Referencia": settings["source"],
            **{
                f"`{name}` (SHA-256)": fingerprint(text) for name, text in texts.items()
            },
            "Orientación terrestre (SHA-256)": f"`{bundled_eop().sha256[:16]}`",
            "Inicio": settings["start"],
            "Masa": format_values([settings["mass"]], "kg"),
            "Área": format_values([settings["area"]], "m²"),
            "Coeficientes de arrastre y de presión solar": format_values(
                [settings["coefficient"], settings["solar_coefficient"]]
            ),
            "ODSS": version("odss"),
            "Python": platform.python_version(),
            "NumPy": version("numpy"),
            "SciPy": version("scipy"),
        },
    )


def _paths(folder: Path) -> list[Path]:
    return [folder / f"orekit_{name}_orbits.json" for name in _REFERENCES]


def _forces(data: dict[str, Any]) -> str:
    """Nombrar las fuerzas de una referencia."""
    names = [f"gravedad de grado {data['degree']}" if "degree" in data else "J2"]
    if "mass" in data:
        names.append("arrastre con NRLMSISE-00" if "activity" in data else "arrastre")
    if "solar_coefficient" in data:
        names += ["presión solar", "Sol", "Luna"]
    return " + ".join(names)


def _row(item: OrekitComparison) -> list[str]:
    position = summarize(item.position)
    return [
        item.forces,
        item.name,
        format_number(1e3 * position.rms),
        format_number(1e3 * position.maximum),
        format_number(1e3 * summarize(item.velocity).maximum),
    ]
