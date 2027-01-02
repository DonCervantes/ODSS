"""Resumen de cualquier simulación: órbita, rotación y pases."""

import json
import math
import tomllib
from datetime import datetime, timedelta

import numpy as np
from numpy.typing import NDArray

from odss.io.passes import passes_by_station
from odss.io.reports import (
    Chart,
    Report,
    Series,
    Table,
    fingerprint,
    format_values,
)
from odss.io.results import Results
from odss.models.atmosphere import geodetic_altitude

Array = NDArray[np.float64]

_POLE = np.array([0.0, 0.0, 1.0])


def summary_report(results: Results) -> Report:
    """Preparar el resumen de una simulación."""
    scenario = tomllib.loads(results.attributes["scenario"])
    libraries = json.loads(results.attributes["libraries"])
    series, t = results.series, results.t - results.t[0]
    altitude = np.array(
        [geodetic_altitude(r, _POLE) for r in series["EarthFixedState/r_ecef"]]
    )
    rows = [
        _row("Altitud [km]", altitude / 1e3, 2),
        _row("Semieje mayor [km]", series["OsculatingElements/a"] / 1e3, 2),
        _row("Excentricidad", series["OsculatingElements/e"], 5),
        _row("Inclinación [°]", np.degrees(series["OsculatingElements/i"]), 3),
    ]
    charts = [
        Chart(
            name="resumen_altitud",
            title="Altitud sobre el elipsoide",
            x_label="Tiempo [h]",
            y_label="Altitud [km]",
            series=[Series("Altitud", t / 3600.0, altitude / 1e3)],
            from_zero=False,
        )
    ]
    if "AttitudeState/omega" in series:
        speed = np.degrees(np.linalg.norm(series["AttitudeState/omega"], axis=1))
        rows.append(_row("Velocidad angular [°/s]", speed, 3))
        charts.append(
            Chart(
                name="resumen_rotacion",
                title="Velocidad angular del satélite",
                x_label="Tiempo [h]",
                y_label="Velocidad angular [°/s]",
                series=[Series("Velocidad angular", t / 3600.0, speed)],
            )
        )
    forces = scenario.get("fuerzas", {})
    names = {True: "sí", False: "no"}
    return Report(
        title="Resumen de la simulación",
        summary="Órbita y rotación del satélite durante la simulación.",
        criteria=[],
        details=[("Pases", _passes(results))] if scenario.get("estaciones") else [],
        model=[
            "Los elementos orbitales son osculadores: cambian dentro de cada órbita "
            "por el achatamiento de la Tierra.",
            "La altitud se mide sobre el elipsoide WGS84.",
        ],
        assumptions=[
            "Los valores mínimos y máximos son los de los instantes guardados.",
        ],
        configuration={
            "Escenario (SHA-256)": fingerprint(results.attributes["scenario"]),
            "Orientación terrestre (SHA-256)": (
                f"`{results.attributes['eop_sha256'][:16]}`"
            ),
            "Inicio": results.attributes["start"],
            "Duración": format_values([t[-1]], "s"),
            "Intervalo": format_values([scenario["simulacion"]["intervalo_s"]], "s"),
            "Tiempo entre salidas": format_values(
                [scenario["simulacion"]["salida_s"]], "s"
            ),
            "Fuerzas": ", ".join(
                f"{name} {names.get(value, value)}" for name, value in forces.items()
            )
            or "gravedad central y J2",
            "Semilla": str(results.attributes["seed"]),
            "ODSS": results.attributes["odss_version"],
            "Python": results.attributes["python_version"],
            "NumPy": libraries["numpy"],
            "SciPy": libraries["scipy"],
        },
        metrics=Table(("Magnitud", "Inicial", "Mínima", "Máxima", "Final"), rows),
        charts=charts,
    )


def _row(name: str, values: Array, decimals: int) -> list[str]:
    chosen = (values[0], np.min(values), np.max(values), values[-1])
    return [name, *(_fixed(float(value), decimals) for value in chosen)]


def _passes(results: Results) -> Table:
    start = datetime.fromisoformat(results.attributes["start"])
    rows = []
    for name, items in passes_by_station(results).items():
        for item in items:
            duration = _fixed((item.end - item.start) / 60.0, 1)
            begin = start + timedelta(seconds=item.start)
            rows.append(
                [
                    name,
                    begin.strftime("%Y-%m-%d %H:%M:%S"),
                    duration if item.complete else f"{duration} (incompleto)",
                    _fixed(math.degrees(item.max_elevation), 1),
                ]
            )
        if not items:
            rows.append([f"{name}, sin pases", "-", "-", "-"])
    header = ("Estación", "Inicio (UTC)", "Duración [min]", "Elevación máxima [°]")
    return Table(header, rows)


def _fixed(value: float, decimals: int) -> str:
    return f"{value:.{decimals}f}".replace(".", ",")
