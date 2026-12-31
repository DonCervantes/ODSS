"""Reporte del enlace de radio en cada pase."""

import json
import math
import tomllib
from datetime import datetime, timedelta

import numpy as np
from numpy.typing import NDArray

from odss.io.passes import passes_by_station
from odss.io.reports import (
    Chart,
    Criterion,
    Report,
    Series,
    Table,
    fingerprint,
    format_values,
)
from odss.io.results import Results
from odss.models.link import Link, Transmitter
from odss.models.visibility import Pass

Array = NDArray[np.float64]


def link_report(results: Results) -> Report:
    """Preparar el reporte del enlace en cada pase.

    Raises
    ------
    ValueError
        Si los resultados no incluyen el enlace.
    """
    if "LinkBudget/eb_n0" not in results.series:
        raise ValueError("Los resultados no incluyen el enlace de radio")
    scenario = tomllib.loads(results.attributes["scenario"])
    data, link = scenario["enlace"], _link(scenario["enlace"])
    g_t = {item["nombre"]: float(item["g_t_db_k"]) for item in scenario["estaciones"]}
    passes = passes_by_station(results)
    start = datetime.fromisoformat(results.attributes["start"])
    libraries = json.loads(results.attributes["libraries"])
    seen = [(name, items) for name, items in passes.items() if items]
    return Report(
        title="Enlace de radio por pase",
        summary=(
            "Calidad de la señal que recibe cada estación durante los pases del "
            "satélite. El margen es lo que sobra de Eb/N0 respecto a lo que necesita "
            "el receptor."
        ),
        criteria=[
            Criterion(
                "REQ-COM-001",
                f"Eb/N0 que falta en el peor instante de los pases sobre «{name}»",
                max(0.0, *(-_worst(link, item, g_t[name]) for item in items)),
                0.0,
                "dB",
                inclusive=True,
            )
            for name, items in seen
        ],
        model=[
            "Los pases se calculan con la posición de la estación sobre el elipsoide "
            "WGS84 y con su elevación mínima.",
            "C/N0 = EIRP - pérdida en espacio libre - otras pérdidas + G/T - k, en "
            "decibelios. Eb/N0 descuenta la tasa de bits.",
            "El peor instante de un pase es su inicio o su fin, con el satélite más "
            "lejos. El mejor es el de elevación máxima.",
        ],
        assumptions=[
            "La antena del satélite radia igual en todas las direcciones: el enlace no "
            "depende de la actitud.",
            "Las otras pérdidas y la temperatura de ruido son iguales en todo el pase, "
            "aunque en la realidad aumentan cerca del horizonte.",
            "No se incluyen la refracción, el efecto Doppler ni las interferencias.",
        ],
        configuration={
            "Escenario (SHA-256)": fingerprint(results.attributes["scenario"]),
            "Orientación terrestre (SHA-256)": (
                f"`{results.attributes['eop_sha256'][:16]}`"
            ),
            "Inicio": results.attributes["start"],
            "Duración": format_values([results.t[-1] - results.t[0]], "s"),
            "Tiempo entre salidas": format_values(
                [scenario["simulacion"]["salida_s"]], "s"
            ),
            "Frecuencia": format_values([data["frecuencia_mhz"]], "MHz"),
            "EIRP": format_values([link.transmitter.eirp], "dBW"),
            "Tasa de bits": format_values([data["tasa_bits_s"]], "bit/s"),
            "Otras pérdidas": format_values([data["otras_perdidas_db"]], "dB"),
            "Eb/N0 requerido": format_values([link.required_eb_n0], "dB"),
            "Estaciones": "; ".join(
                f"{item['nombre']}, "
                f"{format_values([item['latitud_deg'], item['longitud_deg']], '°')}, "
                f"{format_values([item['altura_m']], 'm')}, elevación mínima "
                f"{format_values([item['elevacion_minima_deg']], '°')}, G/T "
                f"{format_values([item['g_t_db_k']], 'dB/K')}"
                for item in scenario["estaciones"]
            ),
            "Semilla": str(results.attributes["seed"]),
            "ODSS": results.attributes["odss_version"],
            "Python": results.attributes["python_version"],
            "NumPy": libraries["numpy"],
            "SciPy": libraries["scipy"],
        },
        metrics=Table(
            (
                "Estación",
                "Inicio (UTC)",
                "Duración [min]",
                "Elevación máxima [°]",
                "Distancia menor y mayor [km]",
                "C/N0 peor y mejor [dBHz]",
                "Eb/N0 peor y mejor [dB]",
                "Margen peor [dB]",
            ),
            [
                row
                for name, items in passes.items()
                for row in (
                    [_row(name, start, link, item, g_t[name]) for item in items]
                    or [[f"{name}, sin pases", *["-"] * 7]]
                )
            ],
        ),
        charts=[
            Chart(
                name=f"enlace_{k}",
                title=f"Eb/N0 en cada pase sobre «{name}»",
                x_label="Tiempo [h]",
                y_label="Eb/N0 [dB]",
                series=[
                    Series(
                        label,
                        _hours(items),
                        link.eb_n0(distance, g_t[name]),
                        points=True,
                    )
                    for label, distance in (
                        ("Elevación máxima", np.array([x.distance for x in items])),
                        ("Inicio o fin", np.array([_farthest(x) for x in items])),
                    )
                ],
                limits=[("Requerido", link.required_eb_n0)],
                from_zero=False,
            )
            for k, (name, items) in enumerate(seen, start=1)
        ],
    )


def _link(data: dict[str, float]) -> Link:
    transmitter = Transmitter(
        frequency=1e6 * data["frecuencia_mhz"],
        power=data["potencia_w"],
        antenna_gain=data["ganancia_antena_dbi"],
        line_loss=data["perdida_linea_db"],
        bit_rate=data["tasa_bits_s"],
    )
    return Link(transmitter, data["otras_perdidas_db"], data["eb_n0_requerido_db"])


def _farthest(item: Pass) -> float:
    return max(item.start_distance, item.end_distance)


def _worst(link: Link, item: Pass, g_t: float) -> float:
    """Calcular el margen con el satélite más lejos [dB]."""
    return float(link.margin(_farthest(item), g_t))


def _hours(items: list[Pass]) -> Array:
    return np.array([item.culmination / 3600.0 for item in items], dtype=np.float64)


def _row(name: str, start: datetime, link: Link, item: Pass, g_t: float) -> list[str]:
    far, near = _farthest(item), item.distance
    duration = _fixed((item.end - item.start) / 60.0, 1)
    return [
        name,
        (start + timedelta(seconds=item.start)).strftime("%Y-%m-%d %H:%M:%S"),
        duration if item.complete else f"{duration} (incompleto)",
        _fixed(math.degrees(item.max_elevation), 1),
        f"{near / 1e3:.0f} y {far / 1e3:.0f}",
        f"{_fixed(link.c_n0(far, g_t), 1)} y {_fixed(link.c_n0(near, g_t), 1)}",
        f"{_fixed(link.eb_n0(far, g_t), 1)} y {_fixed(link.eb_n0(near, g_t), 1)}",
        _fixed(_worst(link, item, g_t), 1),
    ]


def _fixed(value: float | Array, decimals: int) -> str:
    return f"{float(value):.{decimals}f}".replace(".", ",")
