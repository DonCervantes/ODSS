"""Reporte de temperaturas y de violaciones de sus límites."""

import json
import math
import tomllib
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray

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

Array = NDArray[np.float64]

_ZERO_CELSIUS = 273.15


@dataclass(frozen=True, slots=True)
class Violation:
    """Periodo en que un nodo está fuera de uno de sus límites.

    Attributes
    ----------
    node
        Nombre del nodo.
    minimum
        Indica si el límite es el mínimo. Si no, es el máximo.
    start, end
        Tiempos desde el inicio de los resultados [s].
    worst
        Temperatura más alejada del límite [°C].
    excess
        Diferencia entre esa temperatura y el límite [K].
    ongoing
        Indica si los resultados terminan antes que la violación.
    """

    node: str
    minimum: bool
    start: float
    end: float
    worst: float
    excess: float
    ongoing: bool


@dataclass(frozen=True, slots=True, eq=False)
class _Node:
    """Temperatura y límites de un nodo [°C]. Un límite sin definir es infinito."""

    name: str
    temperature: Array
    low: float
    high: float


def thermal_violations(results: Results) -> list[Violation]:
    """Buscar los periodos en que cada nodo está fuera de sus límites.

    Entre dos salidas, la temperatura se interpola linealmente. Una violación más
    corta que el tiempo entre salidas puede no aparecer.

    Raises
    ------
    ValueError
        Si los resultados no incluyen la temperatura.
    """
    t = results.t - results.t[0]
    return [item for node in _nodes(results) for item in _violations(t, node)]


def thermal_report(results: Results) -> Report:
    """Preparar el reporte de temperaturas."""
    nodes, violations = _nodes(results), thermal_violations(results)
    scenario = tomllib.loads(results.attributes["scenario"])
    thermal, simulation = scenario["termico"], scenario["simulacion"]
    libraries = json.loads(results.attributes["libraries"])
    t = results.t - results.t[0]
    return Report(
        title="Temperatura de los nodos",
        summary=(
            "Temperatura de cada nodo durante la simulación, con los periodos en que "
            "sale de los límites que indica el escenario."
        ),
        criteria=[
            Criterion(
                "REQ-THM-002",
                f"Exceso máximo de «{node.name}» fuera de sus límites "
                f"({_describe(node)})",
                max((v.excess for v in violations if v.node == node.name), default=0.0),
                0.0,
                "K",
                inclusive=True,
            )
            for node in nodes
            if _limited(node)
        ],
        details=[
            (
                "Violaciones",
                Table(
                    (
                        "Nodo",
                        "Límite",
                        "Inicio [h]",
                        "Duración [min]",
                        "Peor temperatura [°C]",
                        "Exceso [K]",
                    ),
                    [_violation_row(item) for item in violations]
                    or [("Ninguna", *["-"] * 5)],
                ),
            )
        ],
        model=[
            "Cada nodo tiene una sola temperatura. Recibe calor del Sol, del albedo y "
            "del infrarrojo de la Tierra, de su interior y de los nodos vecinos, y "
            "radia al espacio.",
            "Las violaciones se buscan en las temperaturas guardadas. Su inicio y su "
            "final se interpolan linealmente entre dos salidas.",
        ],
        assumptions=[
            "Una violación más corta que el tiempo entre salidas puede no aparecer.",
            "Los límites no cambian la simulación: al salir de ellos no se enciende un "
            "calentador ni se apaga ningún equipo.",
            "El albedo y el infrarrojo de la Tierra son iguales en toda su superficie.",
            "El calor interno y las conductancias son constantes.",
            "Las superficies no se dan sombra entre ellas.",
        ],
        configuration={
            "Escenario (SHA-256)": fingerprint(results.attributes["scenario"]),
            "Orientación terrestre (SHA-256)": (
                f"`{results.attributes['eop_sha256'][:16]}`"
            ),
            "Inicio": results.attributes["start"],
            "Duración": format_values([t[-1]], "s"),
            "Intervalo": format_values([simulation["intervalo_s"]], "s"),
            "Tiempo entre salidas": format_values([simulation["salida_s"]], "s"),
            "Nodos": "; ".join(_describe_node(item) for item in thermal["nodos"]),
            "Conductancias": "; ".join(
                f"{item['nodo_a']} a {item['nodo_b']}, "
                f"{format_values([item['conductancia_w_k']], 'W/K')}"
                for item in thermal.get("conductancias", [])
            )
            or "ninguna",
            "Semilla": str(results.attributes["seed"]),
            "ODSS": results.attributes["odss_version"],
            "Python": results.attributes["python_version"],
            "NumPy": libraries["numpy"],
            "SciPy": libraries["scipy"],
        },
        metrics=Table(
            (
                "Nodo",
                "Límites [°C]",
                "Mínima [°C]",
                "Media [°C]",
                "Máxima [°C]",
                "Fuera de límites [min]",
                "Fuera de límites [% del tiempo]",
            ),
            [_node_row(node, t, violations) for node in nodes],
        ),
        charts=[
            Chart(
                name=f"temperatura_{k}",
                title=f"Temperatura de «{node.name}»",
                x_label="Tiempo [h]",
                y_label="Temperatura [°C]",
                series=[Series(node.name, t / 3600.0, node.temperature)],
                limits=[
                    (name, value)
                    for name, value in (("Mínima", node.low), ("Máxima", node.high))
                    if math.isfinite(value)
                ],
                from_zero=False,
            )
            for k, node in enumerate(nodes, start=1)
        ],
    )


def _nodes(results: Results) -> list[_Node]:
    if "ThermalState/temperature" not in results.series:
        raise ValueError("Los resultados no incluyen la temperatura")
    temperature = results.series["ThermalState/temperature"] - _ZERO_CELSIUS
    tables = tomllib.loads(results.attributes["scenario"])["termico"]["nodos"]
    return [
        _Node(
            table["nombre"],
            column,
            float(table.get("temperatura_minima_c", -math.inf)),
            float(table.get("temperatura_maxima_c", math.inf)),
        )
        for table, column in zip(tables, temperature.T, strict=True)
    ]


def _violations(t: Array, node: _Node) -> list[Violation]:
    found = []
    for minimum in (True, False):
        excess = (
            node.low - node.temperature if minimum else node.temperature - node.high
        )
        outside = np.concatenate(([False], excess > 0.0, [False]))
        edges = np.flatnonzero(outside[1:] != outside[:-1]).tolist()
        # Cada periodo va de la salida ``first`` a la anterior a ``after``.
        for first, after in zip(edges[::2], edges[1::2], strict=True):
            worst = first + int(np.argmax(excess[first:after]))
            ongoing = after == len(t)
            found.append(
                Violation(
                    node=node.name,
                    minimum=minimum,
                    start=0.0 if first == 0 else _crossing(t, excess, first),
                    end=float(t[-1]) if ongoing else _crossing(t, excess, after),
                    worst=float(node.temperature[worst]),
                    excess=float(excess[worst]),
                    ongoing=ongoing,
                )
            )
    return sorted(found, key=lambda item: item.start)


def _crossing(t: Array, excess: Array, k: int) -> float:
    """Interpolar el instante en que se cruza el límite antes de la salida ``k``."""
    before, now = excess[k - 1], excess[k]
    return float(t[k - 1] + (t[k] - t[k - 1]) * before / (before - now))


def _limited(node: _Node) -> bool:
    return math.isfinite(node.low) or math.isfinite(node.high)


def _describe(node: _Node) -> str:
    low, high = format_values([node.low]), format_values([node.high])
    if not _limited(node):
        return "sin límites"
    if not math.isfinite(node.high):
        return f"mínimo {low}"
    if not math.isfinite(node.low):
        return f"máximo {high}"
    return f"{low} a {high}"


def _describe_node(table: dict[str, Any]) -> str:
    capacity = format_values([table["capacidad_termica_j_k"]], "J/K")
    initial = format_values([table["temperatura_inicial_c"]], "°C")
    heat = format_values([table.get("calor_interno_w", 0.0)], "W")
    return f"{table['nombre']}, {capacity}, inicio a {initial}, calor interno {heat}"


def _node_row(node: _Node, t: Array, violations: list[Violation]) -> list[str]:
    values = node.temperature
    outside = sum(v.end - v.start for v in violations if v.node == node.name)
    mean = float(np.trapezoid(values, t)) / float(t[-1])
    time = [_fixed(outside / 60.0, 1), _fixed(100.0 * outside / float(t[-1]), 1)]
    return [
        node.name,
        _describe(node),
        *(_fixed(value, 1) for value in (float(min(values)), mean, float(max(values)))),
        *(time if _limited(node) else ["-", "-"]),
    ]


def _violation_row(item: Violation) -> list[str]:
    duration = _fixed((item.end - item.start) / 60.0, 1)
    return [
        item.node,
        "mínimo" if item.minimum else "máximo",
        _fixed(item.start / 3600.0, 2),
        f"{duration} (sin terminar)" if item.ongoing else duration,
        _fixed(item.worst, 1),
        _fixed(item.excess, 1),
    ]


def _fixed(value: float, decimals: int) -> str:
    return f"{value:.{decimals}f}".replace(".", ",")
