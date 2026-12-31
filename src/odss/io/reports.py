"""Reportes de validación en Markdown, con gráficas en SVG.

El reporte no depende de la fecha ni de la ruta de ejecución: los mismos datos
producen el mismo texto.
"""

import hashlib
import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from numpy.typing import NDArray

Array = NDArray[np.float64]

COLORS = ("#257de0", "#f47230", "#00b894")
"""Colores de las series, en orden fijo. Se distinguen también con daltonismo."""

_TEXT, _MUTED, _GRID = "#191919", "#666666", "#e6e6e6"


@dataclass(frozen=True, slots=True, eq=False)
class Series:
    """Serie de una gráfica.

    Attributes
    ----------
    label
        Nombre en la leyenda.
    x, y
        Datos.
    points
        Dibuja puntos sueltos en lugar de una línea.
    """

    label: str
    x: Array
    y: Array
    points: bool = False


@dataclass(frozen=True, slots=True, eq=False)
class Chart:
    """Gráfica con eje vertical logarítmico.

    Attributes
    ----------
    name
        Nombre del archivo, sin extensión.
    title
        Título, que también describe la imagen a quien no puede verla.
    x_label, y_label
        Nombre y unidad de cada eje.
    series
        De una a tres series.
    limit
        Nombre y valor de una línea de referencia.
    """

    name: str
    title: str
    x_label: str
    y_label: str
    series: Sequence[Series]
    limit: tuple[str, float]


@dataclass(frozen=True, slots=True)
class Criterion:
    """Criterio de aceptación: el valor medido debe ser menor que el límite."""

    case: str
    description: str
    measured: float
    limit: float
    unit: str

    @property
    def passed(self) -> bool:
        """Indica si se cumple. Un valor no finito nunca cumple."""
        return self.measured < self.limit


@dataclass(frozen=True, slots=True, eq=False)
class Table:
    """Tabla de textos ya formateados."""

    header: Sequence[str]
    rows: Sequence[Sequence[str]]


@dataclass(frozen=True, slots=True, eq=False)
class Report:
    """Contenido de un reporte de validación.

    Attributes
    ----------
    title
        Título.
    summary
        Qué se compara y con qué.
    criteria
        Criterios de aceptación.
    model, assumptions
        Modelos usados y supuestos que limitan la conclusión.
    configuration
        Valores que permiten repetir el caso, incluidas la semilla y las versiones.
    metrics
        Tabla de métricas.
    charts
        Gráficas.
    """

    title: str
    summary: str
    criteria: Sequence[Criterion]
    model: Sequence[str]
    assumptions: Sequence[str]
    configuration: dict[str, str]
    metrics: Table
    charts: Sequence[Chart]

    @property
    def identifier(self) -> str:
        """Número de ejecución: depende solo de la configuración."""
        text = "\n".join(f"{k}={v}" for k, v in sorted(self.configuration.items()))
        return hashlib.sha256(text.encode()).hexdigest()[:12]


def write_report(report: Report, path: Path) -> None:
    """Escribir el reporte en ``path`` y sus gráficas en la misma carpeta."""
    path.parent.mkdir(parents=True, exist_ok=True)
    for chart in report.charts:
        _draw(chart, path.with_name(f"{chart.name}.svg"))
    path.write_text(_markdown(report), encoding="utf-8", newline="\n")


def format_number(value: float) -> str:
    """Escribir un número con dos cifras significativas y coma decimal."""
    if value == 0.0 or not math.isfinite(value):
        return f"{value:g}"
    exponent = int(f"{value:.1e}".partition("e")[2])
    if -4 <= exponent < 4:
        return f"{value:.{max(1 - exponent, 0)}f}".replace(".", ",")
    mantissa = f"{value / 10.0**exponent:.1f}".replace(".", ",")
    superscript = str(exponent).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{mantissa} × 10{superscript}"


def _markdown(report: Report) -> str:
    criteria = Table(
        ("Caso", "Criterio", "Medido", "Límite", "Resultado"),
        [
            (
                c.case,
                c.description,
                f"{format_number(c.measured)} {c.unit}",
                f"{format_number(c.limit)} {c.unit}",
                "✔ Cumple" if c.passed else "✘ No cumple",
            )
            for c in report.criteria
        ],
    )
    configuration = Table(("Parámetro", "Valor"), list(report.configuration.items()))
    parts = [
        f"# {report.title}",
        report.summary,
        "## Resultado",
        _table(criteria),
        "## Métricas",
        _table(report.metrics),
        *(f"![{chart.title}]({chart.name}.svg)" for chart in report.charts),
        "## Modelo",
        "\n".join(f"- {item}" for item in report.model),
        "## Supuestos y límites",
        "\n".join(f"- {item}" for item in report.assumptions),
        "## Configuración",
        f"Ejecución `{report.identifier}`, calculada a partir de esta tabla:",
        _table(configuration),
    ]
    return "\n\n".join(parts) + "\n"


def _table(table: Table) -> str:
    rows = [table.header, ["---"] * len(table.header), *table.rows]
    return "\n".join(f"| {' | '.join(row)} |" for row in rows)


def _draw(chart: Chart, path: Path) -> None:
    if not 1 <= len(chart.series) <= len(COLORS):
        raise ValueError(f"Una gráfica admite de 1 a {len(COLORS)} series")
    # Sin fecha y con identificadores fijos, el archivo no cambia si no cambian los
    # datos.
    style: Any = {"svg.hashsalt": "odss", "font.size": 10, "text.color": _TEXT}
    with mpl.rc_context(style):
        figure = Figure(figsize=(8.0, 4.2), layout="constrained")
        axes = figure.add_subplot()
        axes.set_yscale("log")
        name, value = chart.limit
        axes.axhline(value, color=_MUTED, linewidth=1.5, linestyle=(0, (6, 4)))
        axes.annotate(
            f"{name}: {format_number(value)}",
            (0.99, value),
            xycoords=("axes fraction", "data"),
            xytext=(0, 4),
            textcoords="offset points",
            ha="right",
            color=_MUTED,
        )
        for color, series in zip(COLORS, chart.series, strict=False):
            # El eje logarítmico no admite el error nulo del instante inicial.
            visible = series.y > 0.0
            axes.plot(
                series.x[visible],
                series.y[visible],
                color=color,
                label=series.label,
                linewidth=0 if series.points else 2,
                marker="o" if series.points else "",
                markersize=7,
                markeredgecolor="white",
                solid_capstyle="round",
            )
        axes.set_title(chart.title, loc="left", fontsize=11, pad=30)
        axes.set_xlabel(chart.x_label, color=_MUTED)
        axes.set_ylabel(chart.y_label, color=_MUTED)
        axes.margins(x=0.02)
        axes.grid(color=_GRID, linewidth=1)
        axes.set_axisbelow(True)
        axes.tick_params(colors=_MUTED, which="both", length=0)
        axes.spines[:].set_visible(False)
        if len(chart.series) > 1:
            axes.legend(
                loc="lower left",
                bbox_to_anchor=(-0.01, 1.0),
                ncols=len(chart.series),
                frameon=False,
            )
        figure.savefig(path, format="svg", metadata={"Date": None})
    # Matplotlib deja espacios al final de algunas líneas y usa el salto del sistema.
    lines = path.read_text(encoding="utf-8").splitlines()
    text = "\n".join(line.rstrip() for line in lines) + "\n"
    path.write_text(text, encoding="utf-8", newline="\n")
