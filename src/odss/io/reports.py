"""Reportes en Markdown, con gráficas en SVG.

El reporte no depende de la fecha ni de la ruta de ejecución: los mismos datos
producen el mismo texto.
"""

import hashlib
import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import numpy as np
from matplotlib.axes import Axes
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
    """Gráfica de una a tres series.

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
    limits
        Nombre y valor de cada línea de referencia.
    log
        Usa un eje vertical logarítmico.
    from_zero
        Empieza el eje vertical lineal en cero.
    """

    name: str
    title: str
    x_label: str
    y_label: str
    series: Sequence[Series]
    limits: Sequence[tuple[str, float]] = ()
    log: bool = False
    from_zero: bool = True


@dataclass(frozen=True, slots=True)
class RangeChart:
    """Gráfica de barras horizontales: el intervalo de un resultado en cada fila.

    Attributes
    ----------
    name, title, x_label
        Como en `Chart`.
    nominal
        Valor de la línea vertical de referencia.
    rows
        Nombre, mínimo y máximo de cada barra, de arriba abajo.
    """

    name: str
    title: str
    x_label: str
    nominal: float
    rows: Sequence[tuple[str, float, float]]


@dataclass(frozen=True, slots=True)
class Criterion:
    """Criterio de aceptación: el valor medido debe ser menor que el límite.

    Con ``inclusive`` también puede ser igual.
    """

    case: str
    description: str
    measured: float
    limit: float
    unit: str
    inclusive: bool = False

    @property
    def passed(self) -> bool:
        """Indica si se cumple. Un valor no finito nunca cumple."""
        if self.inclusive and self.measured == self.limit:
            return True
        return self.measured < self.limit


@dataclass(frozen=True, slots=True, eq=False)
class Table:
    """Tabla de textos ya formateados."""

    header: Sequence[str]
    rows: Sequence[Sequence[str]]


@dataclass(frozen=True, slots=True, eq=False)
class Report:
    """Contenido de un reporte.

    Attributes
    ----------
    title
        Título.
    summary
        Qué se compara y con qué.
    criteria
        Criterios de aceptación. Puede no haber ninguno.
    model, assumptions
        Modelos usados y supuestos que limitan la conclusión.
    configuration
        Valores que permiten repetir el caso, incluidas la semilla y las versiones.
    metrics
        Tabla de métricas.
    details
        Otras tablas, con su título.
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
    charts: Sequence[Chart | RangeChart]
    details: Sequence[tuple[str, Table]] = ()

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


def format_values(values: Iterable[float], unit: str = "") -> str:
    """Escribir una lista de números con hasta cinco cifras y su unidad."""
    # Con punto y coma, porque la coma separa los decimales.
    text = "; ".join(f"{value:.5g}".replace(".", ",") for value in values)
    return f"{text} {unit}".rstrip()


def fingerprint(text: str) -> str:
    """Escribir los primeros 16 dígitos del SHA-256 de un texto."""
    return f"`{hashlib.sha256(text.encode()).hexdigest()[:16]}`"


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
        *(["## Resultado", _table(criteria)] if report.criteria else []),
        *(f"## {title}\n\n{_table(table)}" for title, table in report.details),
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


def _draw(chart: Chart | RangeChart, path: Path) -> None:
    # Sin fecha y con identificadores fijos, el archivo no cambia si no cambian los
    # datos.
    style: Any = {"svg.hashsalt": "odss", "font.size": 10, "text.color": _TEXT}
    with mpl.rc_context(style):
        figure = Figure(layout="constrained")
        axes = figure.add_subplot()
        if isinstance(chart, Chart):
            figure.set_size_inches(8.0, 4.2)
            _draw_series(chart, axes)
        else:
            figure.set_size_inches(8.0, 1.2 + 0.36 * len(chart.rows))
            _draw_ranges(chart, axes)
        axes.set_xlabel(chart.x_label, color=_MUTED)
        axes.set_axisbelow(True)
        axes.tick_params(colors=_MUTED, which="both", length=0)
        axes.spines[:].set_visible(False)
        figure.savefig(path, format="svg", metadata={"Date": None})
    # Matplotlib deja espacios al final de algunas líneas y usa el salto del sistema.
    lines = path.read_text(encoding="utf-8").splitlines()
    text = "\n".join(line.rstrip() for line in lines) + "\n"
    path.write_text(text, encoding="utf-8", newline="\n")


def _draw_ranges(chart: RangeChart, axes: Axes) -> None:
    labels, low, high = zip(*chart.rows, strict=True)
    rows = range(len(labels))
    widths = np.subtract(high, low)
    axes.barh(rows, widths, left=low, height=0.55, color=COLORS[0])
    axes.axvline(chart.nominal, color=_TEXT, linewidth=1.5)
    axes.set_yticks(rows, labels)
    axes.invert_yaxis()
    axes.set_title(chart.title, loc="left", fontsize=11, pad=10)
    # Sin esto, la barra más larga queda pegada al borde.
    axes.use_sticky_edges = False
    axes.margins(x=0.04)
    axes.grid(axis="x", color=_GRID, linewidth=1)


def _draw_series(chart: Chart, axes: Axes) -> None:
    if not 1 <= len(chart.series) <= len(COLORS):
        raise ValueError(f"Una gráfica admite de 1 a {len(COLORS)} series")
    for name, value in chart.limits:
        axes.axhline(value, color=_MUTED, linewidth=1.5, linestyle=(0, (6, 4)))
        # En el margen derecho, para que ninguna serie cruce el texto.
        axes.annotate(
            f"{name}\n{format_number(value)}",
            (1.0, value),
            xycoords=("axes fraction", "data"),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
            color=_MUTED,
        )
    for color, series in zip(COLORS, chart.series, strict=False):
        # El eje logarítmico no admite el error nulo del instante inicial.
        visible = series.y > (0.0 if chart.log else -math.inf)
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
    if chart.log:
        axes.set_yscale("log")
    elif chart.from_zero:
        # Si los datos casi no varían, el margen automático corta la línea.
        top = max(axes.get_ylim()[1], 1.05 * axes.dataLim.y1)
        axes.set_ylim(0.0, top)
    several = len(chart.series) > 1
    # Deja sitio a la leyenda, que va entre el título y los ejes.
    axes.set_title(chart.title, loc="left", fontsize=11, pad=30 if several else 10)
    axes.set_ylabel(chart.y_label, color=_MUTED)
    axes.margins(x=0.02)
    axes.grid(color=_GRID, linewidth=1)
    if several:
        axes.legend(
            loc="lower left",
            bbox_to_anchor=(-0.01, 1.0),
            ncols=len(chart.series),
            frameon=False,
        )
