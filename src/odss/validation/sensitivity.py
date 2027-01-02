"""Sensibilidad de los resultados de una misión a los datos supuestos del satélite.

Cambia un dato cada vez, de un extremo a otro de su intervalo, y repite la
simulación con los demás en su valor nominal. Muestra qué datos conviene conocer
mejor. No mide el efecto de cambiar varios a la vez ni da una incertidumbre
estadística.
"""

import math
import re
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from odss.config import Scenario, load_scenario
from odss.io.energy_report import energy_by_orbit
from odss.io.passes import passes_by_station
from odss.io.reports import RangeChart, Report, Table, fingerprint, format_values
from odss.io.results import Results, load_results, run_to_file

_NUMBER = r"[-+]?\d[\d_]*(?:\.\d+)?(?:[eE][-+]?\d+)?"


@dataclass(frozen=True, slots=True)
class Field:
    """Campo de un escenario.

    Attributes
    ----------
    name
        Nombre del campo.
    index
        Posición, desde cero, si solo cambia una de sus apariciones.
    """

    name: str
    index: int | None = None


@dataclass(frozen=True, slots=True)
class Parameter:
    """Dato que se varía.

    Attributes
    ----------
    label, unit
        Nombre y unidad.
    fields
        Campos del escenario. El primero da el valor nominal, y los demás cambian en
        la misma proporción. El valor de un vector es su módulo.
    values
        Valores que se prueban, en orden creciente.
    reason
        Origen del intervalo.
    only_link
        Solo afecta al balance del enlace, así que no hace falta repetir la
        simulación.
    """

    label: str
    unit: str
    fields: tuple[Field, ...]
    values: tuple[float, ...]
    reason: str
    only_link: bool = False


@dataclass(frozen=True, slots=True)
class Output:
    """Resultado que se compara."""

    label: str
    unit: str
    decimals: int


OUTPUTS = {
    "energy": Output("Energía sobrante por órbita", "Wh", 2),
    "discharge": Output("Mayor descarga de la batería", "%", 1),
    "battery": Output("Temperatura mínima de la batería", "°C", 1),
    "panels": Output("Temperatura máxima de los paneles", "°C", 1),
    "decay": Output("Pérdida de altitud", "m/día", 0),
    "margin": Output("Margen del enlace en el peor instante", "dB", 1),
}

MISSION_PARAMETERS = (
    Parameter(
        "Nodo ascendente de la órbita",
        "°",
        (Field("raan_deg"),),
        tuple(range(0, 360, 45)),
        "Todos los posibles. Equivale a cambiar la hora de lanzamiento.",
    ),
    Parameter(
        "Arrastre, como área equivalente",
        "m²",
        (Field("area_arrastre_m2"),),
        (0.013, 0.117),
        "De un tercio al triple, sobre todo por la actividad solar.",
    ),
    Parameter(
        "Velocidad de giro",
        "°/s",
        (Field("velocidad_angular_deg_s"),),
        (0.25, 1.0),
        "Supuesto: alrededor de la mitad y el doble.",
    ),
    Parameter(
        "Eficiencia de los paneles",
        "",
        (Field("eficiencia"),),
        (0.24, 0.30),
        "Supuesto. El máximo es el de la celda, sin otras pérdidas.",
    ),
    Parameter(
        "Consumo, que también es calor interno",
        "W",
        (Field("reposo"), Field("calor_interno_w")),
        (2.0, 3.0),
        "Supuesto: ±20 %.",
    ),
    Parameter(
        "Capacidad de la batería",
        "Wh",
        (Field("capacidad_wh"),),
        (34.4, 51.6),
        "Supuesto: ±20 %.",
    ),
    Parameter(
        "Eficiencia de carga y de descarga",
        "",
        (Field("eficiencia_carga"), Field("eficiencia_descarga")),
        (0.90, 0.99),
        "Supuesto.",
    ),
    Parameter(
        "Absortividad exterior",
        "",
        (Field("absortividad"),),
        (0.60, 0.80),
        "Supuesto: ±0,10.",
    ),
    Parameter(
        "Emisividad exterior",
        "",
        (Field("emisividad"),),
        (0.80, 0.90),
        "Supuesto: ±0,05.",
    ),
    Parameter(
        "Conductancia entre paneles y estructura",
        "W/K",
        (Field("conductancia_w_k", 0),),
        (0.5, 2.0),
        "Supuesto: la mitad y el doble.",
    ),
    Parameter(
        "Conductancia entre estructura y batería",
        "W/K",
        (Field("conductancia_w_k", 1),),
        (0.1, 0.4),
        "Supuesto: la mitad y el doble.",
    ),
    Parameter(
        "Capacidad térmica, en los paneles",
        "J/K",
        (Field("capacidad_termica_j_k"),),
        (560.0, 840.0),
        "Supuesto: ±20 %.",
    ),
    Parameter(
        "Albedo de la Tierra",
        "",
        (Field("albedo"),),
        (0.25, 0.35),
        "Guía GD-AP-2301 de la NASA.",
    ),
    Parameter(
        "Infrarrojo de la Tierra",
        "W/m²",
        (Field("infrarrojo_tierra_w_m2"),),
        (214.0, 267.0),
        "Guía GD-AP-2301 de la NASA, tabla 1.",
    ),
    Parameter(
        "Potencia de transmisión",
        "W",
        (Field("potencia_w"),),
        (0.5, 2.0),
        "Supuesto: la mitad y el doble.",
        only_link=True,
    ),
    Parameter(
        "Ganancia de la antena del satélite",
        "dBi",
        (Field("ganancia_antena_dbi"),),
        (-5.0, 2.0),
        "Supuesto, según hacia dónde apunte.",
        only_link=True,
    ),
    Parameter(
        "Pérdida entre el transmisor y la antena",
        "dB",
        (Field("perdida_linea_db"),),
        (0.5, 2.0),
        "Supuesto: la mitad y el doble.",
        only_link=True,
    ),
    Parameter(
        "Otras pérdidas del enlace",
        "dB",
        (Field("otras_perdidas_db"),),
        (3.0, 8.0),
        "Supuesto.",
        only_link=True,
    ),
    Parameter(
        "G/T de la estación",
        "dB/K",
        (Field("g_t_db_k"),),
        (-17.0, -8.0),
        "Supuesto, según la antena y el ruido local.",
        only_link=True,
    ),
    Parameter(
        "Eb/N0 requerido",
        "dB",
        (Field("eb_n0_requerido_db"),),
        (10.0, 14.0),
        "Supuesto: ±2 dB.",
        only_link=True,
    ),
)
"""Datos de los escenarios ``mision_*.toml`` y sus intervalos."""


@dataclass(frozen=True, slots=True)
class Effect:
    """Resultados al variar un dato.

    Attributes
    ----------
    parameter
        Dato.
    nominal
        Valor nominal del dato.
    outcomes
        Resultados con cada uno de sus valores, con las claves de ``OUTPUTS``.
    """

    parameter: Parameter
    nominal: float
    outcomes: tuple[dict[str, float], ...]


@dataclass(frozen=True, slots=True)
class Analysis:
    """Resultados nominales y efecto de cada dato."""

    nominal: dict[str, float]
    effects: tuple[Effect, ...]


def nominal_value(text: str, parameter: Parameter) -> float:
    """Leer el valor nominal de un dato en el texto de un escenario."""
    numbers = re.findall(_NUMBER, _find(text, parameter.fields[0])[0][2])
    return float(numbers[0]) if len(numbers) == 1 else math.hypot(*map(float, numbers))


def change_parameter(text: str, parameter: Parameter, value: float) -> str:
    """Escribir el escenario con otro valor de un dato.

    Raises
    ------
    ValueError
        Si el escenario no tiene alguno de los campos.
    """
    nominal = nominal_value(text, parameter)

    def change(number: re.Match[str]) -> str:
        old = float(number[0])
        return repr(value if nominal == 0.0 else old * (value / nominal))

    for field in parameter.fields:
        for match in reversed(_find(text, field)):
            new = re.sub(_NUMBER, change, match[2])
            text = text[: match.start(2)] + new + text[match.end(2) :]
    return text


def measure(scenario: Scenario, results: Results) -> dict[str, float]:
    """Calcular los resultados que se comparan, con las claves de ``OUTPUTS``.

    Las temperaturas son las de la segunda mitad, cuando ya no influye la inicial.
    El enlace se toma del escenario, y no de los resultados.
    """
    t, series = results.t - results.t[0], results.series
    orbits = [orbit for orbit in energy_by_orbit(results) if orbit.complete]
    if len(orbits) < 2:
        raise ValueError("La simulación debe durar al menos dos órbitas")
    settled = series["ThermalState/temperature"][t >= t[-1] / 2.0] - 273.15
    # El promedio de una órbita quita la oscilación del semieje mayor por J2.
    first, last = (
        np.mean(series["OsculatingElements/a"][(t >= o.start) & (t < o.end)])
        for o in (orbits[0], orbits[-1])
    )
    charge = series["PowerState/soc"]
    if scenario.link is None:
        raise ValueError("El escenario no tiene enlace")
    margins = [
        float(scenario.link.link.margin(max(p.start_distance, p.end_distance), g_t))
        for passes, g_t in zip(
            passes_by_station(results).values(), scenario.link.g_t, strict=True
        )
        for p in passes
    ]
    return {
        "energy": float(np.mean([o.generated - o.consumed for o in orbits])) / 3600.0,
        "discharge": 100.0 * float(np.max(np.maximum.accumulate(charge) - charge)),
        "battery": float(np.min(settled[:, -1])),
        "panels": float(np.max(settled[:, 0])),
        "decay": float(first - last) * 86400.0 / (orbits[-1].start - orbits[0].start),
        # Sin pases no hay enlace que evaluar.
        "margin": min(margins, default=math.nan),
    }


def analyze(
    path: Path, parameters: Sequence[Parameter] = MISSION_PARAMETERS, workers: int = 4
) -> Analysis:
    """Simular el escenario nominal y cada variación.

    El primer nodo térmico del escenario deben ser los paneles, y el último, la
    batería.

    Parameters
    ----------
    path
        Escenario nominal.
    parameters
        Datos que se varían.
    workers
        Simulaciones simultáneas. Cada una ocupa unos 150 MB de memoria.
    """
    text = load_scenario(path).source
    cases: list[tuple[str, tuple[str, ...]]] = [(text, (text,))]
    for parameter in parameters:
        changed = tuple(change_parameter(text, parameter, v) for v in parameter.values)
        if parameter.only_link:
            # La misma simulación sirve para cada balance del enlace.
            cases[0] = (text, cases[0][1] + changed)
        else:
            cases += [(source, (source,)) for source in changed]
    with ProcessPoolExecutor(workers) as pool:
        first, *others = pool.map(_run, cases)
    nominal, links, runs = first[0], iter(first[1:]), iter(others)
    return Analysis(
        nominal,
        tuple(
            Effect(
                parameter,
                nominal_value(text, parameter),
                tuple(
                    next(links) if parameter.only_link else next(runs)[0]
                    for _ in parameter.values
                ),
            )
            for parameter in parameters
        ),
    )


def sensitivity_report(path: Path, analysis: Analysis) -> Report:
    """Preparar el reporte, con los datos de mayor efecto en cada resultado."""
    scenario = load_scenario(path)
    return Report(
        title="Sensibilidad a los datos supuestos",
        summary=(
            f"Cuánto cambian los resultados de `{path.name}` al variar cada dato "
            "supuesto entre los extremos de su intervalo, con los demás en su valor "
            "nominal."
        ),
        criteria=[],
        details=[
            (
                "Resultados nominales",
                Table(
                    ("Resultado", "Valor nominal"),
                    [
                        (
                            f"{output.label} [{output.unit}]",
                            _fixed(analysis.nominal[key], output.decimals),
                        )
                        for key, output in OUTPUTS.items()
                    ],
                ),
            ),
            (
                "Datos e intervalos",
                Table(
                    ("Dato", "Nominal", "Intervalo", "Origen del intervalo"),
                    [
                        (
                            _name(effect.parameter),
                            format_values([float(f"{effect.nominal:.3g}")]),
                            " a ".join(
                                format_values([effect.parameter.values[k]])
                                for k in (0, -1)
                            ),
                            effect.parameter.reason,
                        )
                        for effect in analysis.effects
                    ],
                ),
            ),
        ],
        metrics=Table(
            (
                "Dato",
                *(f"{output.label} [{output.unit}]" for output in OUTPUTS.values()),
            ),
            [
                [effect.parameter.label, *(_cell(effect, key) for key in OUTPUTS)]
                for effect in analysis.effects
            ],
        ),
        # Una sola barra no compara nada: basta la tabla.
        charts=[
            chart
            for chart in (_chart(analysis, key) for key in OUTPUTS)
            if len(chart.rows) > 1
        ],
        model=[
            "`a → b` es el resultado con el valor menor y con el valor mayor del dato. "
            "En el nodo, `a … b` son el mínimo y el máximo de los ocho valores. Una "
            "raya indica que el resultado no cambia con los decimales de la tabla.",
            "En las gráficas, la línea vertical es el resultado nominal. Solo aparecen "
            "los datos que cambian el resultado, de mayor a menor efecto.",
            "Cada caso repite la simulación completa, salvo los del enlace, que solo "
            "cambian su balance.",
            "La energía sobrante es la generada menos la consumida. La descarga es la "
            "mayor caída de la carga desde un máximo anterior: no depende de la carga "
            "inicial, salvo que la batería se llene.",
            "Las temperaturas son las de la segunda mitad de la simulación.",
            "La capacidad térmica de los demás nodos cambia en la misma proporción que "
            "la de los paneles.",
            "La densidad, el área y el coeficiente de arrastre se multiplican, así que "
            "un cambio de cualquiera equivale a uno del área.",
        ],
        assumptions=[
            "Casi todos los intervalos son supuestos. El orden de los datos depende de "
            "ellos: conviene ajustarlos a cada satélite.",
            "Varía un dato cada vez. Varios cambios a la vez pueden sumarse, y el caso "
            "más desfavorable puede ser peor que cualquiera de los mostrados.",
            "La absortividad y la eficiencia de los paneles varían por separado. En "
            "una celda real, la luz que se convierte en electricidad no la calienta.",
            "Los resultados valen para esta órbita y esta fecha.",
            "No incluye los errores de los propios modelos, como el arrastre con área "
            "constante.",
        ],
        configuration={
            f"{path.name} (SHA-256)": fingerprint(scenario.source),
            "Datos e intervalos (SHA-256)": fingerprint(
                repr([effect.parameter for effect in analysis.effects])
            ),
            "Orientación terrestre (SHA-256)": (
                f"`{scenario.dynamics.eop.sha256[:16]}`"
            ),
        },
    )


def _run(case: tuple[str, tuple[str, ...]]) -> list[dict[str, float]]:
    """Simular un escenario y evaluarlo con cada uno de los textos."""
    source, evaluated = case
    with TemporaryDirectory() as folder:
        path, output = Path(folder) / "escenario.toml", Path(folder) / "resultados.h5"
        scenarios = []
        for text in (source, *evaluated):
            path.write_text(text, encoding="utf-8")
            scenarios.append(load_scenario(path))
        run_to_file(scenarios[0], output)
        results = load_results(output)
    return [measure(scenario, results) for scenario in scenarios[1:]]


def _find(text: str, field: Field) -> list[re.Match[str]]:
    value = rf"{_NUMBER}|\[[^\]#]*\]"
    pattern = rf"^({re.escape(field.name)}\s*=\s*)({value})"
    found = list(re.finditer(pattern, text, re.MULTILINE))
    if field.index is not None:
        found = found[field.index : field.index + 1]
    if not found:
        raise ValueError(f"El escenario no tiene el campo {field.name}")
    return found


def _name(parameter: Parameter) -> str:
    return (
        f"{parameter.label} [{parameter.unit}]" if parameter.unit else parameter.label
    )


def _fixed(value: float, decimals: int) -> str:
    return f"{value:.{decimals}f}".replace(".", ",")


def _cell(effect: Effect, key: str) -> str:
    values = [outcome[key] for outcome in effect.outcomes]
    several = len(values) > 2
    ends = (min(values), max(values)) if several else (values[0], values[-1])
    low, high = (_fixed(value, OUTPUTS[key].decimals) for value in ends)
    return "—" if low == high else f"{low} {'…' if several else '→'} {high}"


def _chart(analysis: Analysis, key: str) -> RangeChart:
    output = OUTPUTS[key]
    nominal = analysis.nominal[key]
    rows = []
    for effect in analysis.effects:
        if _cell(effect, key) != "—":
            values = [nominal, *(outcome[key] for outcome in effect.outcomes)]
            rows.append((effect.parameter.label, min(values), max(values)))
    rows.sort(key=lambda row: row[1] - row[2])
    return RangeChart(
        f"sensibilidad_{key}",
        output.label,
        f"Resultado [{output.unit}]",
        nominal,
        rows,
    )
