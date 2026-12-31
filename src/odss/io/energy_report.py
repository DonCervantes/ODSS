"""Reporte de energía por órbita, a partir de un archivo de resultados."""

import json
import math
import tomllib
from dataclasses import dataclass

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

CONSERVATION_LIMIT = 0.1
"""Error de conservación admitido por órbita [% de lo generado]. REQ-EPS-002."""

_WATT_HOUR = 3600.0


@dataclass(frozen=True, slots=True)
class OrbitEnergy:
    """Energía de una órbita, o de la parte final que no llega a completarse.

    Attributes
    ----------
    start, end
        Tiempos desde el inicio de los resultados [s].
    complete
        Indica si el satélite da la vuelta completa.
    generated, consumed, lost, discarded, deficit
        Energía de cada término del balance [J]. Se definen en `EnergyBalance`.
    stored
        Cambio de la energía de la batería [J].
    final_charge, minimum_charge
        Estado de carga al final y su valor mínimo [-].
    """

    start: float
    end: float
    complete: bool
    generated: float
    consumed: float
    lost: float
    discarded: float
    deficit: float
    stored: float
    final_charge: float
    minimum_charge: float

    @property
    def residual(self) -> float:
        """Energía que falta o sobra en el balance [J]."""
        supplied = self.generated + self.deficit
        return supplied - self.consumed - self.lost - self.discarded - self.stored


def energy_by_orbit(results: Results) -> list[OrbitEnergy]:
    """Resumir la energía de cada órbita.

    Las órbitas se cuentan desde la posición inicial, por el ángulo que recorre el
    satélite. Entre dos salidas, los valores se interpolan linealmente.

    Raises
    ------
    ValueError
        Si los resultados no incluyen la energía, o si hay menos de dos salidas por
        órbita.
    """
    if "EnergyBalance/generated" not in results.series:
        raise ValueError("Los resultados no incluyen la energía")
    t = results.t - results.t[0]
    angle = _travelled_angle(results)
    # La tolerancia evita perder la última órbita por el redondeo de la suma.
    turns = math.floor(angle[-1] / (2.0 * math.pi) + 1e-9)
    crossings = np.interp(2.0 * math.pi * np.arange(1, turns + 1), angle, t)
    limits = [0.0, *crossings.tolist()]
    if t[-1] - limits[-1] > 1e-3:
        limits.append(float(t[-1]))
    return [
        _summarize(results, t, start, end, k < turns)
        for k, (start, end) in enumerate(zip(limits, limits[1:], strict=False))
    ]


def total_energy(results: Results) -> OrbitEnergy:
    """Resumir la energía de toda la simulación."""
    t = results.t - results.t[0]
    return _summarize(results, t, 0.0, float(t[-1]), False)


def energy_report(results: Results) -> Report:
    """Preparar el reporte de energía por órbita."""
    orbits, total = energy_by_orbit(results), total_energy(results)
    scenario = tomllib.loads(results.attributes["scenario"])
    energy = scenario["energia"]
    checked = [orbit for orbit in orbits if orbit.complete] or [total]
    error = max(
        100.0 * abs(orbit.residual) / (orbit.generated or orbit.consumed or 1.0)
        for orbit in checked
    )
    rows = [
        _row(str(k) if orbit.complete else f"{k} (parcial)", orbit)
        for k, orbit in enumerate(orbits, start=1)
    ]
    hours = (results.t - results.t[0]) / 3600.0
    minimum = 100.0 * float(energy["carga_minima"])
    libraries = json.loads(results.attributes["libraries"])
    return Report(
        title="Energía por órbita",
        summary=(
            "Energía generada, consumida y almacenada en cada órbita. Las órbitas se "
            "cuentan desde la posición inicial del satélite."
        ),
        criteria=[
            Criterion(
                "REQ-EPS-002",
                "Error máximo de conservación por órbita, respecto a lo generado",
                error,
                CONSERVATION_LIMIT,
                "%",
            )
        ],
        model=[
            "Cada panel genera según su ángulo de incidencia, su distancia al Sol y la "
            "sombra cilíndrica de la Tierra.",
            "La generación alimenta primero las cargas. Solo la diferencia pasa por la "
            "batería, con sus pérdidas de carga y descarga.",
            "Con la batería llena, el excedente se descarta. En su carga mínima, la "
            "demanda restante queda sin cubrir.",
        ],
        assumptions=[
            "La eficiencia de los paneles y de la batería es constante: no depende de "
            "la temperatura, de la corriente ni del envejecimiento.",
            "Los paneles no se dan sombra entre ellos.",
            "El consumo es el del modo de operación. El del actuador magnético no se "
            "calcula aparte.",
            "El consumo incluye la demanda que no se cubrió.",
        ],
        configuration={
            "Escenario (SHA-256)": fingerprint(results.attributes["scenario"]),
            "Orientación terrestre (SHA-256)": (
                f"`{results.attributes['eop_sha256'][:16]}`"
            ),
            "Inicio": results.attributes["start"],
            "Duración": format_values([results.t[-1] - results.t[0]], "s"),
            "Intervalo": format_values([scenario["simulacion"]["intervalo_s"]], "s"),
            "Capacidad de la batería": format_values([energy["capacidad_wh"]], "Wh"),
            "Carga inicial y mínima": format_values(
                [100.0 * energy["carga_inicial"], minimum], "%"
            ),
            "Eficiencia de carga y descarga": format_values(
                [energy["eficiencia_carga"], energy["eficiencia_descarga"]]
            ),
            "Paneles": "; ".join(
                f"normal ({format_values(panel['normal'])}), "
                f"{format_values([panel['area_m2']], 'm²')}, "
                f"eficiencia {format_values([panel['eficiencia']])}"
                for panel in energy["paneles"]
            ),
            "Consumo por modo": "; ".join(
                f"{name}, {format_values([load], 'W')}"
                for name, load in energy["modos_w"].items()
            ),
            "Semilla": str(results.attributes["seed"]),
            "ODSS": results.attributes["odss_version"],
            "Python": results.attributes["python_version"],
            "NumPy": libraries["numpy"],
            "SciPy": libraries["scipy"],
        },
        metrics=Table(
            (
                "Órbita",
                "Duración [min]",
                "Generada [Wh]",
                "Consumida [Wh]",
                "Perdida [Wh]",
                "Descartada [Wh]",
                "No cubierta [Wh]",
                "Carga final [%]",
                "Carga mínima [%]",
            ),
            [*rows, _row("**Total**", total)],
        ),
        charts=[
            Chart(
                name="energia_potencia",
                title="Potencia generada y consumida",
                x_label="Tiempo [h]",
                y_label="Potencia [W]",
                series=[
                    Series("Generada", hours, results.series["PowerState/p_gen"]),
                    Series("Consumida", hours, results.series["PowerState/p_load"]),
                ],
            ),
            Chart(
                name="energia_carga",
                title="Estado de carga de la batería",
                x_label="Tiempo [h]",
                y_label="Estado de carga [%]",
                series=[
                    Series("Carga", hours, 100.0 * results.series["PowerState/soc"])
                ],
                limits=[("Carga mínima", minimum)],
            ),
        ],
    )


def _travelled_angle(results: Results) -> Array:
    """Calcular el ángulo recorrido en ECI desde el inicio [rad]."""
    r, v = results.series["OrbitState/r_eci"], results.series["OrbitState/v_eci"]
    rate = np.linalg.norm(np.cross(r, v), axis=1) / np.sum(r**2, axis=1)
    if np.max(rate[:-1] * np.diff(results.t)) > math.pi:
        raise ValueError(
            "Hacen falta al menos dos salidas por órbita: reduce simulacion.salida_s"
        )
    sine = np.linalg.norm(np.cross(r[:-1], r[1:]), axis=1)
    cosine = np.sum(r[:-1] * r[1:], axis=1)
    return np.concatenate(([0.0], np.cumsum(np.arctan2(sine, cosine))))


def _summarize(
    results: Results, t: Array, start: float, end: float, complete: bool
) -> OrbitEnergy:
    def change(name: str) -> float:
        first, last = np.interp([start, end], t, results.series[name])
        return float(last - first)

    charge = results.series["PowerState/soc"]
    first, last = np.interp([start, end], t, charge)
    inside = charge[(t > start) & (t < end)]
    return OrbitEnergy(
        start=start,
        end=end,
        complete=complete,
        generated=change("EnergyBalance/generated"),
        consumed=change("EnergyBalance/consumed"),
        lost=change("EnergyBalance/lost"),
        discarded=change("EnergyBalance/discarded"),
        deficit=change("EnergyBalance/deficit"),
        stored=change("PowerState/energy"),
        final_charge=float(last),
        minimum_charge=float(np.min([first, last, *inside])),
    )


def _row(name: str, orbit: OrbitEnergy) -> list[str]:
    energies = (
        orbit.generated,
        orbit.consumed,
        orbit.lost,
        orbit.discarded,
        orbit.deficit,
    )
    return [
        name,
        _fixed((orbit.end - orbit.start) / 60.0, 1),
        *(_fixed(energy / _WATT_HOUR, 3) for energy in energies),
        _fixed(100.0 * orbit.final_charge, 1),
        _fixed(100.0 * orbit.minimum_charge, 1),
    ]


def _fixed(value: float, decimals: int) -> str:
    return f"{value:.{decimals}f}".replace(".", ",")
