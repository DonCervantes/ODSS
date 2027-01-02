"""Generar los reportes que se publican en la documentación.

Ejecutar desde la raíz, para generarlos todos o solo algunos:

    uv run python tools/generate_validation_reports.py
    uv run python tools/generate_validation_reports.py energia
"""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from odss.config import load_scenario
from odss.io.energy_report import energy_by_orbit, energy_report
from odss.io.link_report import link_report
from odss.io.passes import passes_by_station
from odss.io.reports import Report, Table, fingerprint, write_report
from odss.io.results import Results, load_results, run_to_file
from odss.io.thermal_report import thermal_report
from odss.validation.attitude import attitude_report, compare_attitude
from odss.validation.events import compare_events, events_report
from odss.validation.manual import compare_manual, manual_report
from odss.validation.orbit import compare_nodes, node_report
from odss.validation.orekit import compare_orekit, orekit_report
from odss.validation.sensitivity import analyze, sensitivity_report

ROOT = Path(__file__).parents[1]


def attitude() -> Report:
    """Comparar la actitud con Basilisk."""
    scenario = load_scenario(ROOT / "escenarios/frenado_bdot_3u.toml")
    reference = ROOT / "tests/data/basilisk_attitude.json"
    return attitude_report(scenario, reference, compare_attitude(scenario, reference))


def orekit() -> Report:
    """Comparar la órbita con Orekit."""
    folder = ROOT / "tests/data"
    return orekit_report(folder, compare_orekit(folder))


def manual() -> Report:
    """Comparar cuatro resultados con cálculos manuales."""
    return manual_report(compare_manual())


def precession() -> Report:
    """Comparar la precesión del nodo con SGP4."""
    reference = ROOT / "tests/data/sgp4_orbits.json"
    return node_report(reference, compare_nodes(reference))


def events() -> Report:
    """Comparar la sombra y los pases con GMAT."""
    reference = ROOT / "tests/data/gmat_events.json"
    return events_report(reference, compare_events(reference))


def energy() -> Report:
    """Resumir la energía del escenario de ejemplo."""
    return energy_report(simulate("energia_3u"))


def temperature() -> Report:
    """Resumir las temperaturas del escenario de ejemplo."""
    return thermal_report(simulate("termico_3u"))


def link() -> Report:
    """Resumir el enlace de radio del escenario de ejemplo."""
    return link_report(simulate("pases_cu"))


def orbits() -> Report:
    """Comparar las tres órbitas de referencia con el mismo satélite."""
    names = ("mision_400km", "mision_500km", "mision_600km")
    with ProcessPoolExecutor(len(names)) as pool:
        simulations = list(pool.map(simulate, names))
    columns = [compare_orbit(*pair) for pair in zip(names, simulations, strict=True)]
    attributes = simulations[0].attributes
    libraries = json.loads(attributes["libraries"])
    return Report(
        title="Órbitas de referencia",
        summary=(
            "El mismo CubeSat 3U durante un día en las tres órbitas de referencia, con "
            "todos los subsistemas. Cada columna es un escenario: `mision_400km.toml`, "
            "`mision_500km.toml` y `mision_600km.toml`."
        ),
        criteria=[],
        model=[
            "Órbita con J2, arrastre, presión solar y gravedad del Sol y la Luna. "
            "Rotación libre, paneles y batería, tres nodos térmicos y enlace de "
            "bajada.",
            "La energía y el tiempo en sombra son promedios de las órbitas completas.",
            "Las temperaturas son las de las últimas 12 horas, cuando ya no influye la "
            "temperatura inicial.",
        ],
        assumptions=[
            "Los valores del satélite son típicos de un 3U, no los de uno concreto.",
            "El consumo es constante, 2,5 W, y no aumenta al transmitir.",
            "Un solo día: la sombra y las horas de los pases cambian durante el año.",
        ],
        configuration={
            **{
                f"{name}.toml (SHA-256)": fingerprint(results.attributes["scenario"])
                for name, results in zip(names, simulations, strict=True)
            },
            "Orientación terrestre (SHA-256)": f"`{attributes['eop_sha256'][:16]}`",
            "ODSS": attributes["odss_version"],
            "Python": attributes["python_version"],
            "NumPy": libraries["numpy"],
            "SciPy": libraries["scipy"],
        },
        metrics=Table(
            ("Magnitud", "400 km, 51,6°", "500 km, 97,4°", "600 km, 10°"),
            [[label, *(c[label] for c in columns)] for label in columns[0]],
        ),
        charts=[],
    )


def sensitivity() -> Report:
    """Variar los datos supuestos de la misión de 400 km. Tarda unos tres minutos."""
    path = ROOT / "escenarios/mision_400km.toml"
    return sensitivity_report(path, analyze(path))


def compare_orbit(name: str, results: Results) -> dict[str, str]:
    """Calcular las magnitudes de una órbita de referencia."""
    scenario = load_scenario(ROOT / f"escenarios/{name}.toml")
    series, t = results.series, results.t - results.t[0]
    complete = [orbit for orbit in energy_by_orbit(results) if orbit.complete]
    period = np.mean([orbit.end - orbit.start for orbit in complete]) / 60.0
    whole = t <= complete[-1].end
    shadow = period * (1.0 - np.mean(series["SolarIllumination/lit_fraction"][whole]))
    panels, _, battery = series["ThermalState/temperature"][t >= t[-1] - 43200.0].T
    ((station, passes),) = passes_by_station(results).items()
    margins = [
        scenario.link.link.margin(max(p.start_distance, p.end_distance), g_t)
        for p in passes
        for g_t in scenario.link.g_t
    ]
    values = {
        "Duración de la órbita [min]": f"{period:.1f}",
        "Tiempo en sombra por órbita [min]": f"{shadow:.1f}",
        "Energía generada por órbita [Wh]": (
            f"{np.mean([orbit.generated for orbit in complete]) / 3600.0:.2f}"
        ),
        "Energía consumida por órbita [Wh]": (
            f"{np.mean([orbit.consumed for orbit in complete]) / 3600.0:.2f}"
        ),
        "Carga mínima de la batería [%]": (
            f"{100.0 * min(orbit.minimum_charge for orbit in complete):.1f}"
        ),
        "Temperatura de los paneles [°C]": celsius(panels),
        "Temperatura de la batería [°C]": celsius(battery),
        f"Pases sobre {station}": str(len(passes)),
        "Tiempo total de pases [min]": (
            f"{sum(p.end - p.start for p in passes) / 60.0:.1f}"
        ),
        "Margen del enlace en el peor instante [dB]": f"{min(margins):.1f}",
    }
    return {label: value.replace(".", ",") for label, value in values.items()}


def celsius(kelvin: np.ndarray) -> str:
    """Escribir el intervalo de una temperatura."""
    return f"{np.min(kelvin) - 273.15:.1f} a {np.max(kelvin) - 273.15:.1f}"


def simulate(name: str) -> Results:
    """Simular un escenario de ejemplo."""
    with TemporaryDirectory() as folder:
        path = Path(folder) / "resultados.h5"
        run_to_file(load_scenario(ROOT / f"escenarios/{name}.toml"), path)
        return load_results(path)


REPORTS = {
    "orekit": orekit,
    "manuales": manual,
    "actitud": attitude,
    "precesion": precession,
    "eventos": events,
    "energia": energy,
    "temperatura": temperature,
    "enlace": link,
    "orbitas": orbits,
    "sensibilidad": sensitivity,
}


def main() -> None:
    """Escribir los reportes en ``docs/validacion``."""
    for name in sys.argv[1:] or REPORTS:
        report = REPORTS[name]()
        write_report(report, ROOT / f"docs/validacion/{name}.md")
        for criterion in report.criteria:
            print(criterion.case, "cumple" if criterion.passed else "NO CUMPLE")


if __name__ == "__main__":
    main()
