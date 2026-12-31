"""Línea de comandos: ``odss run``, ``odss validate`` y ``odss report``."""

import argparse
import io
import sys
from collections.abc import Callable, Sequence
from pathlib import Path

from odss import __version__
from odss.config import Scenario, ScenarioError, load_scenario

RESULTS_FILE = "resultados.h5"


def main(arguments: Sequence[str] | None = None) -> int:
    """Ejecutar un comando y devolver su código de salida.

    El código es 0 si todo salió bien, 1 si hubo un error, 2 si los argumentos no son
    válidos y 130 si se interrumpió. Un criterio que no se cumple no es un error.
    """
    for stream in (sys.stdout, sys.stderr):
        # Al redirigir la salida, Windows usa otra codificación y daña los acentos.
        if isinstance(stream, io.TextIOWrapper):
            stream.reconfigure(encoding="utf-8")
    options = _parser().parse_args(arguments)
    command: Callable[[argparse.Namespace], int] = options.command
    try:
        return command(options)
    except KeyboardInterrupt:
        _clear_progress()
        return _fail("interrumpido", 130)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="odss",
        description="Simulador de subsistemas de nanosatélites CubeSat.",
        add_help=False,
    )
    options = _options(parser)
    options.add_argument(
        "--version",
        action="version",
        version=f"ODSS {__version__}",
        help="muestra la versión",
    )
    commands = parser.add_subparsers(title="comandos", required=True, metavar="comando")

    def add(name: str, summary: str) -> argparse.ArgumentParser:
        return commands.add_parser(
            name, help=summary, description=f"{summary.capitalize()}.", add_help=False
        )

    run = add("run", "simula un escenario y prepara sus reportes")
    run.set_defaults(command=_run)
    run.add_argument_group("argumentos").add_argument(
        "scenario", type=Path, metavar="escenario.toml", help="escenario"
    )
    _add_output(run, "resultados/<nombre del escenario>")

    validate = add("validate", "revisa uno o más escenarios sin simularlos")
    validate.set_defaults(command=_validate)
    validate.add_argument_group("argumentos").add_argument(
        "scenarios", type=Path, nargs="+", metavar="escenario.toml", help="escenarios"
    )
    _options(validate)

    report = add("report", "prepara los reportes de unos resultados ya guardados")
    report.set_defaults(command=_report)
    report.add_argument_group("argumentos").add_argument(
        "results", type=Path, metavar="resultados.h5", help="archivo de resultados"
    )
    _add_output(report, "la de los resultados")
    return parser


def _options(parser: argparse.ArgumentParser) -> argparse._ArgumentGroup:
    group = parser.add_argument_group("opciones")
    group.add_argument("-h", "--help", action="help", help="muestra esta ayuda")
    return group


def _add_output(parser: argparse.ArgumentParser, default: str) -> None:
    group = _options(parser)
    group.add_argument(
        "-o",
        "--output",
        type=Path,
        metavar="carpeta",
        help=f"carpeta de salida; por defecto, {default}",
    )
    group.add_argument(
        "--force", action="store_true", help="reemplaza los archivos que ya existan"
    )


def _run(options: argparse.Namespace) -> int:
    try:
        scenario = load_scenario(options.scenario)
    except (OSError, ScenarioError) as error:
        return _fail(_describe(error))
    folder: Path = options.output or Path("resultados") / options.scenario.stem
    if folder.exists() and not folder.is_dir():
        return _fail(f"{folder} no es una carpeta")
    if folder.exists() and any(folder.iterdir()) and not options.force:
        return _fail(
            f"la carpeta {folder} no está vacía; usa --force para reemplazar los "
            "archivos o -o para elegir otra"
        )
    # Se importa aquí porque Matplotlib tarda segundos y `validate` no lo necesita.
    from odss.io.results import run_to_file

    path = folder / RESULTS_FILE
    print(f"Simulando {options.scenario.name}: {_summarize(scenario)}")
    try:
        folder.mkdir(parents=True, exist_ok=True)
        run_to_file(scenario, path, overwrite=True, progress=_show_progress)
    except (OSError, ValueError, RuntimeError) as error:
        _clear_progress()
        partial = path.with_name(path.name + ".partial")
        saved = f"\nLo simulado hasta entonces está en {partial}"
        return _fail(_describe(error) + (saved if partial.exists() else ""))
    _clear_progress()
    print(f"Resultados: {path}")
    return _write_reports(path, folder)


def _validate(options: argparse.Namespace) -> int:
    code = 0
    for path in options.scenarios:
        try:
            print(f"{path}: válido. {_summarize(load_scenario(path))}")
        except (OSError, ScenarioError) as error:
            code = _fail(_describe(error))
    return code


def _report(options: argparse.Namespace) -> int:
    folder: Path = options.output or options.results.parent
    existing = [name for name in REPORTS if (folder / f"{name}.md").exists()]
    if existing and not options.force:
        return _fail(
            f"ya existe {folder / existing[0]}.md; usa --force para reemplazar los "
            "reportes o -o para elegir otra carpeta"
        )
    return _write_reports(options.results, folder)


REPORTS = {
    "resumen": "OrbitState/r_eci",
    "energia": "EnergyBalance/generated",
    "temperatura": "ThermalState/temperature",
    "enlace": "LinkBudget/eb_n0",
}
"""Reportes disponibles y la serie que necesita cada uno."""


def _write_reports(path: Path, folder: Path) -> int:
    from odss.io.energy_report import energy_report
    from odss.io.link_report import link_report
    from odss.io.reports import write_report
    from odss.io.results import load_results
    from odss.io.summary_report import summary_report
    from odss.io.thermal_report import thermal_report

    builders = {
        "resumen": summary_report,
        "energia": energy_report,
        "temperatura": thermal_report,
        "enlace": link_report,
    }
    if not path.is_file():
        return _fail(f"no existe el archivo {path}")
    try:
        results = load_results(path)
    except (OSError, ValueError) as error:
        return _fail(f"{path} no es un archivo de resultados válido: {error}")
    code = 0
    for name, needed in REPORTS.items():
        target = folder / f"{name}.md"
        if needed not in results.series:
            if target.exists():
                print(f"Aviso: {target} es de una ejecución anterior")
            continue
        try:
            report = builders[name](results)
            write_report(report, target)
        except (OSError, ValueError) as error:
            code = _fail(f"no se pudo preparar {target}: {_describe(error)}")
            continue
        print(f"Reporte: {target}")
        for criterion in report.criteria:
            verdict = "cumple" if criterion.passed else "NO CUMPLE"
            print(f"  {verdict}: {criterion.description}")
    return code


def _summarize(scenario: Scenario) -> str:
    parts = {
        "órbita": True,
        "actitud": scenario.attitude is not None,
        "control B-dot": scenario.control is not None,
        "energía": scenario.power is not None,
        "temperatura": scenario.thermal is not None,
        "estaciones": bool(scenario.stations),
        "enlace": scenario.link is not None,
    }
    included = ", ".join(name for name, active in parts.items() if active)
    start = f"{scenario.start:%Y-%m-%d %H:%M %Z}"
    return f"{scenario.duration / 3600.0:.4g} h desde {start} ({included})"


def _describe(error: Exception) -> str:
    if isinstance(error, FileNotFoundError):
        return f"no existe el archivo {error.filename}"
    return str(error)


def _show_progress(fraction: float) -> None:
    # Solo en una terminal: en un archivo o en la CI llenaría el registro.
    if sys.stderr.isatty():
        print(f"\r{100.0 * fraction:3.0f} %", end="", file=sys.stderr, flush=True)


def _clear_progress() -> None:
    if sys.stderr.isatty():
        print("\r     \r", end="", file=sys.stderr, flush=True)


def _fail(message: str, code: int = 1) -> int:
    print(f"Error: {message}", file=sys.stderr)
    return code
