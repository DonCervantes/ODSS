"""Generar los reportes que se publican en la documentación.

Ejecutar desde la raíz, para generarlos todos o solo algunos:

    uv run python tools/generate_validation_reports.py
    uv run python tools/generate_validation_reports.py energia
"""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from odss.config import load_scenario
from odss.io.energy_report import energy_report
from odss.io.reports import Report, write_report
from odss.io.results import load_results, run_to_file
from odss.validation.attitude import attitude_report, compare_attitude

ROOT = Path(__file__).parents[1]


def attitude() -> Report:
    """Comparar la actitud con Basilisk."""
    scenario = load_scenario(ROOT / "escenarios/frenado_bdot_3u.toml")
    reference = ROOT / "tests/data/basilisk_attitude.json"
    return attitude_report(scenario, reference, compare_attitude(scenario, reference))


def energy() -> Report:
    """Resumir la energía del escenario de ejemplo."""
    with TemporaryDirectory() as folder:
        path = Path(folder) / "energia.h5"
        run_to_file(load_scenario(ROOT / "escenarios/energia_3u.toml"), path)
        return energy_report(load_results(path))


REPORTS = {"actitud": attitude, "energia": energy}


def main() -> None:
    """Escribir los reportes en ``docs/validacion``."""
    for name in sys.argv[1:] or REPORTS:
        report = REPORTS[name]()
        write_report(report, ROOT / f"docs/validacion/{name}.md")
        for criterion in report.criteria:
            print(criterion.case, "cumple" if criterion.passed else "NO CUMPLE")


if __name__ == "__main__":
    main()
