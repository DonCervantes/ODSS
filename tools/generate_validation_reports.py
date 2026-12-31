"""Generar los reportes de validación que se publican en la documentación.

Ejecutar desde la raíz:

    uv run python tools/generate_validation_reports.py
"""

from pathlib import Path

from odss.config import load_scenario
from odss.io.reports import write_report
from odss.validation.attitude import attitude_report, compare_attitude

ROOT = Path(__file__).parents[1]


def main() -> None:
    """Escribir todos los reportes en ``docs/validacion``."""
    scenario = load_scenario(ROOT / "escenarios/frenado_bdot_3u.toml")
    reference = ROOT / "tests/data/basilisk_attitude.json"
    report = attitude_report(scenario, reference, compare_attitude(scenario, reference))
    write_report(report, ROOT / "docs/validacion/actitud.md")
    for criterion in report.criteria:
        print(criterion.case, "cumple" if criterion.passed else "NO CUMPLE")


if __name__ == "__main__":
    main()
