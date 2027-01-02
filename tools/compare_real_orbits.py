"""Comparar ODSS con las órbitas medidas de CubeSats de Spire y Planet (VAL-ORB-05).

Los datos no se incluyen en el repositorio. Los de Planet solo permiten usos no
comerciales (CC BY-NC 4.0). Hay que guardar estos cuatro archivos en una carpeta:

- https://data.cosmic.ucar.edu/gnss-ro/spire/noaa/nrt/level1b/2025/060/leoOrb_nrt_2025_060.tar.gz
- https://ephemerides.planet-labs.com/planet_20250301.states
- https://ephemerides.planet-labs.com/planet_20250302.states
- https://ephemerides.planet-labs.com/operational_status_v1.txt

El último se actualiza: con otra versión pueden cambiar los satélites comparados.
Después, desde la raíz (tarda unos cinco minutos):

    uv run python tools/compare_real_orbits.py <carpeta>
"""

import sys
from pathlib import Path

from odss.io.reports import write_report
from odss.models.geopotential import MAX_DEGREE
from odss.validation.real_orbits import (
    compare_all,
    drag_effect,
    read_planet,
    read_spire,
    real_orbit_report,
    select,
)

REPORT = Path(__file__).parents[1] / "docs/validacion/reales.md"


def main() -> None:
    """Escribir el reporte en ``docs/validacion``."""
    folder = Path(sys.argv[1])
    spire, *planet = files = [
        next(folder.rglob(name))
        for name in (
            "leoOrb_nrt_2025_060.tar.gz",
            "planet_20250301.states",
            "planet_20250302.states",
            "operational_status_v1.txt",
        )
    ]
    doves = select(read_planet(*planet))
    orbits = [*select(read_spire(spire)), *doves]
    simple = compare_all(orbits)
    full = compare_all(orbits, degree=MAX_DEGREE)
    solar = compare_all(orbits, degree=MAX_DEGREE, solar=True)
    drag = drag_effect(doves, [x for x in solar if x.orbit.source == "Planet"])
    report = real_orbit_report(simple, full, solar, drag, files)
    write_report(report, REPORT)
    for criterion in report.criteria:
        print(criterion.description, criterion.measured, criterion.passed)


if __name__ == "__main__":
    main()
