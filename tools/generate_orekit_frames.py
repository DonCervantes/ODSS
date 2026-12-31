"""Generar las matrices de GCRF a ITRF de referencia con Orekit.

No forma parte de la CI porque necesita Java. Ejecutar desde la raíz:

    uv run --with orekit-jpype python tools/generate_orekit_frames.py
"""

import json
import tempfile
from datetime import datetime
from importlib.metadata import version
from pathlib import Path

import erfa
import orekit_jpype

ROOT = Path(__file__).parents[1]
EOP_FILE = ROOT / "src/odss/core/data/eopc04_2024_2025.txt"
OUTPUT = ROOT / "tests/data/orekit_gcrf_to_itrf.json"
DATES = [
    "2024-01-01T06:00:00+00:00",
    "2024-03-20T03:06:21.500000+00:00",
    "2024-08-15T12:00:00+00:00",
    "2025-02-28T23:59:59+00:00",
    "2025-06-30T17:45:10.250000+00:00",
    "2025-12-30T09:30:00+00:00",
]


def leap_second_file() -> str:
    """Escribir la tabla de segundos intercalares en el formato del USNO."""
    months = "JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC".split()
    lines = []
    for year, month, offset in erfa.leap_seconds.get():
        if year >= 1972:
            jd = sum(erfa.cal2jd(year, month, 1))
            lines.append(
                f" {year} {months[month - 1]}  1 =JD {jd:.1f}  TAI-UTC= {offset:10.7f}"
                "       S + (MJD - 41317.) X 0.0      S"
            )
    return "\n".join(lines) + "\n"


def main() -> None:
    """Calcular los casos y guardarlos en JSON."""
    orekit_jpype.initVM()
    from java.io import File
    from org.orekit.data import DataContext, DirectoryCrawler
    from org.orekit.frames import FramesFactory
    from org.orekit.time import AbsoluteDate, TimeScalesFactory
    from org.orekit.utils import IERSConventions

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        data = Path(folder)
        (data / "tai-utc.dat").write_text(leap_second_file(), encoding="utf-8")
        (data / "eopc04.24").write_text(
            EOP_FILE.read_text(encoding="utf-8"), encoding="utf-8"
        )
        manager = DataContext.getDefault().getDataProvidersManager()
        manager.addProvider(DirectoryCrawler(File(folder)))

        gcrf = FramesFactory.getGCRF()
        # simpleEOP=True omite las mareas subdiarias, igual que ODSS.
        itrf = FramesFactory.getITRF(IERSConventions.IERS_2010, True)
        cases = []
        for text in DATES:
            d = datetime.fromisoformat(text)
            date = AbsoluteDate(
                d.year,
                d.month,
                d.day,
                d.hour,
                d.minute,
                d.second + d.microsecond * 1e-6,
                TimeScalesFactory.getUTC(),
            )
            rotation = gcrf.getStaticTransformTo(itrf, date).getRotation()
            matrix = [[float(v) for v in row] for row in rotation.getMatrix()]
            cases.append({"utc": text, "matrix": matrix})

    orekit = version("orekit-jpype")
    OUTPUT.write_text(
        json.dumps({"source": f"orekit-jpype {orekit}", "cases": cases}, indent=2)
        + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
