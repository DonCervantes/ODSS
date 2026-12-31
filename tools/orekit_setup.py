"""Preparar Orekit con los mismos datos de orientación terrestre que ODSS."""

import tempfile
from datetime import datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any

import erfa
import orekit_jpype

ROOT = Path(__file__).parents[1]
EOP_FILE = ROOT / "src/odss/core/data/eopc04_2024_2025.txt"
SOURCE = f"orekit-jpype {version('orekit-jpype')}"


def _leap_second_file() -> str:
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


def start() -> None:
    """Arrancar la máquina virtual y registrar los datos."""
    orekit_jpype.initVM()
    from java.io import File
    from org.orekit.data import DataContext, DirectoryCrawler

    folder = Path(tempfile.mkdtemp(prefix="odss-orekit-"))
    (folder / "tai-utc.dat").write_text(_leap_second_file(), encoding="utf-8")
    (folder / "eopc04.24").write_text(
        EOP_FILE.read_text(encoding="utf-8"), encoding="utf-8"
    )
    manager = DataContext.getDefault().getDataProvidersManager()
    manager.addProvider(DirectoryCrawler(File(str(folder))))


def itrf() -> Any:
    """Obtener el marco ITRF sin mareas subdiarias, igual que ODSS."""
    from org.orekit.frames import FramesFactory
    from org.orekit.utils import IERSConventions

    return FramesFactory.getITRF(IERSConventions.IERS_2010, True)


def absolute_date(text: str) -> Any:
    """Convertir una fecha UTC en formato ISO a una fecha de Orekit."""
    from org.orekit.time import AbsoluteDate, TimeScalesFactory

    d = datetime.fromisoformat(text)
    seconds = d.second + d.microsecond * 1e-6
    utc = TimeScalesFactory.getUTC()
    return AbsoluteDate(d.year, d.month, d.day, d.hour, d.minute, seconds, utc)
