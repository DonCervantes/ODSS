"""Generar con Orekit el campo magnético de referencia, con IGRF-14.

Descarga los coeficientes de NOAA. No forma parte de la CI porque necesita Java e
internet. Ejecutar desde la raíz:

    uv run --with orekit-jpype python tools/generate_orekit_magnetic.py
"""

import json
import math
import random
import tempfile
import urllib.request
from pathlib import Path

import orekit_setup

OUTPUT = orekit_setup.ROOT / "tests/data/orekit_magnetic.json"
URL = "https://www.ngdc.noaa.gov/IAGA/vmod/coeffs/igrf14coeffs.txt"
EPOCH = 2025.0
DATES = [
    "2024-02-01T06:00:00+00:00",
    "2024-11-20T21:15:00+00:00",
    "2025-06-30T17:45:00+00:00",
]
POINTS_PER_DATE = 100


def coefficients() -> dict[tuple[str, int, int], float]:
    """Descargar los coeficientes de la época [nT]."""
    with urllib.request.urlopen(URL, timeout=60) as response:
        lines = response.read().decode("ascii").splitlines()
    header = next(line.split() for line in lines if line.startswith("g/h"))
    column = header.index(f"{EPOCH}")
    rows = [line.split() for line in lines if line[:2] in ("g ", "h ")]
    return {(row[0], int(row[1]), int(row[2])): float(row[column]) for row in rows}


def model_file(table: dict[tuple[str, int, int], float], degree: int) -> str:
    """Escribir los coeficientes en el formato que lee Orekit."""
    header = f"IGRF14 {EPOCH} {degree} 0 0 {EPOCH} {EPOCH + 5.0} -1.0 600.0 IGRF14 0"
    lines = ["   " + header]
    for n in range(1, degree + 1):
        for m in range(n + 1):
            g, h = table["g", n, m], table.get(("h", n, m), 0.0)
            lines.append(f"{n} {m} {g} {h} 0.0 0.0 IGRF14 {len(lines)}")
    return "\n".join(lines) + "\n"


def main() -> None:
    """Calcular el campo en puntos al azar de la órbita baja, en GCRF."""
    orekit_setup.start()
    from java.io import File
    from org.hipparchus.geometry.euclidean.threed import Vector3D
    from org.orekit.bodies import OneAxisEllipsoid
    from org.orekit.data import DataContext, DirectoryCrawler
    from org.orekit.frames import FramesFactory
    from org.orekit.utils import Constants

    table = coefficients()
    folder = Path(tempfile.mkdtemp(prefix="odss-igrf-"))
    # Orekit lee dos modelos con el mismo formato: uno lleva solo el dipolo.
    (folder / "WMM.COF").write_text(model_file(table, 1), "ascii")
    (folder / "IGRF.COF").write_text(model_file(table, 13), "ascii")
    manager = DataContext.getDefault().getDataProvidersManager()
    manager.addProvider(DirectoryCrawler(File(str(folder))))
    factory = DataContext.getDefault().getGeoMagneticFields()
    models = {"dipole": factory.getWMM(EPOCH), "igrf": factory.getIGRF(EPOCH)}

    gcrf = FramesFactory.getGCRF()
    itrf = orekit_setup.itrf()
    earth = OneAxisEllipsoid(
        Constants.WGS84_EARTH_EQUATORIAL_RADIUS,
        Constants.WGS84_EARTH_FLATTENING,
        itrf,
    )
    rng = random.Random(14)
    cases = []
    for text in DATES:
        date = orekit_setup.absolute_date(text)
        rotation = itrf.getStaticTransformTo(gcrf, date).getRotation()
        for _ in range(POINTS_PER_DATE):
            z, longitude = rng.uniform(-1.0, 1.0), rng.uniform(0.0, math.tau)
            distance = 6378137.0 + rng.uniform(300e3, 1000e3)
            rho = distance * math.sqrt(1.0 - z * z)
            x, y = rho * math.cos(longitude), rho * math.sin(longitude)
            position = Vector3D(x, y, distance * z)
            point = earth.transform(position, itrf, date)
            row = {"utc": text, "r_eci": _list(rotation.applyTo(position))}
            for name, model in models.items():
                # Orekit devuelve norte, este y abajo [T] y pide la altitud en m.
                field = model.calculateField(
                    point.getLatitude(), point.getLongitude(), point.getAltitude()
                ).getFieldVector()
                fixed = Vector3D(
                    field.getX(), point.getNorth(),
                    field.getY(), point.getEast(),
                    -field.getZ(), point.getZenith(),
                )  # fmt: skip
                row[name] = _list(rotation.applyTo(fixed))
            cases.append(row)
    data = {"source": f"{orekit_setup.SOURCE}, IGRF-14 ({URL})", "cases": cases}
    OUTPUT.write_text(json.dumps(data, indent=1) + "\n", "utf-8", newline="\n")


def _list(vector: object) -> list[float]:
    return [float(v) for v in vector.toArray()]  # type: ignore[attr-defined]


if __name__ == "__main__":
    main()
