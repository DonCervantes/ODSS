"""Generar las matrices de GCRF a ITRF de referencia con Orekit.

No forma parte de la CI porque necesita Java. Ejecutar desde la raíz:

    uv run --with orekit-jpype python tools/generate_orekit_frames.py
"""

import json

import orekit_setup

OUTPUT = orekit_setup.ROOT / "tests/data/orekit_gcrf_to_itrf.json"
DATES = [
    "2024-01-01T06:00:00+00:00",
    "2024-03-20T03:06:21.500000+00:00",
    "2024-08-15T12:00:00+00:00",
    "2025-02-28T23:59:59+00:00",
    "2025-06-30T17:45:10.250000+00:00",
    "2025-12-30T09:30:00+00:00",
]


def main() -> None:
    """Calcular los casos y guardarlos en JSON."""
    orekit_setup.start()
    from org.orekit.frames import FramesFactory

    gcrf = FramesFactory.getGCRF()
    itrf = orekit_setup.itrf()
    cases = []
    for text in DATES:
        date = orekit_setup.absolute_date(text)
        rotation = gcrf.getStaticTransformTo(itrf, date).getRotation()
        matrix = [[float(v) for v in row] for row in rotation.getMatrix()]
        cases.append({"utc": text, "matrix": matrix})
    OUTPUT.write_text(
        json.dumps({"source": orekit_setup.SOURCE, "cases": cases}, indent=2) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
