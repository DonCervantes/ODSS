"""Obtener de JPL Horizons posiciones de referencia del Sol y de la Luna.

Requiere conexión a internet. No se ejecuta en la integración continua.
"""

import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

OUTPUT = Path(__file__).parents[1] / "tests/data/horizons_bodies.json"
URL = "https://ssd.jpl.nasa.gov/api/horizons.api"
BODIES = {"sun": "10", "moon": "301"}
# Cada 29 días en 2024 y 2025, para recorrer las fases de la Luna y las estaciones,
# y una fecha cada 10 años de 1960 a 2090.
DATES = [2460310.5 + 29.0 * k for k in range(26)]
DATES += [2436934.5 + 3652.5 * k for k in range(14)]
DATES.sort()  # Horizons devuelve las fechas en orden.


def positions(body: str) -> tuple[str, list[list[float]]]:
    """Consultar la efeméride usada y las posiciones geométricas en ICRF [m]."""
    query = {
        "format": "json",
        "COMMAND": f"'{body}'",
        "CENTER": "'500@399'",
        "EPHEM_TYPE": "VECTORS",
        "TLIST": " ".join(f"'{date}'" for date in DATES),
        "TLIST_TYPE": "JD",
        "TIME_TYPE": "TT",
        "REF_PLANE": "FRAME",
        "REF_SYSTEM": "ICRF",
        "VEC_TABLE": "'1'",
        "VEC_CORR": "NONE",
        "OUT_UNITS": "KM-S",
        "CSV_FORMAT": "YES",
        "OBJ_DATA": "NO",
    }
    url = f"{URL}?{urllib.parse.urlencode(query)}"
    with urllib.request.urlopen(url, timeout=60) as response:
        text = json.load(response)["result"]
    source = re.search(r"Center body name:.*\{source: (\w+)\}", text)
    table = re.search(r"\$\$SOE\n(.*)\$\$EOE", text, re.S)
    if source is None or table is None:
        raise RuntimeError(f"Respuesta inesperada de Horizons:\n{text}")
    rows = [line.split(",") for line in table[1].splitlines()]
    if [float(row[0]) for row in rows] != DATES:
        raise RuntimeError("Horizons no devolvió las fechas pedidas")
    return source[1], [[float(x) * 1e3 for x in row[2:5]] for row in rows]


def main() -> None:
    """Guardar las posiciones de los dos cuerpos."""
    data: dict[str, object] = {"jd_tt": DATES}
    for name, body in BODIES.items():
        source, data[name] = positions(body)
        data["source"] = f"JPL Horizons, {source}"
    OUTPUT.write_text(json.dumps(data, indent=1) + "\n", "utf-8", newline="\n")


if __name__ == "__main__":
    main()
