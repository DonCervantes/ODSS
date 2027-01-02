"""Copiar a ODSS los coeficientes de NRLMSISE-00 desde su versión en C.

Usa ``nrlmsise-00_data.c``, de https://git.linta.de/~brodo/nrlmsise-00.git/.
Ejecutar desde la raíz:

    uv run python tools/extract_nrlmsise00.py <carpeta>/nrlmsise-00_data.c
"""

import re
import sys
from pathlib import Path

OUTPUT = Path(__file__).parents[1] / "src/odss/core/data/nrlmsise00.txt"

HEADER = """\
# Coeficientes del modelo de atmósfera NRLMSISE-00, para altitudes sobre 72,5 km.
#
# Modelo: J. M. Picone, A. E. Hedin y D. P. Drob, Naval Research Laboratory (2002).
# Valores copiados de la versión en C de Dominik Brodowski, de dominio público.
#
# Este archivo contiene material del Gobierno de Estados Unidos, que no está sujeto
# a derechos de autor. Aviso del código original en Fortran: "The source code is in
# the public domain and not licensed or under copyright. The information and software
# may be used freely by the public." ODSS no está afiliado al Naval Research
# Laboratory ni cuenta con su respaldo.
"""

# Arreglos de C que usa ODSS y, en los que tienen filas, cuáles.
ARRAYS = {
    "pt": None,
    "ps": None,
    "pd": range(9),
    "ptl": range(4),
    "pma": [8],
    "ptm": None,
    "pdl": range(2),
    "pdm": range(8),
}


def main() -> None:
    """Escribir cada arreglo con su nombre y cinco valores por línea."""
    text = re.sub(r"/\*.*?\*/", "", Path(sys.argv[1]).read_text("ascii"), flags=re.S)
    lines = [HEADER.rstrip()]
    for name, rows in ARRAYS.items():
        declared = re.search(rf"double {name}((?:\[\d+\])+) = \{{(.*?)\}};", text, re.S)
        if declared is None:
            raise SystemExit(f"No se encontró el arreglo {name}")
        *_, width = map(int, re.findall(r"\d+", declared[1]))
        body = declared[2]
        groups = [body] if rows is None else re.findall(r"\{(.*?)(?:\}|$)", body, re.S)
        for row in [0] if rows is None else rows:
            values = re.findall(r"[-+]?\d+\.\d+E[-+]\d+", groups[row])
            # C completa con ceros los valores que faltan.
            if not 10 <= len(values) <= width:
                raise SystemExit(f"{name}[{row}] tiene {len(values)} valores")
            lines.append(f"[{name}{'' if rows is None else row}]")
            lines += [" ".join(values[i : i + 5]) for i in range(0, len(values), 5)]
    OUTPUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
