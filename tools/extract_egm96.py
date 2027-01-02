"""Copiar a ODSS los primeros coeficientes de EGM96 desde una instalación de GMAT.

Ejecutar desde la raíz:

    uv run python tools/extract_egm96.py <GMAT>/data/gravity/earth/EGM96.cof
"""

import sys
from pathlib import Path

from odss.models.geopotential import MAX_DEGREE

OUTPUT = Path(__file__).parents[1] / "src/odss/core/data/egm96_20.txt"


def main() -> None:
    """Escribir grado, orden, C y S de cada término, ya normalizados."""
    lines = [
        f"# EGM96 (NASA y NIMA, 1998), hasta grado {MAX_DEGREE}. Sin marea permanente.",
        "# Grado, orden, C y S con normalización completa.",
    ]
    for line in Path(sys.argv[1]).read_text("ascii").splitlines():
        if line.startswith("RECOEF") and int(line[6:11]) <= MAX_DEGREE:
            values = (line[17:38], line[38:59])
            c, s = (float(value.strip() or 0.0) for value in values)
            lines.append(f"{int(line[6:11])} {int(line[11:14])} {c:.14e} {s:.14e}")
    OUTPUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
