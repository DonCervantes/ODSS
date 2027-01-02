"""Medir cuánto tarda en simularse una órbita a 400 km (BM-01).

Ejecutar desde la raíz, sin otros programas pesados abiertos:

    uv run python tools/benchmark_orbit.py --computer "Procesador, memoria"

Los tiempos dependen de la computadora, así que el reporte no se puede reproducir
exactamente. Una portátil debe estar enchufada: con batería puede ir a la mitad.
"""

import argparse
import os
import platform
import subprocess
import sys
import time
from importlib.metadata import version
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from odss.config import load_scenario
from odss.io.reports import Criterion, Report, Table, fingerprint, write_report
from odss.io.results import run_to_file

ROOT = Path(__file__).parents[1]
MISSION = ROOT / "escenarios/mision_400km.toml"
LIMIT = 10.0
"""Tiempo máximo de NFR-001 [s]."""

CONTROL = """\
[control]
tipo = "bdot"
ganancia_a_m2_s_t = 5e4
momento_max_a_m2 = 0.2

[integrador]
tipo = "rk4"
paso_s = 0.5

"""
DETAILED = """\
[atmosfera]
modelo = "nrlmsise00"
f107_sfu = 150
ap = 10

[fuerzas]
grado_gravedad = 20
"""


def cases() -> dict[str, str]:
    """Preparar los escenarios de una órbita, del más simple al más exigente."""
    # Una órbita dura 5544 s. La duración debe ser múltiplo de la salida.
    complete = replace(MISSION.read_text("utf-8"), "duracion_s = 86400", "5580")
    orbit = replace(complete[: complete.index("[actitud]")], "intervalo_s = 10", "60")
    simple = orbit[: orbit.index("[fuerzas]")]
    control = replace(complete, "intervalo_s = 10", "1")
    control = replace(control, "deg_s = [0.1, 0.2, 0.5]", "[4.0, 8.0, 4.5]")
    control = control.replace("[energia]\n", CONTROL + "[energia]\n")
    return {
        "Órbita con J2": simple,
        "Órbita con todas las fuerzas": orbit,
        "Órbita con todas las fuerzas y modelos detallados": detailed(orbit),
        "Todos los subsistemas": complete,
        "Todos los subsistemas y control B-dot": control,
        "Todos los subsistemas, B-dot y modelos detallados": detailed(control),
    }


def detailed(text: str) -> str:
    """Usar la gravedad de grado 20 y la atmósfera NRLMSISE-00."""
    return text.replace("[fuerzas]\n", DETAILED)


def replace(text: str, old: str, value: str) -> str:
    """Cambiar el valor de un campo, que debe aparecer una sola vez."""
    if text.count(old) != 1:
        raise ValueError(f"Se esperaba una vez: {old}")
    return text.replace(old, f"{old.partition(' = ')[0]} = {value}")


def measure(path: Path, repeats: int) -> list[float]:
    """Medir la lectura del escenario, la simulación y la escritura [s]."""
    times = []
    # La primera ejecución carga bibliotecas y no se cuenta.
    for _ in range(repeats + 1):
        start = time.perf_counter()
        run_to_file(load_scenario(path), path.with_suffix(".h5"), overwrite=True)
        times.append(time.perf_counter() - start)
    return times[1:]


def measure_command(path: Path, repeats: int) -> list[float]:
    """Medir el comando ``odss run`` completo, con los reportes [s]."""
    command = [sys.executable, "-m", "odss", "run", str(path), "--force", "-o"]
    times = []
    for _ in range(repeats):
        start = time.perf_counter()
        subprocess.run(
            [*command, str(path.with_suffix(""))], check=True, capture_output=True
        )
        times.append(time.perf_counter() - start)
    return times


def benchmark(computer: str, repeats: int) -> Report:
    """Medir todos los casos."""
    texts = cases()
    times: dict[str, list[float]] = {}
    steps: dict[str, str] = {}
    paths: dict[str, Path] = {}
    with TemporaryDirectory() as folder:
        for k, (name, text) in enumerate(texts.items()):
            path = paths[name] = Path(folder) / f"caso_{k}.toml"
            path.write_text(text, encoding="utf-8")
            steps[name] = f"{load_scenario(path).step:g}"
            times[name] = measure(path, repeats)
        name = "Todos los subsistemas"
        steps[f"`odss run`: {name.lower()} y reportes"] = steps[name]
        times[f"`odss run`: {name.lower()} y reportes"] = measure_command(
            paths[name], repeats
        )
    return Report(
        title="Velocidad de la simulación",
        summary="Tiempo de cómputo de una órbita a 400 km y 51,6° (BM-01).",
        criteria=[
            Criterion("NFR-001", f"{name}, repetición más lenta", max(t), LIMIT, "s")
            for name, t in times.items()
        ],
        model=[
            "Cada caso simula 5580 s, algo más que una órbita, y guarda una salida por "
            "minuto. Se mide desde que se lee el escenario hasta que se escriben los "
            "resultados.",
            f"Cada caso se repite {repeats} veces. No se cuenta una primera ejecución, "
            "que carga las bibliotecas.",
            "Los modelos detallados son opcionales: la gravedad terrestre hasta grado "
            "20 y la atmósfera NRLMSISE-00. Los demás casos usan J2 y la atmósfera "
            "exponencial.",
            "La última fila mide el comando completo: arranque de Python, simulación, "
            "reportes y gráficas.",
        ],
        assumptions=[
            "Los tiempos son de una sola computadora y cambian con su carga, su "
            "temperatura y su modo de energía. Una portátil con batería puede ir a la "
            "mitad de velocidad.",
            "Cada simulación usa un solo proceso.",
        ],
        configuration={
            "Computadora": computer,
            "Procesadores lógicos": str(os.cpu_count()),
            "Sistema operativo": platform.platform(),
            "Escenario de partida (SHA-256)": fingerprint(MISSION.read_text("utf-8")),
            "ODSS": version("odss"),
            "Python": platform.python_version(),
            "NumPy": version("numpy"),
            "SciPy": version("scipy"),
        },
        metrics=Table(
            (
                "Caso",
                "Intervalo [s]",
                "Mínimo [s]",
                "Mediana [s]",
                "Máximo [s]",
                "Veces más rápido que el tiempo real",
            ),
            [
                [
                    name,
                    steps[name],
                    *(f"{f(t):.2f}".replace(".", ",") for f in (min, median, max)),
                    f"{5580.0 / median(t):.0f}",
                ]
                for name, t in times.items()
            ],
        ),
        charts=[],
    )


def main() -> None:
    """Medir y escribir el reporte."""
    parser = argparse.ArgumentParser(description="Medir la velocidad (BM-01).")
    parser.add_argument("--computer", default=platform.processor() or "sin indicar")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument(
        "--output", type=Path, default=ROOT / "docs/validacion/velocidad.md"
    )
    options = parser.parse_args()
    report = benchmark(options.computer, options.repeats)
    write_report(report, options.output)
    for row, criterion in zip(report.metrics.rows, report.criteria, strict=True):
        print(" | ".join(row), "cumple" if criterion.passed else "NO CUMPLE")


if __name__ == "__main__":
    main()
