"""Buscar con GMAT los cruces de la sombra y los pases, para VAL-ORB-04 y VAL-COM-02.

GMAT es un programa de la NASA que se descarga aparte. Desde la raíz, con la carpeta
donde se descomprimió:

    uv run python tools/generate_gmat_events.py ../herramientas/gmat-R2026a

GMAT propaga cada órbita con las constantes de ODSS y solo J2. La sombra se busca con
una Tierra esférica, que es la que supone ODSS, y con el elipsoide WGS84. Los pases usan
el elipsoide. No se corrige el tiempo que tarda la luz, igual que en ODSS.
"""

import json
import math
import re
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Any

from odss.core.constants import FLATTENING, J2, MU_EARTH, R_EARTH
from odss.core.elements import OrbitalElements, elements_to_state

DATA = Path(__file__).parents[1] / "tests/data"
OUTPUT = DATA / "gmat_events.json"
# Las mismas órbitas y estaciones que con Orekit.
PASSES = json.loads((DATA / "orekit_passes.json").read_text(encoding="utf-8"))
START = datetime.fromisoformat(PASSES["start"])
DURATION = PASSES["duration"]
# Nombre, altitud [m], inclinación y ascensión recta del nodo [grados]. Las dos últimas
# dan ángulos beta cercanos a 0 y 60 grados.
ORBITS = [
    ("400 km, 51,6°", 400e3, 51.6, 30.0),
    ("500 km, 97,4°", 500e3, 97.4, 120.0),
    ("600 km, 10°", 600e3, 10.0, 250.0),
    ("500 km, 97,4°, beta 0°", 500e3, 97.4, 163.0),
    ("500 km, 97,4°, beta 60°", 500e3, 97.4, 41.5),
]
TIME = r"\d\d \w{3} \d{4} \d\d:\d\d:\d\d\.\d+"

SCRIPT = """
SolarSystem.EphemerisSource = 'DE421';
SolarSystem.PCKFilename = '{folder}/earth.tpc';
Earth.EquatorialRadius = {radius!r};
Earth.Flattening = {flattening!r};

Create CoordinateSystem GCRF;
GCRF.Origin = Earth;
GCRF.Axes = ICRF;

Create Spacecraft sat;
sat.DateFormat = UTCGregorian;
sat.Epoch = '{epoch}';
sat.CoordinateSystem = GCRF;
sat.DisplayStateType = Cartesian;
{state}

Create ForceModel fm;
fm.CentralBody = Earth;
fm.PrimaryBodies = {{Earth}};
fm.PointMasses = {{}};
fm.GravityField.Earth.Degree = 2;
fm.GravityField.Earth.Order = 0;
fm.GravityField.Earth.PotentialFile = '{folder}/j2.cof';
fm.GravityField.Earth.TideModel = 'None';
fm.Drag.AtmosphereModel = None;
fm.SRP = Off;
fm.RelativisticCorrection = Off;
fm.ErrorControl = RSSStep;

Create Propagator prop;
prop.FM = fm;
prop.Type = RungeKutta89;
prop.InitialStepSize = 30;
prop.Accuracy = 1e-12;
prop.MinStep = 0;
prop.MaxStep = 60;

Create EclipseLocator shadow;
shadow.Spacecraft = sat;
shadow.OccultingBodies = {{Earth}};
shadow.EclipseTypes = {{'Umbra', 'Penumbra'}};
shadow.Filename = '{folder}/shadow.txt';
shadow.StepSize = 5;
shadow.UseLightTimeDelay = false;
shadow.UseStellarAberration = false;

{stations}

Create ReportFile orbit;
orbit.Filename = '{folder}/orbit.txt';
orbit.Precision = 16;
orbit.WriteHeaders = false;

BeginMissionSequence;
Propagate prop(sat) {{sat.ElapsedSecs = {duration!r}}};
Report orbit sat.GCRF.X sat.GCRF.Y sat.GCRF.Z sat.GCRF.VX sat.GCRF.VY sat.GCRF.VZ;
"""

STATION = """
Create GroundStation {name};
{name}.CentralBody = Earth;
{name}.StateType = Spherical;
{name}.HorizonReference = Ellipsoid;
{name}.Location1 = {latitude!r};
{name}.Location2 = {longitude!r};
{name}.Location3 = {height!r};
{name}.MinimumElevationAngle = {minimum!r};

Create ContactLocator contact_{name};
contact_{name}.Target = sat;
contact_{name}.Observers = {{{name}}};
contact_{name}.Filename = '{folder}/{name}.txt';
contact_{name}.StepSize = 10;
contact_{name}.UseLightTimeDelay = false;
contact_{name}.UseStellarAberration = false;
"""


def run(
    gmat: Path, orbit: tuple[str, float, float, float], flattening: float, visible: bool
) -> dict[str, Any]:
    """Ejecutar GMAT con una órbita y leer sus reportes."""
    _, altitude, degrees, node = orbit
    elements = OrbitalElements(
        R_EARTH + altitude, 0.0, math.radians(degrees), math.radians(node), 0.0, 0.0
    )
    r, v = elements_to_state(elements)
    state = "\n".join(
        f"sat.{name} = {value / 1e3!r};"
        for name, value in zip(
            ("X", "Y", "Z", "VX", "VY", "VZ"), [*r.tolist(), *v.tolist()], strict=True
        )
    )
    with tempfile.TemporaryDirectory(prefix="odss-gmat-") as temporary:
        folder = Path(temporary)
        write_earth(gmat, folder, flattening)
        # GMAT solo admite nombres sencillos.
        names = [f"station{k}" for k in range(len(PASSES["stations"]) * visible)]
        stations = "".join(
            STATION.format(
                name=name,
                latitude=latitude,
                longitude=longitude,
                height=height / 1e3,
                minimum=minimum,
                folder=folder.as_posix(),
            )
            for name, (_, latitude, longitude, height, minimum) in zip(
                names, PASSES["stations"], strict=False
            )
        )
        script = folder / "case.script"
        script.write_text(
            SCRIPT.format(
                folder=folder.as_posix(),
                radius=R_EARTH / 1e3,
                flattening=flattening,
                epoch=START.strftime("%d %b %Y %H:%M:%S.000"),
                state=state,
                stations=stations,
                duration=DURATION,
            ),
            encoding="ascii",
        )
        console = gmat / "bin/GmatConsole.exe"
        result = subprocess.run(
            [
                str(console),
                "--logfile",
                f"{folder}/log.txt",
                "--run",
                str(script),
                "--exit",
            ],
            cwd=console.parent,
            capture_output=True,
            text=True,
            errors="replace",
            stdin=subprocess.DEVNULL,
            timeout=100,
        )
        reports = [folder / "shadow.txt", folder / "orbit.txt"]
        if not all(path.exists() for path in reports):
            raise RuntimeError(result.stdout[-3000:] + result.stderr[-1000:])
        shadow = reports[0].read_text(encoding="utf-8")
        return {
            "shadow": crossings(shadow),
            "passes": {
                station[0]: intervals((folder / f"{name}.txt").read_text("utf-8"), "")
                for name, station in zip(names, PASSES["stations"], strict=False)
            },
            "final": [1e3 * float(x) for x in reports[1].read_text("utf-8").split()],
        }


def write_earth(gmat: Path, folder: Path, flattening: float) -> None:
    """Escribir la gravedad y la forma de la Tierra que usa ODSS."""
    (folder / "j2.cof").write_text(
        f"POTFIELD  2  0  1 {MU_EARTH:.14e} {R_EARTH:.14e} {1:.14e}\n"
        f"RECOEF    2  0   {-J2 / math.sqrt(5.0):.14e}\nEND\n",
        encoding="ascii",
    )
    shape = (gmat / "data/planetary_coeff/SPICEPlanetaryConstantsKernel.tpc").read_text(
        encoding="utf-8"
    )
    radii = [R_EARTH / 1e3] * 2 + [R_EARTH / 1e3 * (1.0 - flattening)]
    # SPICE se queda con el último valor de cada variable.
    shape += f"\n\\begindata\nBODY399_RADII = ( {' '.join(map(repr, radii))} )\n"
    shape += "\\begintext\n"
    (folder / "earth.tpc").write_text(shape, encoding="utf-8")


def crossings(report: str) -> dict[str, list[list[float]]]:
    """Separar las penumbras de entrada a la umbra y las de salida."""
    umbra, penumbra = intervals(report, "Umbra"), intervals(report, "Penumbra")
    starts, ends = ({pair[k] for pair in umbra} for k in (0, 1))
    return {
        "entries": [pair for pair in penumbra if pair[1] in starts],
        "exits": [pair for pair in penumbra if pair[0] in ends],
    }


def intervals(report: str, kind: str) -> list[list[float]]:
    """Leer el inicio y el fin de cada evento, en segundos desde el inicio."""
    found = []
    for line in report.splitlines():
        # Si no hay eventos, el reporte lo dice en una frase con dos fechas.
        event = re.match(rf"({TIME})\s+({TIME})\s", line)
        if event and (not kind or kind in line.split()):
            found.append([round(seconds(text), 3) for text in event.groups()])
    return found


def seconds(text: str) -> float:
    """Convertir una fecha UTC de GMAT a segundos desde el inicio."""
    moment = datetime.strptime(text + "+0000", "%d %b %Y %H:%M:%S.%f%z")
    return (moment - START).total_seconds()


def main() -> None:
    """Ejecutar todos los casos y guardarlos."""
    gmat = Path(sys.argv[1]).resolve()
    # GMAT no admite ejecuciones simultáneas: escribe un temporal de nombre fijo.
    cases = []
    for k, orbit in enumerate(ORBITS):
        ellipsoid = run(gmat, orbit, FLATTENING, visible=k < len(PASSES["cases"]))
        sphere = run(gmat, orbit, 0.0, visible=False)
        cases.append(
            {
                "name": orbit[0],
                "altitude": orbit[1],
                "inclination": orbit[2],
                "node": orbit[3],
                "final": ellipsoid["final"],
                "sphere": sphere["shadow"],
                "ellipsoid": ellipsoid["shadow"],
                "passes": ellipsoid["passes"],
            }
        )
    data = {
        "source": f"GMAT {gmat.name.removeprefix('gmat-')}",
        "start": PASSES["start"],
        "duration": DURATION,
        "stations": PASSES["stations"],
        "cases": cases,
    }
    text = json.dumps(data, indent=1, ensure_ascii=False)
    # Cada intervalo, en una línea.
    text = re.sub(r"\[\s+([\d.]+),\s+([\d.]+)\s+\]", r"[\1, \2]", text)
    OUTPUT.write_text(text + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
