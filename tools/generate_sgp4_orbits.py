"""Propagar con SGP4 las órbitas de referencia, para VAL-ORB-02.

Usa la biblioteca ``sgp4``, que no es una dependencia de ODSS. Desde la raíz:

    uv run --with sgp4 python tools/generate_sgp4_orbits.py

Cada órbita se propaga con el SGP4 normal (constantes WGS72 y armónicos J2, J3 y J4) y
con una variante que solo tiene J2 y las constantes de ODSS. La segunda permite saber
cuánto de la diferencia viene de los armónicos que ODSS no incluye.

SGP4 aproxima las oscilaciones de cada órbita, así que su primer estado no es el mejor
punto de partida para ODSS: un error pequeño en el semieje mayor crece todo el día. Por
eso se guarda también el estado inicial que mejor se ajusta a las 24 horas, igual que
un TLE se obtiene ajustando observaciones.
"""

import json
import math
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from importlib.metadata import version
from itertools import product
from pathlib import Path

import numpy as np
import sgp4.model
from numpy.typing import NDArray
from sgp4.earth_gravity import EarthGravity, wgs72

from odss.core.constants import J2, MU_EARTH, R_EARTH
from odss.core.eop import bundled_eop
from odss.core.frames import teme_to_gcrf_state
from odss.core.time import julian_date_utc, tt_from_utc
from odss.validation.orbit import propagate

Array = NDArray[np.float64]

OUTPUT = Path(__file__).parents[1] / "tests/data/sgp4_orbits.json"
START = "2025-03-01T00:00:00+00:00"
T0 = tt_from_utc(datetime.fromisoformat(START))
STEP, COUNT = 600.0, 144
JD_1950 = 2_433_281.5
# Excentricidad media: con cero, el perigeo no está definido.
ECCENTRICITY = 1e-4
# Las mismas que en generate_orekit_orbits.py.
ORBITS = [
    ("400 km, 51,6°", 400e3, 51.6, 30.0),
    ("500 km, 97,4°", 500e3, 97.4, 120.0),
    ("600 km, 10°", 600e3, 10.0, 250.0),
]


def only_j2() -> EarthGravity:
    """Preparar las constantes de ODSS, en las unidades de SGP4."""
    mu, radius = MU_EARTH / 1e9, R_EARTH / 1e3
    xke = 60.0 / math.sqrt(radius**3 / mu)
    return EarthGravity(1.0 / xke, mu, radius, xke, J2, 0.0, 0.0, 0.0)


MODELS = {"sgp4": wgs72, "sgp4_j2": only_j2()}


def reference(
    gravity: EarthGravity, altitude: float, degrees: float, node: float
) -> Array:
    """Propagar elementos medios con SGP4 y pasar los estados a GCRF."""
    # La biblioteca elige las constantes por su posición en esta lista.
    sgp4.model.gravity_constants = (gravity,)
    axis = (R_EARTH + altitude) / 1e3 / gravity.radiusearthkm
    satellite = sgp4.model.Satrec()
    day, fraction = julian_date_utc(T0)
    satellite.sgp4init(
        0,
        "i",
        1,
        day - JD_1950 + fraction,
        0.0,
        0.0,
        0.0,
        ECCENTRICITY,
        0.0,
        math.radians(degrees),
        0.0,
        gravity.xke / axis**1.5,
        math.radians(node),
    )
    eop = bundled_eop()
    states = []
    for k in range(COUNT + 1):
        error, r, v = satellite.sgp4_tsince(k * STEP / 60.0)
        if error:
            raise RuntimeError(f"SGP4 devolvió el error {error}")
        t = T0 + k * STEP
        states.append(
            np.concatenate(
                teme_to_gcrf_state(t, eop.at(t), 1e3 * np.array(r), 1e3 * np.array(v))
            )
        )
    return np.array(states)


def fit(states: Array) -> Array:
    """Buscar el estado inicial de ODSS que mejor sigue a unas posiciones."""
    y0 = states[0].copy()
    steps = np.array([10.0] * 3 + [0.01] * 3)
    for _ in range(3):
        nominal = propagate(T0, y0, STEP, COUNT)
        columns = [
            (propagate(T0, y0 + delta, STEP, COUNT) - nominal)[:, :3].ravel()
            for delta in np.diag(steps)
        ]
        residual = (states - nominal)[:, :3].ravel()
        solution = np.linalg.lstsq(np.array(columns).T, residual, rcond=None)[0]
        y0 = y0 + steps * solution
    return y0


def case(arguments: tuple[str, tuple[str, float, float, float]]) -> dict[str, object]:
    """Preparar una órbita con un modelo."""
    model, (name, altitude, degrees, node) = arguments
    states = reference(MODELS[model], altitude, degrees, node)
    return {
        "model": model,
        "name": name,
        "inclination_deg": degrees,
        "fitted": fit(states).tolist(),
        # Milímetros y micras por segundo, muy por debajo del error de SGP4.
        "states": [
            [round(x, 3) for x in s[:3]] + [round(x, 6) for x in s[3:]]
            for s in states.tolist()
        ],
    }


def main() -> None:
    """Propagar y ajustar los seis casos."""
    with ProcessPoolExecutor(6) as pool:
        cases = list(pool.map(case, product(MODELS, ORBITS)))
    data = {
        "source": f"SGP4 (sgp4 {version('sgp4')})",
        "start": START,
        "step": STEP,
        "cases": cases,
    }
    OUTPUT.write_text(
        json.dumps(data, ensure_ascii=False).replace("], [", "],\n [") + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
