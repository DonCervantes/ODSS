"""Calcular con Orekit los pases de referencia sobre estaciones terrenas.

No forma parte de la CI porque necesita Java. Ejecutar desde la raíz:

    uv run --with orekit-jpype python tools/generate_orekit_passes.py
"""

import json
import math
from typing import Any

import orekit_setup
from generate_orekit_orbits import ORBITS, START, circular_state

from odss.core.constants import FLATTENING, J2, MU_EARTH, R_EARTH

DURATION = 86400.0
# Nombre, latitud y longitud [grados], altura [m] y elevación mínima [grados].
STATIONS = [
    ("Ciudad Universitaria", 19.33, -99.18, 2280.0, 10.0),
    ("Svalbard", 78.23, 15.39, 450.0, 5.0),
    ("Malindi", -3.0, 40.19, 0.0, 0.0),
]


def main() -> None:
    """Propagar cada órbita con J2 y guardar los pases de 24 horas."""
    orekit_setup.start()
    data = {
        "source": orekit_setup.SOURCE,
        "start": START,
        "duration": DURATION,
        "stations": STATIONS,
        "cases": [orbit_passes(*orbit) for orbit in ORBITS],
    }
    (orekit_setup.ROOT / "tests/data/orekit_passes.json").write_text(
        json.dumps(data, indent=1, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


def orbit_passes(
    name: str, altitude: float, inclination: float, node: float
) -> dict[str, Any]:
    """Buscar los pases de una órbita con los detectores de eventos de Orekit."""
    from org.hipparchus.geometry.euclidean.threed import Vector3D
    from org.hipparchus.ode.nonstiff import DormandPrince853Integrator
    from org.orekit.bodies import GeodeticPoint, OneAxisEllipsoid
    from org.orekit.forces.gravity import J2OnlyPerturbation
    from org.orekit.frames import FramesFactory, TopocentricFrame
    from org.orekit.orbits import CartesianOrbit, OrbitType
    from org.orekit.propagation import SpacecraftState
    from org.orekit.propagation.events import (
        ElevationDetector,
        ElevationExtremumDetector,
        EventsLogger,
    )
    from org.orekit.propagation.events.handlers import ContinueOnEvent
    from org.orekit.propagation.numerical import NumericalPropagator
    from org.orekit.utils import PVCoordinates

    itrf = orekit_setup.itrf()
    start = orekit_setup.absolute_date(START)
    y0 = circular_state(altitude, inclination, node)
    pv = PVCoordinates(Vector3D(*y0[:3]), Vector3D(*y0[3:]))
    absolute = [1e-7] * 3 + [1e-10] * 3 + [1e-6]
    propagator = NumericalPropagator(
        DormandPrince853Integrator(1e-3, 60.0, absolute, [1e-14] * 7)
    )
    propagator.setOrbitType(OrbitType.CARTESIAN)
    propagator.setMu(MU_EARTH)
    propagator.addForceModel(J2OnlyPerturbation(MU_EARTH, R_EARTH, J2, itrf))
    orbit = CartesianOrbit(pv, FramesFactory.getGCRF(), start, MU_EARTH)
    propagator.setInitialState(SpacecraftState(orbit))

    earth = OneAxisEllipsoid(R_EARTH, FLATTENING, itrf)
    watched = []
    for station, latitude, longitude, height, minimum in STATIONS:
        point = GeodeticPoint(math.radians(latitude), math.radians(longitude), height)
        frame = TopocentricFrame(earth, point, station)
        crossing = ElevationDetector(20.0, 1e-6, frame).withConstantElevation(
            math.radians(minimum)
        )
        extremum = ElevationExtremumDetector(20.0, 1e-6, frame)
        loggers = []
        for detector in (crossing, extremum):
            logger = EventsLogger()
            propagator.addEventDetector(
                logger.monitorDetector(detector.withHandler(ContinueOnEvent()))
            )
            loggers.append(logger)
        watched.append((station, frame, math.radians(minimum), *loggers))
    propagator.propagate(start.shiftedBy(DURATION))

    def look(state: Any, frame: Any) -> tuple[float, float]:
        position = state.getPosition(itrf)
        date = state.getDate()
        return (
            float(frame.getElevation(position, itrf, date)),
            float(frame.getRange(position, itrf, date)),
        )

    passes = {}
    for station, frame, minimum, crossings, extrema in watched:
        edges = [
            (bool(e.isIncreasing()), float(e.getState().getDate().durationFrom(start)))
            for e in crossings.getLoggedEvents()
        ]
        peaks = []
        for event in extrema.getLoggedEvents():
            elevation, distance = look(event.getState(), frame)
            if elevation > minimum:
                time = float(event.getState().getDate().durationFrom(start))
                peaks.append([time, elevation, distance])
        passes[station] = {
            "rises": [time for rising, time in edges if rising],
            "sets": [time for rising, time in edges if not rising],
            "peaks": peaks,
        }
    return {
        "name": name,
        "altitude": altitude,
        "inclination": inclination,
        "node": node,
        "passes": passes,
    }


if __name__ == "__main__":
    main()
