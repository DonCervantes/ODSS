"""Propagar con Orekit las órbitas de referencia, con J2 y con J2 y arrastre.

No forma parte de la CI porque necesita Java. Ejecutar desde la raíz:

    uv run --with orekit-jpype python tools/generate_orekit_orbits.py
"""

import json
import math
from typing import Any

import orekit_setup

from odss.core.constants import FLATTENING, J2, MU_EARTH, R_EARTH
from odss.models.atmosphere import VALLADO_LAYERS

DATA = orekit_setup.ROOT / "tests/data"
MASS, AREA, DRAG_COEFFICIENT = 4.0, 0.03, 2.2
START = "2025-03-01T00:00:00+00:00"
HOURS = 24
# Nombre, altitud [m], inclinación [grados] y ascensión recta del nodo [grados].
ORBITS = [
    ("400 km, 51.6 grados", 400e3, 51.6, 30.0),
    ("500 km, heliosíncrona", 500e3, 97.4, 120.0),
    ("600 km, 10 grados", 600e3, 10.0, 250.0),
]


def circular_state(altitude: float, inclination: float, node: float) -> list[float]:
    """Calcular el estado en el nodo ascendente de una órbita circular."""
    a = R_EARTH + altitude
    v = math.sqrt(MU_EARTH / a)
    i, o = math.radians(inclination), math.radians(node)
    return [
        a * math.cos(o),
        a * math.sin(o),
        0.0,
        -v * math.sin(o) * math.cos(i),
        v * math.cos(o) * math.cos(i),
        v * math.sin(i),
    ]


def main() -> None:
    """Propagar cada órbita y guardar un estado por hora."""
    orekit_setup.start()
    propagate("orekit_j2_orbits.json", drag=False)
    propagate("orekit_drag_orbits.json", drag=True)


def propagate(output: str, drag: bool) -> None:
    """Propagar las órbitas con J2 y, si se pide, con arrastre.

    Orekit admite una sola capa exponencial: se usa la de la altitud inicial.
    """
    from org.hipparchus.geometry.euclidean.threed import Vector3D
    from org.hipparchus.ode.nonstiff import DormandPrince853Integrator
    from org.orekit.bodies import OneAxisEllipsoid
    from org.orekit.forces.drag import DragForce, IsotropicDrag
    from org.orekit.forces.gravity import J2OnlyPerturbation
    from org.orekit.frames import FramesFactory
    from org.orekit.models.earth.atmosphere import SimpleExponentialAtmosphere
    from org.orekit.orbits import (
        CartesianOrbit,
        KeplerianOrbit,
        OrbitType,
        PositionAngleType,
    )
    from org.orekit.propagation import SpacecraftState
    from org.orekit.propagation.numerical import NumericalPropagator
    from org.orekit.utils import PVCoordinates

    def components(pv: Any) -> list[float]:
        r, v = pv.getPosition(), pv.getVelocity()
        return [r.getX(), r.getY(), r.getZ(), v.getX(), v.getY(), v.getZ()]

    gcrf = FramesFactory.getGCRF()
    itrf = orekit_setup.itrf()
    start = orekit_setup.absolute_date(START)
    cases = []
    for name, altitude, inclination, node in ORBITS:
        y0 = circular_state(altitude, inclination, node)
        pv = PVCoordinates(Vector3D(*y0[:3]), Vector3D(*y0[3:]))
        absolute = [1e-7] * 3 + [1e-10] * 3 + [1e-6]
        integrator = DormandPrince853Integrator(1e-3, 60.0, absolute, [1e-14] * 7)
        propagator = NumericalPropagator(integrator)
        propagator.setOrbitType(OrbitType.CARTESIAN)
        propagator.setMu(MU_EARTH)
        propagator.addForceModel(J2OnlyPerturbation(MU_EARTH, R_EARTH, J2, itrf))
        initial = SpacecraftState(CartesianOrbit(pv, gcrf, start, MU_EARTH))
        propagator.setInitialState(initial.withMass(MASS))
        layer = next(layer for layer in VALLADO_LAYERS if layer.base == altitude)
        if drag:
            shape = OneAxisEllipsoid(R_EARTH, FLATTENING, itrf)
            atmosphere = SimpleExponentialAtmosphere(
                shape, layer.density, layer.base, layer.scale
            )
            propagator.addForceModel(
                DragForce(atmosphere, IsotropicDrag(AREA, DRAG_COEFFICIENT))
            )
        states, fixed, elements = [], [], []
        for hour in range(1, HOURS + 1):
            state = propagator.propagate(start.shiftedBy(3600.0 * hour))
            states.append(components(state.getPVCoordinates(gcrf)))
            fixed.append(components(state.getPVCoordinates(itrf)))
            orbit = KeplerianOrbit(state.getOrbit())
            elements.append(
                [
                    orbit.getA(),
                    orbit.getE(),
                    orbit.getI(),
                    orbit.getRightAscensionOfAscendingNode(),
                    orbit.getPerigeeArgument(),
                    orbit.getAnomaly(PositionAngleType.TRUE),
                ]
            )
        case: dict[str, Any] = {"name": name, "initial": y0, "hourly": states}
        if drag:
            case["layer"] = list(layer)
        else:
            case |= {"hourly_itrf": fixed, "hourly_elements": elements}
        cases.append(case)
    data: dict[str, Any] = {"source": orekit_setup.SOURCE, "start": START}
    if drag:
        data |= {"mass": MASS, "area": AREA, "coefficient": DRAG_COEFFICIENT}
    data["cases"] = cases
    (DATA / output).write_text(
        json.dumps(data, indent=1, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
