"""Propagar con Orekit las órbitas de referencia, con distintas fuerzas.

No forma parte de la CI porque necesita Java. Ejecutar desde la raíz:

    uv run --with orekit-jpype python tools/generate_orekit_orbits.py
"""

import json
import math
from collections.abc import Callable
from typing import Any

import orekit_setup

from odss.core.constants import (
    AU,
    FLATTENING,
    J2,
    MU_EARTH,
    MU_MOON,
    MU_SUN,
    P_SUN,
    R_EARTH,
)
from odss.models.atmosphere import VALLADO_LAYERS
from odss.models.ephemeris import moon_state, sun_state
from odss.models.geopotential import (
    MAX_DEGREE,
    MODEL_MU,
    MODEL_RADIUS,
    coefficients,
)

DATA = orekit_setup.ROOT / "tests/data"
MASS, AREA, DRAG_COEFFICIENT, SOLAR_COEFFICIENT = 4.0, 0.03, 2.2, 1.5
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
    propagate("orekit_j2_orbits.json", drag=False, solar=False)
    propagate("orekit_drag_orbits.json", drag=True, solar=False)
    propagate("orekit_gravity_orbits.json", drag=False, solar=False, gravity=True)
    propagate("orekit_full_orbits.json", drag=True, solar=True)


def body_provider(state: Callable[[float], Any]) -> Any:
    """Dar a Orekit la misma efeméride que usa ODSS, para comparar solo fuerzas."""
    import jpype
    from org.hipparchus.geometry.euclidean.threed import Vector3D
    from org.orekit.time import AbsoluteDate, FieldAbsoluteDate
    from org.orekit.utils import TimeStampedPVCoordinates

    @jpype.JImplements("org.orekit.utils.ExtendedPositionProvider")  # type: ignore
    class Provider:
        @jpype.JOverride  # type: ignore
        def getPosition(self, date: Any, frame: Any) -> Any:  # noqa: N802
            if isinstance(date, FieldAbsoluteDate):
                raise NotImplementedError
            return self.getPVCoordinates(date, frame).getPosition()

        @jpype.JOverride  # type: ignore
        def getPVCoordinates(self, date: Any, frame: Any) -> Any:  # noqa: N802
            if not frame.isPseudoInertial() or str(frame.getName()) != "GCRF":
                raise NotImplementedError(str(frame.getName()))
            r, v = state(date.durationFrom(AbsoluteDate.J2000_EPOCH))
            return TimeStampedPVCoordinates(
                date, Vector3D(*map(float, r)), Vector3D(*map(float, v))
            )

    return Provider()


def gravity_model() -> Any:
    """Dar a Orekit los coeficientes de ODSS, sin J2, que se añade aparte."""
    from org.orekit.forces.gravity import HolmesFeatherstoneAttractionModel
    from org.orekit.forces.gravity.potential import GravityFieldFactory, TideSystem

    cosines, sines = (
        [[0.0] * (n + 1) for n in range(MAX_DEGREE + 1)] for _ in range(2)
    )
    for n, m, c, s in coefficients():
        if (n, m) != (2, 0):
            cosines[n][m], sines[n][m] = c, s
    provider = GravityFieldFactory.getNormalizedProvider(
        MODEL_RADIUS, MODEL_MU, TideSystem.TIDE_FREE, cosines, sines
    )
    return HolmesFeatherstoneAttractionModel(orekit_setup.itrf(), provider)


def propagate(output: str, drag: bool, solar: bool, gravity: bool = False) -> None:
    """Propagar las órbitas con J2 y, si se pide, las demás fuerzas.

    Orekit admite una sola capa exponencial: se usa la de la altitud inicial.
    """
    from org.hipparchus.geometry.euclidean.threed import Vector3D
    from org.hipparchus.ode.nonstiff import DormandPrince853Integrator
    from org.orekit.bodies import OneAxisEllipsoid
    from org.orekit.forces.drag import DragForce, IsotropicDrag
    from org.orekit.forces.gravity import J2OnlyPerturbation, ThirdBodyAttraction
    from org.orekit.forces.radiation import (
        CylindricallyShadowedLightFluxModel,
        IsotropicRadiationSingleCoefficient,
        RadiationPressureModel,
    )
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
        # Con pasos de hasta 60 s, Orekit resuelve mal los cruces de sombra: se
        # desvía 0.48 m en 24 h, 0.14 m con 20 s y 0.01 m con 10 s.
        longest = 10.0 if solar else 60.0
        integrator = DormandPrince853Integrator(1e-3, longest, absolute, [1e-14] * 7)
        propagator = NumericalPropagator(integrator)
        propagator.setOrbitType(OrbitType.CARTESIAN)
        propagator.setMu(MU_EARTH)
        propagator.addForceModel(J2OnlyPerturbation(MU_EARTH, R_EARTH, J2, itrf))
        if gravity:
            propagator.addForceModel(gravity_model())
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
        if solar:
            sun, moon = body_provider(sun_state), body_provider(moon_state)
            propagator.addForceModel(ThirdBodyAttraction(sun, "Sun", MU_SUN))
            propagator.addForceModel(ThirdBodyAttraction(moon, "Moon", MU_MOON))
            propagator.addForceModel(
                RadiationPressureModel(
                    CylindricallyShadowedLightFluxModel(P_SUN * AU**2, sun, R_EARTH),
                    IsotropicRadiationSingleCoefficient(AREA, SOLAR_COEFFICIENT),
                )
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
        elif not gravity:
            case |= {"hourly_itrf": fixed, "hourly_elements": elements}
        cases.append(case)
    data: dict[str, Any] = {"source": orekit_setup.SOURCE, "start": START}
    if gravity:
        data["degree"] = MAX_DEGREE
    if drag:
        data |= {"mass": MASS, "area": AREA, "coefficient": DRAG_COEFFICIENT}
    if solar:
        data["solar_coefficient"] = SOLAR_COEFFICIENT
    data["cases"] = cases
    (DATA / output).write_text(
        json.dumps(data, indent=1, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
