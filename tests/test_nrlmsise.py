"""Pruebas de la atmósfera NRLMSISE-00."""

import json
import math
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.constants import OMEGA_EARTH, R_EARTH
from odss.core.eop import bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.integrators import DOP853, Array
from odss.core.messages import OrbitState
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.drag import Drag
from odss.models.nrlmsise import LOWEST_ALTITUDE, Nrlmsise00
from odss.models.orbit import OrbitDynamics

OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_nrlmsise_orbits.json").read_text("utf-8")
)
T0 = tt_from_utc(datetime.fromisoformat(OREKIT["start"]))
QUIET, MODERATE = Nrlmsise00(70.0, 70.0, 4.0), Nrlmsise00(150.0, 150.0, 4.0)

# Salida del programa de prueba, tal como la publica la versión en C: partículas de
# He, O, N2, O2 y Ar [1/cm³], densidad sin el oxígeno anómalo [g/cm³], H, N y oxígeno
# anómalo, y temperaturas exosférica y local [K]. A 100 km, el oxígeno anómalo es
# 2,8e-42 en el original y 0 en ODSS.
BASE = {
    "day": 172,
    "seconds": 29000.0,
    "altitude": 400.0,
    "latitude": 60.0,
    "longitude": -70.0,
    "hour": 16.0,
    "f107": 150.0,
    "mean_f107": 150.0,
    "ap": 4.0,
}
PUBLISHED: list[tuple[dict[str, float], str]] = [
    (
        {},
        "6.665177E+05 1.138806E+08 1.998211E+07 4.022764E+05 3.557465E+03 4.074714E-15 "
        "3.475312E+04 4.095913E+06 2.667273E+04 1.250540E+03 1.241416E+03",
    ),
    (
        {"day": 81},
        "3.407293E+06 1.586333E+08 1.391117E+07 3.262560E+05 1.559618E+03 5.001846E-15 "
        "4.854208E+04 4.380967E+06 6.956682E+03 1.166754E+03 1.161710E+03",
    ),
    (
        {"seconds": 75000.0, "altitude": 1000.0},
        "1.123767E+05 6.934130E+04 4.247105E+01 1.322750E-01 2.618848E-05 2.756772E-18 "
        "2.016750E+04 5.741256E+03 2.374394E+04 1.239892E+03 1.239891E+03",
    ),
    (
        {"altitude": 100.0},
        "5.411554E+07 1.918893E+11 6.115826E+12 1.225201E+12 6.023212E+10 3.584426E-10 "
        "1.059880E+07 2.615737E+05 0.0 1.027318E+03 2.068878E+02",
    ),
    (
        {"latitude": 0.0},
        "1.851122E+06 1.476555E+08 1.579356E+07 2.633795E+05 1.588781E+03 4.809630E-15 "
        "5.816167E+04 5.478984E+06 1.264446E+03 1.212396E+03 1.208135E+03",
    ),
    (
        {"longitude": 0.0},
        "8.673095E+05 1.278862E+08 1.822577E+07 2.922214E+05 2.402962E+03 4.355866E-15 "
        "3.686389E+04 3.897276E+06 2.667273E+04 1.220146E+03 1.212712E+03",
    ),
    (
        {"hour": 4.0},
        "5.776251E+05 6.979139E+07 1.236814E+07 2.492868E+05 1.405739E+03 2.470651E-15 "
        "5.291986E+04 1.069814E+06 2.667273E+04 1.116385E+03 1.112999E+03",
    ),
    (
        {"mean_f107": 70.0},
        "3.740304E+05 4.782720E+07 5.240380E+06 1.759875E+05 5.501649E+02 1.571889E-15 "
        "8.896776E+04 1.979741E+06 9.121815E+03 1.031247E+03 1.024848E+03",
    ),
    (
        {"f107": 180.0},
        "6.748339E+05 1.245315E+08 2.369010E+07 4.911583E+05 4.578781E+03 4.564420E-15 "
        "3.244595E+04 5.370833E+06 2.667273E+04 1.306052E+03 1.293374E+03",
    ),
    (
        {"ap": 40.0},
        "5.528601E+05 1.198041E+08 3.495798E+07 9.339618E+05 1.096255E+04 4.974543E-15 "
        "2.686428E+04 4.889974E+06 2.805445E+04 1.361868E+03 1.347389E+03",
    ),
]


@pytest.mark.parametrize(
    ("changes", "expected"), PUBLISHED, ids=[str(case[0]) for case in PUBLISHED]
)
def test_matches_the_published_output(changes: dict[str, float], expected: str) -> None:
    case = BASE | changes
    state = Nrlmsise00(case["f107"], case["mean_f107"], case["ap"]).at(
        int(case["day"]),
        case["seconds"],
        1e3 * case["altitude"],
        math.radians(case["latitude"]),
        math.radians(case["longitude"]),
        math.tau * case["hour"] / 24.0,
    )
    he, o, n2, o2, ar, density, h, n, hot, exospheric, local = map(
        float, expected.split()
    )
    numbers = [1e6 * x for x in (he, o, n2, o2, ar, h, n, hot)]
    # Las constantes redondeadas del código original causan diferencias de 1e-6.
    assert state[1:] == pytest.approx((local, exospheric, *numbers), rel=1e-5)
    hot_mass = 16.0 * 1.66e-27 * state.hot_oxygen
    assert state.density - hot_mass == pytest.approx(1e3 * density, rel=1e-5)


@pytest.mark.parametrize("group", OREKIT["points"], ids=lambda g: str(g["activity"]))
def test_density_matches_orekit(group: dict[str, Any]) -> None:
    """Lugares, fechas y altitudes al azar, desde la fecha hasta la hora solar."""
    model, eop = Nrlmsise00(*group["activity"]), bundled_eop()
    start = tt_from_utc(datetime(2024, 1, 2, tzinfo=UTC))
    ours, theirs = [], []
    for elapsed, *r, density in group["rows"]:
        t = start + elapsed
        field = model.field(t, gcrf_to_itrf_matrix(t, eop.at(t)))
        ours.append(field(np.array(r), 0.0))
        theirs.append(density)
    np.testing.assert_allclose(ours, theirs, rtol=3e-5)


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["name"])
def test_matches_orekit_for_24_hours(case: dict[str, Any]) -> None:
    rows: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        orbit = bus.latest(OrbitState)
        rows.append(np.concatenate((orbit.r_eci, orbit.v_eci)))

    atmosphere = Nrlmsise00(*OREKIT["activity"])
    drag = Drag(OREKIT["mass"], OREKIT["area"], OREKIT["coefficient"], atmosphere)
    Simulation(
        OrbitDynamics(drag=drag),
        np.array(case["initial"]),
        DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 3, first_step=60.0),
        [],
        T0,
        86400.0,
        60.0,
        output_every=60,
    ).run(record)
    error = np.array(rows)[1:] - np.array(case["hourly"])
    assert len(error) == 24
    assert np.linalg.norm(error[:, :3], axis=1).max() < 0.05


def test_density_within_an_interval() -> None:
    """Girar la Tierra y avanzar la hora equivale a calcular la densidad de nuevo."""
    eop, r = bundled_eop(), np.array([4.2e6, -3.1e6, 4.4e6])
    later = T0 + 600.0
    field = MODERATE.field(T0, gcrf_to_itrf_matrix(T0, eop.at(T0)))
    exact = MODERATE.field(later, gcrf_to_itrf_matrix(later, eop.at(later)))(r, 0.0)
    assert field(r, 600.0) == pytest.approx(exact, rel=1e-5)
    assert abs(field(r, 0.0) / exact - 1.0) > 1e-4


def test_altitude_is_limited() -> None:
    rotation = gcrf_to_itrf_matrix(T0, bundled_eop().at(T0))
    field = MODERATE.field(T0, rotation)
    lowest = field(np.array([R_EARTH + 50e3, 0.0, 0.0]), 0.0)
    higher = field(np.array([R_EARTH + 60e3, 0.0, 0.0]), 0.0)
    assert lowest == pytest.approx(higher, rel=1e-6)
    # Valor de la tabla de Vallado a 75 km, entre 70 y 80 km.
    assert lowest == pytest.approx(4e-5, rel=0.3)
    with pytest.raises(ValueError, match="desde 75 km"):
        MODERATE.at(1, 0.0, LOWEST_ALTITUDE - 1.0, 0.0, 0.0, 0.0)


def test_solar_activity_and_time_of_day() -> None:
    def density(model: Nrlmsise00, solar_time: float) -> float:
        return model.at(80, 0.0, 500e3, 0.0, 0.0, solar_time).density

    noon, midnight = math.pi, 0.0
    assert density(MODERATE, noon) > 2.0 * density(MODERATE, midnight)
    assert density(MODERATE, noon) > 4.0 * density(QUIET, noon)
    assert density(Nrlmsise00(150.0, 150.0, 80.0), noon) > density(MODERATE, noon)


def test_density_decreases_with_altitude() -> None:
    values = [
        MODERATE.at(80, 0.0, 1e3 * z, 0.5, 1.0, 2.0).density for z in range(75, 1001)
    ]
    assert np.all(np.diff(values) < 0.0)


@pytest.mark.parametrize(
    ("values", "error"),
    [
        ((0.0, 150.0, 4.0), "F10.7"),
        ((150.0, math.nan, 4.0), "F10.7"),
        ((150.0, 150.0, -1.0), "Ap"),
        ((150.0, 150.0, math.inf), "Ap"),
    ],
)
def test_invalid_activity_is_rejected(
    values: tuple[float, float, float], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        Nrlmsise00(*values)


def test_drag_follows_the_rotating_air() -> None:
    """La aceleración usa la densidad del modelo y la velocidad respecto al aire."""
    rotation = gcrf_to_itrf_matrix(T0, bundled_eop().at(T0))
    r, v = np.array([6.9e6, 0.0, 0.0]), np.array([0.0, 5300.0, 5300.0])
    drag = Drag(4.0, 0.03, 2.2, MODERATE)
    density = MODERATE.field(T0, rotation)(r, 0.0)
    relative = v - np.cross(OMEGA_EARTH * rotation[2], r)
    expected = -0.5 * density * 2.2 * 0.03 / 4.0 * np.linalg.norm(relative) * relative
    np.testing.assert_allclose(drag.field(T0, rotation)(r, v, 0.0), expected, rtol=1e-9)
