"""Pruebas de los términos de la gravedad terrestre que completan a J2."""

import json
import math
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.special import lpmv

from odss.core.bus import Bus
from odss.core.constants import J2
from odss.core.eop import bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.integrators import DOP853, Array
from odss.core.messages import OrbitState
from odss.core.scheduler import Simulation
from odss.core.time import tt_from_utc
from odss.models.geopotential import (
    MAX_DEGREE,
    MODEL_MU,
    MODEL_RADIUS,
    Geopotential,
    coefficients,
)
from odss.models.orbit import OrbitDynamics

OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_gravity_orbits.json").read_text("utf-8")
)
T0 = tt_from_utc(datetime.fromisoformat(OREKIT["start"]))
POSITIONS = [
    np.array([4.2e6, -3.1e6, 4.4e6]),
    np.array([-6.1e6, 2.0e6, -2.3e6]),
    np.array([1.0e3, 2.0e3, -6.8e6]),
]


def potential(r: Array, degree: int) -> float:
    """Sumar los términos uno a uno con las funciones de Legendre de SciPy."""
    distance = float(np.linalg.norm(r))
    longitude = math.atan2(r[1], r[0])
    total = 0.0
    for n, m, c, s in coefficients():
        if n > degree or (n, m) == (2, 0):
            continue
        # SciPy incluye la fase (-1)^m, que en geodesia no se usa.
        norm = (-1) ** m * math.sqrt(
            (2 if m else 1)
            * (2 * n + 1)
            * math.factorial(n - m)
            / math.factorial(n + m)
        )
        wave = c * math.cos(m * longitude) + s * math.sin(m * longitude)
        legendre = norm * float(lpmv(m, n, r[2] / distance))
        total += (MODEL_RADIUS / distance) ** n * legendre * wave
    return MODEL_MU / distance * total


@pytest.mark.parametrize("degree", [2, 3, 8, MAX_DEGREE])
@pytest.mark.parametrize("r", POSITIONS, ids=["norte", "sur", "polo"])
def test_acceleration_is_the_gradient_of_the_potential(r: Array, degree: int) -> None:
    step = 200.0
    gradient = [
        (
            8.0 * (potential(r + step * e, degree) - potential(r - step * e, degree))
            - potential(r + 2.0 * step * e, degree)
            + potential(r - 2.0 * step * e, degree)
        )
        / (12.0 * step)
        for e in np.eye(3)
    ]
    ours = Geopotential(degree).fixed_acceleration(r)
    np.testing.assert_allclose(ours, gradient, atol=2e-12)


def test_coefficients_are_complete_and_agree_with_j2() -> None:
    terms = coefficients()
    expected = [(n, m) for n in range(2, MAX_DEGREE + 1) for m in range(n + 1)]
    assert [(term.n, term.m) for term in terms] == expected
    assert -math.sqrt(5.0) * terms[0].c == pytest.approx(J2, rel=1e-6)


def test_earth_rotation_within_an_interval() -> None:
    """Girar la matriz inicial casi equivale a calcularla de nuevo.

    La diferencia viene del movimiento del polo, que separa el eje de giro del eje Z.
    """
    eop, r, field = bundled_eop(), POSITIONS[0], Geopotential(MAX_DEGREE)
    later = T0 + 600.0
    first = gcrf_to_itrf_matrix(T0, eop.at(T0))
    exact = field.acceleration(r, gcrf_to_itrf_matrix(later, eop.at(later)))
    np.testing.assert_allclose(
        field.acceleration(r, first, 600.0), exact, rtol=0, atol=1e-10
    )
    # Sin el giro, el error sería mucho mayor.
    assert np.linalg.norm(field.acceleration(r, first) - exact) > 1e-6


@pytest.mark.parametrize("degree", [1, MAX_DEGREE + 1])
def test_degree_out_of_range(degree: int) -> None:
    with pytest.raises(ValueError, match="entre 2 y 20"):
        Geopotential(degree)


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["name"])
def test_matches_orekit_for_24_hours(case: dict[str, Any]) -> None:
    """VAL-ORB-01 con la gravedad de grado 20. La meta es 1 m; aquí se exige 5 cm."""
    rows: list[Array] = []

    def record(t: float, bus: Bus) -> None:
        state = bus.latest(OrbitState)
        rows.append(np.concatenate((state.r_eci, state.v_eci)))

    integrator = DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 3, first_step=60.0)
    Simulation(
        OrbitDynamics(geopotential=Geopotential(OREKIT["degree"])),
        np.array(case["initial"]),
        integrator,
        [],
        T0,
        86400.0,
        60.0,
        output_every=60,
    ).run(record)
    error = np.array(rows)[1:] - np.array(case["hourly"])
    assert len(error) == 24
    assert np.max(np.linalg.norm(error[:, :3], axis=1)) < 0.05
    assert np.max(np.linalg.norm(error[:, 3:], axis=1)) < 5e-5
