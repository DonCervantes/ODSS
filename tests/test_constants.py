"""Pruebas de las constantes contra valores publicados o relaciones físicas."""

import math

import pytest

from odss.core import constants as c


@pytest.mark.parametrize(
    ("value", "reference"),
    [
        (c.MU_EARTH, 3.986004418e14),
        (c.R_EARTH, 6378137.0),
        (c.OMEGA_EARTH, 7.292115e-5),
        (c.AU, 1.495978707e11),
        (c.C_LIGHT, 2.99792458e8),
        (c.K_BOLTZMANN, 1.380649e-23),
        (c.SOLAR_IRRADIANCE, 1361.0),
    ],
)
def test_published_values(value: float, reference: float) -> None:
    assert value == reference


def test_j2_matches_egm2008_coefficient() -> None:
    c20 = -0.484165143790815e-3
    assert math.isclose(c.J2, -math.sqrt(5) * c20, rel_tol=1e-11)


def test_stefan_boltzmann_follows_from_exact_constants() -> None:
    h = 6.62607015e-34
    sigma = 2 * math.pi**5 * c.K_BOLTZMANN**4 / (15 * h**3 * c.C_LIGHT**2)
    assert math.isclose(c.SIGMA_SB, sigma, rel_tol=1e-9)


def test_vacuum_permeability_is_close_to_classical_value() -> None:
    assert math.isclose(c.MU_0, 4e-7 * math.pi, rel_tol=1e-9)


def test_solar_pressure() -> None:
    assert math.isclose(c.P_SUN, 4.5398e-6, rel_tol=1e-4)


def test_dipole_moment_and_pole() -> None:
    """Momento y polo geomagnético de 2025, publicados por el WDC de Kioto."""
    x, y, z = (-component for component in c.EARTH_DIPOLE)
    size = math.hypot(x, y, z)
    moment = 4 * math.pi / c.MU_0 * size * c.R_GEOMAGNETIC**3
    assert math.isclose(moment, 7.69e22, rel_tol=1e-3)
    assert math.degrees(math.asin(z / size)) == pytest.approx(80.8, abs=0.1)
    assert math.degrees(math.atan2(y, x)) == pytest.approx(-72.8, abs=0.1)
