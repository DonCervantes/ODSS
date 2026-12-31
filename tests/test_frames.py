"""Pruebas de la transformación de GCRF a ITRF."""

import json
import math
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pytest

import odss.core.eop as eop_module
from odss.core.eop import EopTable, EopValues, bundled_eop
from odss.core.frames import (
    gcrf_to_itrf_matrix,
    gcrf_to_itrf_state,
    itrf_to_gcrf_state,
    teme_to_gcrf_state,
)
from odss.core.time import tt_from_utc

ARCSEC = math.pi / 648000
EOP_FILE = Path(eop_module.__file__).parent / "data" / "eopc04_2024_2025.txt"
OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_gcrf_to_itrf.json").read_text("utf-8")
)


def test_sofa_published_example() -> None:
    """SOFA, *Tools for Earth Attitude*, ejemplo del 5 de abril de 2007."""
    eop = EopValues(
        ut1_utc=-0.072073685,
        xp=0.0349282 * ARCSEC,
        yp=0.4833163 * ARCSEC,
        dx=0.0001750 * ARCSEC,
        dy=-0.0002259 * ARCSEC,
    )
    expected = [
        [+0.973104317697536, +0.230363826239128, -0.000703163481769],
        [-0.230363800456036, +0.973104570632801, +0.000118545368117],
        [+0.000711560162594, +0.000046626402444, +0.999999745754024],
    ]
    matrix = gcrf_to_itrf_matrix(tt_from_utc(datetime(2007, 4, 5, 12, tzinfo=UTC)), eop)
    # El tiempo interno resuelve 0.1 µs, que equivale a 1e-11 rad de rotación.
    np.testing.assert_allclose(matrix, expected, rtol=0, atol=2e-11)


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["utc"])
def test_matches_orekit(case: dict[str, object]) -> None:
    """Misma serie EOP en ambos: tolerancia de 3e-10 rad, unos 2 mm en órbita baja."""
    t = tt_from_utc(datetime.fromisoformat(str(case["utc"])))
    matrix = gcrf_to_itrf_matrix(t, bundled_eop().at(t))
    np.testing.assert_allclose(matrix, np.array(case["matrix"]), rtol=0, atol=3e-10)
    np.testing.assert_allclose(matrix @ matrix.T, np.eye(3), rtol=0, atol=1e-14)


R_GCRF = np.array([4.2e6, -3.1e6, 4.4e6])
V_GCRF = np.array([4.9e3, 5.7e3, -0.7e3])
T = tt_from_utc(datetime(2025, 3, 1, 6, tzinfo=UTC))


def test_state_round_trip() -> None:
    eop = bundled_eop().at(T)
    r, v = itrf_to_gcrf_state(T, eop, *gcrf_to_itrf_state(T, eop, R_GCRF, V_GCRF))
    np.testing.assert_allclose(r, R_GCRF, rtol=1e-12)
    np.testing.assert_allclose(v, V_GCRF, rtol=1e-12)


def test_itrf_velocity_is_the_derivative_of_itrf_position() -> None:
    """Diferencias centradas de la posición en ITRF, sin usar la velocidad angular."""
    table = bundled_eop()
    step = 10.0

    def position(dt: float) -> np.ndarray:
        # Trayectoria recta: su derivada en GCRF es exactamente V_GCRF.
        matrix = gcrf_to_itrf_matrix(T + dt, table.at(T + dt))
        return np.asarray(matrix @ (R_GCRF + V_GCRF * dt))

    near = (position(step) - position(-step)) / (2 * step)
    far = (position(2 * step) - position(-2 * step)) / (4 * step)
    derivative = (4 * near - far) / 3
    _, v_itrf = gcrf_to_itrf_state(T, table.at(T), R_GCRF, V_GCRF)
    np.testing.assert_allclose(v_itrf, derivative, rtol=0, atol=1e-4)


def test_fixed_station_moves_with_the_earth() -> None:
    """Un punto fijo en el ecuador se mueve a unos 465.1 m/s en GCRF."""
    eop = bundled_eop().at(T)
    _, v = itrf_to_gcrf_state(T, eop, [6378137.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    assert np.linalg.norm(v) == pytest.approx(465.1, abs=0.01)


def test_repeated_orientation_does_not_depend_on_previous_calls() -> None:
    """Los resultados guardados no se mezclan entre fechas ni se pueden alterar."""
    table = bundled_eop()
    first = gcrf_to_itrf_matrix(8.0e8, table.at(8.0e8))
    gcrf_to_itrf_matrix(8.0e8 + 60.0, table.at(8.0e8 + 60.0))
    fresh = EopTable.from_file(EOP_FILE)
    again = gcrf_to_itrf_matrix(8.0e8, fresh.at(8.0e8))
    np.testing.assert_array_equal(again, first)
    with pytest.raises(ValueError, match="read-only"):
        again[0, 0] = 0.0


def test_teme_matches_the_published_example() -> None:
    """Vallado et al. (2006), AIAA 2006-6753, apéndice C."""
    eop = EopValues(-0.439961, -0.140682 * ARCSEC, 0.333309 * ARCSEC, 0.0, 0.0)
    t = tt_from_utc(datetime(2004, 4, 6, 7, 51, 28, 386000, tzinfo=UTC))
    r_teme = 1e3 * np.array([5094.1801072, 6127.6447052, 6380.3445327])
    v_teme = 1e3 * np.array([-4.746131494, 0.785817998, 5.531931288])
    r, v = gcrf_to_itrf_state(t, eop, *teme_to_gcrf_state(t, eop, r_teme, v_teme))
    expected = [-1033.479383, 7901.2952754, 6380.3565958]
    np.testing.assert_allclose(r, 1e3 * np.array(expected), atol=0.01)
    expected = [-3.22563652, -2.87245145, 5.531924446]
    np.testing.assert_allclose(v, 1e3 * np.array(expected), atol=1e-4)
