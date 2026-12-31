"""Pruebas de la transformación de GCRF a ITRF."""

import json
import math
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pytest

from odss.core.eop import EopValues, bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.time import tt_from_utc

ARCSEC = math.pi / 648000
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
