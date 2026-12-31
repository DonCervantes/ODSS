"""Comparación del Sol y la Luna con las efemérides DE441 de JPL."""

import json
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest

from odss.core.messages import Array
from odss.core.time import JD_J2000, SECONDS_PER_DAY
from odss.models.ephemeris import moon_state, sun_state

HORIZONS = json.loads(
    (Path(__file__).parent / "data" / "horizons_bodies.json").read_text("utf-8")
)
TIMES = [(jd - JD_J2000) * SECONDS_PER_DAY for jd in HORIZONS["jd_tt"]]
State = Callable[[float], tuple[Array, Array]]


@pytest.mark.parametrize(
    ("body", "state", "limit"),
    [("sun", sun_state, 10e3), ("moon", moon_state, 32e3)],
)
def test_matches_jpl_horizons(body: str, state: State, limit: float) -> None:
    """El criterio de T-2.6 es un grado; aquí se exige mucho más."""
    computed = np.array([state(t)[0] for t in TIMES])
    error = np.linalg.norm(computed - np.array(HORIZONS[body]), axis=1)
    assert len(error) == 40
    assert np.max(error) < limit


@pytest.mark.parametrize(
    ("state", "limit"), [(sun_state, 0.01), (moon_state, 0.2)], ids=["sun", "moon"]
)
def test_velocity_is_the_derivative_of_the_position(state: State, limit: float) -> None:
    for t in TIMES:
        slope = (state(t + 500.0)[0] - state(t - 500.0)[0]) / 1000.0
        assert np.linalg.norm(state(t)[1] - slope) < limit
