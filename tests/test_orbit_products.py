"""Comparación de ECEF y elementos orbitales con Orekit.

Se parte de los estados en GCRF que calculó Orekit, para medir solo la conversión.
"""

import json
import math
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.eop import bundled_eop
from odss.core.messages import EarthFixedState, OrbitState, OsculatingElements
from odss.core.time import tt_from_utc
from odss.subsystems.orbit_products import OrbitProducts

OREKIT = json.loads(
    (Path(__file__).parent / "data" / "orekit_j2_orbits.json").read_text("utf-8")
)
T0 = tt_from_utc(datetime.fromisoformat(OREKIT["start"]))


@pytest.mark.parametrize("case", OREKIT["cases"], ids=lambda case: case["name"])
def test_matches_orekit(case: dict[str, Any]) -> None:
    products = OrbitProducts(bundled_eop())
    bus = Bus()
    for hour in range(24):
        t = T0 + 3600.0 * (hour + 1)
        state = np.array(case["hourly"][hour])
        bus.publish(OrbitState(t, state[:3], state[3:]))
        products.step(t, bus)

        fixed = bus.latest(EarthFixedState)
        expected = np.array(case["hourly_itrf"][hour])
        assert np.linalg.norm(fixed.r_ecef - expected[:3]) < 5e-3
        assert np.linalg.norm(fixed.v_ecef - expected[3:]) < 1e-4

        k = bus.latest(OsculatingElements)
        a, e, *angles = case["hourly_elements"][hour]
        assert k.a == pytest.approx(a, rel=1e-12)
        assert k.e == pytest.approx(e, abs=1e-12)
        for value, reference in zip((k.i, k.raan, k.argp, k.nu), angles, strict=True):
            assert abs(math.remainder(value - reference, math.tau)) < 1e-9
