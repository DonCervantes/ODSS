"""Pruebas de las operaciones con vectores."""

import numpy as np

from odss.core.vectors import cross


def test_cross_matches_numpy() -> None:
    rng = np.random.default_rng(1)
    for a, b in rng.normal(size=(20, 2, 3)):
        np.testing.assert_allclose(cross(a, b), np.cross(a, b), rtol=1e-13)
