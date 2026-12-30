"""Pruebas de la lectura e interpolación de EOP."""

import math
from datetime import UTC, datetime
from pathlib import Path

import pytest

from odss.core.eop import EopTable, bundled_eop
from odss.core.time import tt_from_utc

ARCSEC = math.pi / 648000


def row(mjd: int, ut1_utc: float, x: float = 0.0) -> str:
    return f"0 0 0 0 {mjd}.00 {x} 0.2 {ut1_utc} 0.0001 -0.0001"


def test_values_at_midnight_match_the_file() -> None:
    eop = bundled_eop().at(tt_from_utc(datetime(2024, 1, 1, tzinfo=UTC)))
    assert eop.ut1_utc == pytest.approx(0.0087572, abs=1e-9)
    assert eop.xp == pytest.approx(0.136896 * ARCSEC, rel=1e-9)
    assert eop.yp == pytest.approx(0.202197 * ARCSEC, rel=1e-9)
    assert eop.dx == pytest.approx(0.000283 * ARCSEC, rel=1e-6)
    assert eop.dy == pytest.approx(-0.000183 * ARCSEC, rel=1e-6)


@pytest.mark.parametrize("hours", [3, 36, 60, 90, 117])
def test_interpolation_is_exact_for_cubics(hours: int) -> None:
    def cubic(day: float) -> float:
        return 0.1 + 0.02 * day - 0.003 * day**2 + 0.0004 * day**3

    table = EopTable("\n".join(row(60310 + d, 0.0, cubic(d)) for d in range(6)))
    t = tt_from_utc(datetime(2024, 1, 1, tzinfo=UTC)) + hours * 3600
    assert table.at(t).xp == pytest.approx(cubic(hours / 24) * ARCSEC, rel=1e-8)


def test_ut1_is_continuous_across_a_leap_second() -> None:
    """El 1 de enero de 2017 UT1-UTC saltó un segundo; UT1-TAI, no."""
    table = EopTable(
        "\n".join(row(57752 + d, -0.4 if d < 2 else 0.6) for d in range(4))
    )
    before = tt_from_utc(datetime(2016, 12, 31, 12, tzinfo=UTC))
    after = tt_from_utc(datetime(2017, 1, 1, 12, tzinfo=UTC))
    assert table.at(before).ut1_utc == pytest.approx(-0.4, abs=1e-9)
    assert table.at(after).ut1_utc == pytest.approx(0.6, abs=1e-9)


@pytest.mark.parametrize("year", [2023, 2026])
def test_dates_outside_the_file_are_rejected(year: int) -> None:
    with pytest.raises(ValueError, match="fuera de los datos EOP"):
        bundled_eop().at(tt_from_utc(datetime(year, 6, 1, tzinfo=UTC)))


def test_nan_time_is_rejected() -> None:
    with pytest.raises(ValueError, match="finito"):
        bundled_eop().at(math.nan)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("hola mundo", "formato"),
        (row(60310, 0.0), "incompleto"),
        ("\n".join(row(m, 0.0) for m in (1, 2, 3, 5)), "huecos"),
    ],
)
def test_invalid_files_are_rejected(tmp_path: Path, text: str, message: str) -> None:
    path = tmp_path / "eop.txt"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        EopTable.from_file(path)
