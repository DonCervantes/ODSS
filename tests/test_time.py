"""Pruebas de las conversiones de tiempo."""

import math
from datetime import UTC, datetime, timedelta, timezone

import erfa
import pytest

from odss.core.time import (
    JD_J2000,
    gmst,
    julian_date_tt,
    julian_date_utc,
    tt_from_utc,
)


@pytest.mark.parametrize(
    ("utc", "tt"),
    [
        # Definición de J2000.0: TT = UTC + 32 s + 32.184 s.
        (datetime(2000, 1, 1, 11, 58, 55, 816000, UTC), 0.0),
        # 9132 días después de J2000, con 37 segundos intercalares.
        (datetime(2025, 1, 1, 12, tzinfo=UTC), 9132 * 86400 + 37 + 32.184),
    ],
)
def test_tt_from_utc(utc: datetime, tt: float) -> None:
    assert tt_from_utc(utc) == pytest.approx(tt, abs=1e-6)


def test_vallado_example() -> None:
    """Vallado (2013), ejemplo 3-15: JD TT del 6 de abril de 2004."""
    t = tt_from_utc(datetime(2004, 4, 6, 7, 51, 28, 386009, UTC))
    assert sum(julian_date_tt(t)) == pytest.approx(2453101.828154745, abs=1e-8)


def test_leap_second_is_counted() -> None:
    before = tt_from_utc(datetime(2016, 12, 31, 23, 59, 59, tzinfo=UTC))
    after = tt_from_utc(datetime(2017, 1, 1, tzinfo=UTC))
    assert after - before == pytest.approx(2.0, abs=1e-6)


def test_other_time_zones_are_converted() -> None:
    mexico = timezone(timedelta(hours=-6))
    assert tt_from_utc(datetime(2025, 1, 1, 6, tzinfo=mexico)) == tt_from_utc(
        datetime(2025, 1, 1, 12, tzinfo=UTC)
    )


def test_utc_round_trip() -> None:
    t = tt_from_utc(datetime(2025, 3, 1, 18, tzinfo=UTC))
    assert sum(julian_date_utc(t)) == pytest.approx(2460736.25, abs=1e-9)


@pytest.mark.parametrize(
    "utc", [datetime(2025, 1, 1), datetime(1971, 12, 31, tzinfo=UTC)]
)
def test_invalid_dates_are_rejected(utc: datetime) -> None:
    with pytest.raises(ValueError):
        tt_from_utc(utc)


def test_gmst_published_example() -> None:
    """Meeus, ejemplo 12.a: 10 de abril de 1987 a 0h UT, 13h 10m 46.3668s."""
    hours = 13 + 10 / 60 + 46.3668 / 3600
    one_ms = 2 * math.pi / 86_400_000
    assert gmst(2446895.5) == pytest.approx(math.radians(15 * hours), abs=one_ms)


@pytest.mark.parametrize("days", [-9000.3, 0.0, 8766.123, 9496.9])
def test_gmst_matches_sofa(days: float) -> None:
    one_ms = 2 * math.pi / 86_400_000
    difference = gmst(JD_J2000, days) - erfa.gmst82(JD_J2000, days)
    assert abs(math.remainder(difference, 2 * math.pi)) < one_ms
