"""Conversiones de tiempo.

El tiempo interno del simulador son segundos TT desde J2000.0
(JD 2451545.0 TT). Las fechas julianas se manejan en dos partes para no perder
precisión.

Notes
-----
``TT = TAI + 32,184 s``, y TAI es UTC más los segundos intercalares.

Supuestos:

- TT es el tiempo de la dinámica: se omiten los efectos relativistas;
- las fechas son de 1972 en adelante, cuando UTC ya usa segundos intercalares enteros.

References
----------
- IERS Conventions (2010), nota técnica 36, capítulo 10.
- Meeus (1998), *Astronomical Algorithms*, ecuación 12.4: tiempo sidéreo.
"""

import math
from datetime import UTC, datetime

import erfa

JD_J2000 = 2_451_545.0
"""Fecha juliana de J2000.0."""

SECONDS_PER_DAY = 86_400.0
"""Segundos SI por día juliano."""


def tt_from_utc(utc: datetime) -> float:
    """Convertir una fecha UTC al tiempo interno.

    Parameters
    ----------
    utc
        Fecha con zona horaria, de 1972 en adelante. ``datetime`` no puede
        representar el instante 23:59:60 de un segundo intercalar.

    Returns
    -------
    float
        Segundos TT desde J2000.0, con resolución cercana a 0.1 µs.
    """
    if utc.tzinfo is None:
        raise ValueError("La fecha debe tener zona horaria; usa datetime.UTC")
    utc = utc.astimezone(UTC)
    if utc.year < 1972:
        raise ValueError("UTC con segundos intercalares solo existe desde 1972")
    utc1, utc2 = erfa.dtf2d(
        "UTC",
        utc.year,
        utc.month,
        utc.day,
        utc.hour,
        utc.minute,
        utc.second + utc.microsecond * 1e-6,
    )
    tt1, tt2 = erfa.taitt(*erfa.utctai(utc1, utc2))
    return float(((tt1 - JD_J2000) + tt2) * SECONDS_PER_DAY)


def julian_date_tt(t: float) -> tuple[float, float]:
    """Obtener la fecha juliana TT, en dos partes, del tiempo interno."""
    return JD_J2000, t / SECONDS_PER_DAY


def julian_date_utc(t: float) -> tuple[float, float]:
    """Obtener la fecha juliana UTC, en dos partes, del tiempo interno.

    Usa la convención cuasi juliana de SOFA en los días con segundo intercalar.
    """
    utc1, utc2 = erfa.taiutc(*erfa.tttai(*julian_date_tt(t)))
    return float(utc1), float(utc2)


def gmst(jd_ut1_1: float, jd_ut1_2: float = 0.0) -> float:
    """Calcular el tiempo sidéreo medio de Greenwich (IAU 1982).

    Sirve para pruebas y estimaciones. La transformación a ITRF usa el ángulo de
    rotación terrestre, no esta función.

    Parameters
    ----------
    jd_ut1_1, jd_ut1_2
        Fecha juliana UT1 en dos partes, cuya suma es la fecha.

    Returns
    -------
    float
        GMST en radianes, en el intervalo [0, 2π).

    References
    ----------
    Meeus, *Astronomical Algorithms*, ecuación 12.4.
    """
    days = (jd_ut1_1 - JD_J2000) + jd_ut1_2
    centuries = days / 36_525.0
    degrees = (
        280.46061837
        + 360.98564736629 * days
        + 0.000387933 * centuries**2
        - centuries**3 / 38_710_000.0
    )
    return math.radians(degrees % 360.0)
