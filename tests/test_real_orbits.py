"""Pruebas de la comparación con satélites reales, con órbitas sintéticas.

Las órbitas medidas no están en el repositorio, por su licencia.
"""

import io
import math
import tarfile
from datetime import UTC, date, datetime, timedelta
from pathlib import Path

import numpy as np
import pytest

from odss.core.constants import R_EARTH
from odss.core.elements import OrbitalElements, elements_to_state
from odss.core.eop import bundled_eop
from odss.core.frames import gcrf_to_itrf_state
from odss.core.time import tt_from_utc
from odss.io.reports import write_report
from odss.models.geopotential import MAX_DEGREE
from odss.validation.real_orbits import (
    ACTIVITY,
    TYPICAL_BALLISTIC,
    Arc,
    RealOrbit,
    compare,
    drag_effect,
    orbital_components,
    overlap_differences,
    parse_sp3,
    plane_separation,
    propagate,
    read_planet,
    read_spire,
    real_orbit_report,
    select,
    solar_activity,
)

GPS_START = datetime(2025, 3, 1, 1, 2, 16, tzinfo=UTC)
# El tiempo GPS va 18 s por delante de UTC desde 2017.
T0 = tt_from_utc(GPS_START - timedelta(seconds=18))


def initial(altitude: float = 500e3) -> np.ndarray:
    elements = OrbitalElements(
        R_EARTH + altitude, 0.001, math.radians(97.4), 1.0, 0.5, 0.2
    )
    return np.concatenate(elements_to_state(elements))


Y0 = initial()


def simulated_arc(offset: float, count: int) -> Arc:
    """Tramo de una órbita de ODSS, con un estado por minuto."""
    t = T0 + offset + 60.0 * np.arange(count)
    return Arc(t, propagate(TYPICAL_BALLISTIC, T0, Y0, t[-1] - T0)(t))


def sp3(arc: Arc) -> str:
    """Escribir un tramo como los de UCAR."""
    lines = ["#cV2025  3  1", "%c    cc GPS ccc", "%c cc cc ccc ccc", "/*"]
    for t, state in zip(arc.t, arc.states, strict=True):
        r, v = gcrf_to_itrf_state(t, bundled_eop().at(t), state[:3], state[3:])
        moment = GPS_START + timedelta(seconds=round(t - T0, 3))
        lines.append(f"*  {moment:%Y %m %d %H %M %S}.00000000")
        for kind, values in (("P", r / 1e3), ("V", v * 10.0)):
            fields = "".join(f"{x:14.6f}" for x in (*values, 999999.999999))
            lines.append(f"{kind}L99{fields}")
    return "\n".join([*lines, "EOF"])


def write_spire(path: Path, arcs: list[Arc]) -> None:
    with tarfile.open(path, "w:gz") as archive:
        for k, arc in enumerate(arcs):
            content = sp3(arc).encode("ascii")
            info = tarfile.TarInfo(f"leoOrb_2025.060.126.{k:02d}_0001.0001_sp3")
            info.size = len(content)
            archive.addfile(info, io.BytesIO(content))


def write_planet(folder: Path, final: np.ndarray, duration: float) -> list[Path]:
    """Escribir los tres archivos, con un Flock y otros que se deben omitir."""
    paths = [folder / name for name in ("a.states", "b.states", "estado.txt")]
    for path, t, state in ((paths[0], T0, Y0), (paths[1], T0 + duration, final)):
        row = " ".join(f"{x:.15e}" for x in (t, *state, 60.0))
        path.write_text("".join(f"{n} {row} inf\n" for n in ("24aa", "s1", "24bb")))
    paths[2].write_text(
        "# hw_id\n24aa Flock 4a-1 24aa Operational\ns1 SkySat-A s1 Operational\n"
        "24cc Flock 4a-2 24cc Operational\n"
    )
    return paths


def test_sp3_round_trip() -> None:
    arc = simulated_arc(0.0, 5)
    read = parse_sp3(sp3(arc))
    np.testing.assert_allclose(read.t, arc.t, rtol=0, atol=1e-6)
    np.testing.assert_allclose(read.states[:, :3], arc.states[:, :3], atol=2e-3)
    np.testing.assert_allclose(read.states[:, 3:], arc.states[:, 3:], atol=2e-6)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "no es SP3-c"),
        ("#cP2025", "no es SP3-c"),
        ("#cV2025\n%c    cc UTC ccc", "no usa tiempo GPS"),
    ],
)
def test_other_formats_are_rejected(text: str, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        parse_sp3(text)


def test_plane_separation_of_a_known_rotation() -> None:
    """Girar el plano un ángulo pequeño alrededor de r no mueve el satélite."""
    r, v = Y0[:3], Y0[3:]
    axis, angle = r / np.linalg.norm(r), 1e-4
    turned = (
        v * math.cos(angle)
        + np.cross(axis, v) * math.sin(angle)
        + axis * (axis @ v) * (1 - math.cos(angle))
    )
    states = np.concatenate((r, turned))[None]
    expected = angle * np.linalg.norm(r)
    assert plane_separation(states, Y0[None])[0] == pytest.approx(expected)
    np.testing.assert_allclose(orbital_components(states, Y0[None]), 0.0, atol=1e-9)


def test_components_of_a_known_shift() -> None:
    r, v = Y0[:3], Y0[3:]
    radial, normal = r / np.linalg.norm(r), np.cross(r, v)
    normal /= np.linalg.norm(normal)
    shift = 3.0 * radial + 20.0 * np.cross(normal, radial) - 5.0 * normal
    states = np.concatenate((r + shift, v))[None]
    np.testing.assert_allclose(
        orbital_components(states, Y0[None]), [[3.0, 20.0, -5.0]], atol=1e-8
    )


def test_an_orbit_of_odss_matches_itself(tmp_path: Path) -> None:
    """Un error de marco, de tiempo o de unidades daría kilómetros."""
    path = tmp_path / "spire.tar.gz"
    # Los tramos empiezan en segundos distintos, como los reales, y se solapan.
    write_spire(path, [simulated_arc(3000.0 + 25.0, 30), simulated_arc(0.0, 60)])
    (orbit,) = read_spire(path)
    assert (orbit.name, len(orbit.arcs)) == ("126", 2)
    assert orbit.altitude == pytest.approx(500e3, abs=15e3)
    assert math.degrees(orbit.inclination) == pytest.approx(97.4, abs=0.1)
    overlap = overlap_differences(orbit)
    assert len(overlap) == 9
    assert np.max(overlap) < 0.5

    comparison = compare(orbit)
    assert np.max(comparison.distance) < 1.0
    assert np.max(comparison.plane) < 0.1
    # Con otra gravedad, la misma órbita se aparta.
    assert np.max(compare(orbit, degree=4).distance) > 100.0


def test_report_with_both_sources(tmp_path: Path) -> None:
    duration = 7200.0
    end = T0 + duration
    final = propagate(60.0, T0, Y0, duration, MAX_DEGREE)(np.array([end]))[0]
    files = write_planet(tmp_path, final, duration)
    planet = read_planet(*files)
    assert [(o.name, o.ballistic) for o in planet] == [("24aa", 60.0)]
    spire = RealOrbit("Spire", "126", (simulated_arc(0.0, 20),), TYPICAL_BALLISTIC)

    simple = [compare(orbit) for orbit in (spire, *planet)]
    full = [compare(orbit, degree=MAX_DEGREE) for orbit in (spire, *planet)]
    assert simple[0].distance[-1] < 0.01 < simple[1].distance[-1]
    assert full[1].distance[-1] < 0.01 < full[0].distance[-1]
    solar = [
        compare(orbit, degree=MAX_DEGREE, solar=True) for orbit in (spire, *planet)
    ]
    drag = drag_effect(planet, solar[1:], factors=(0.0, 3.0), workers=1)
    behind, ahead, real = (float(row[1].replace(",", ".")) for row in drag.rows)
    # Más arrastre baja la órbita y adelanta el satélite.
    assert behind < 0.0 < ahead
    assert ahead == pytest.approx(-2.0 * behind, rel=0.1)
    # En esa fecha, NRLMSISE-00 da más densidad que la atmósfera exponencial.
    assert 0.0 < real < ahead

    report = real_orbit_report(simple, full, solar, drag, files)
    write_report(report, tmp_path / "reales.md")
    assert [criterion.passed for criterion in report.criteria] == [True] * 6


def test_solar_activity_of_each_date() -> None:
    """Una órbita que empieza un día puede transcurrir casi toda en el siguiente."""

    def orbit(start: float, end: float) -> RealOrbit:
        arcs = (Arc(T0 + np.array([h * 3600.0]), Y0[None]) for h in (start, end))
        return RealOrbit("x", "x", tuple(arcs), 60.0)

    first, second = ACTIVITY[date(2025, 3, 1)], ACTIVITY[date(2025, 3, 2)]
    assert solar_activity(orbit(0.0, 23.0)) == first
    assert solar_activity(orbit(22.2, 46.2)) == second
    with pytest.raises(ValueError, match="2025-03-03"):
        solar_activity(orbit(48.0, 72.0))


def test_only_altitudes_within_the_requirement() -> None:
    orbits = [
        RealOrbit("x", str(h), (Arc(np.zeros(1), initial(h * 1e3)[None]),), 60.0)
        for h in (350, 420, 580, 700)
    ]
    assert [orbit.name for orbit in select(orbits)] == ["420", "580"]
