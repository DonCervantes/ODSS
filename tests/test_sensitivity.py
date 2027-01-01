"""Pruebas del análisis de sensibilidad."""

import math
import tomllib
from pathlib import Path

import numpy as np
import pytest

from odss.core.constants import MU_EARTH, R_EARTH
from odss.io.reports import write_report
from odss.validation.sensitivity import (
    MISSION_PARAMETERS,
    OUTPUTS,
    Analysis,
    Field,
    Parameter,
    analyze,
    change_parameter,
    nominal_value,
    sensitivity_report,
)

SCENARIOS = Path(__file__).parents[1] / "escenarios"
MISSION = SCENARIOS / "mision_400km.toml"
TEXT = """\
# masa = 9
masa = 4.0  # masa = 5
giro = [0.3, 0.0, -0.4]
otra_masa = 1
[[nodos]]
calor = 2
[[nodos]]
calor = 1e0
"""


def parameter(*fields: Field, values: tuple[float, ...] = (1.0, 2.0)) -> Parameter:
    return Parameter("dato", "", fields, values, "prueba")


def by_label(label: str) -> Parameter:
    (found,) = (p for p in MISSION_PARAMETERS if p.label == label)
    return found


def test_only_the_chosen_field_changes() -> None:
    text = change_parameter(TEXT, parameter(Field("masa")), 6.0)
    assert text == TEXT.replace("masa = 4.0", "masa = 6.0")


def test_vector_keeps_its_direction() -> None:
    spin = parameter(Field("giro"))
    assert nominal_value(TEXT, spin) == pytest.approx(0.5)
    data = tomllib.loads(change_parameter(TEXT, spin, 1.0))
    assert data["giro"] == pytest.approx([0.6, 0.0, -0.8])


def test_other_fields_keep_the_proportion() -> None:
    both = parameter(Field("masa"), Field("calor"))
    data = tomllib.loads(change_parameter(TEXT, both, 2.0))
    assert (data["masa"], data["otra_masa"]) == (2.0, 1)
    assert [node["calor"] for node in data["nodos"]] == [1.0, 0.5]


def test_one_of_several_appearances() -> None:
    data = tomllib.loads(change_parameter(TEXT, parameter(Field("calor", 1)), 3.0))
    assert [node["calor"] for node in data["nodos"]] == [2, 3.0]


def test_zero_can_change() -> None:
    assert change_parameter("g = 0 # dBi", parameter(Field("g")), -5.0) == (
        "g = -5.0 # dBi"
    )


@pytest.mark.parametrize("field", [Field("falta"), Field("calor", 2)])
def test_missing_field_is_an_error(field: Field) -> None:
    with pytest.raises(ValueError, match="no tiene el campo"):
        change_parameter(TEXT, parameter(field), 1.0)


@pytest.mark.parametrize("name", ["mision_400km", "mision_500km", "mision_600km"])
def test_intervals_include_the_nominal_value(name: str) -> None:
    text = (SCENARIOS / f"{name}.toml").read_text("utf-8")
    for item in MISSION_PARAMETERS:
        low, high = item.values[0], item.values[-1]
        assert low < nominal_value(text, item) < high, item.label
        assert list(item.values) == sorted(item.values)


@pytest.fixture(scope="module")
def short_mission(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, Analysis]:
    """Tres órbitas, con los datos cuyo efecto se puede calcular a mano."""
    path = tmp_path_factory.mktemp("sensibilidad") / "mision.toml"
    text = MISSION.read_text("utf-8")
    assert "duracion_s = 86400" in text
    path.write_text(text.replace("duracion_s = 86400", "duracion_s = 18000"), "utf-8")
    labels = (
        "Eficiencia de los paneles",
        "Arrastre, como área equivalente",
        "Potencia de transmisión",
        "G/T de la estación",
    )
    return path, analyze(path, [by_label(label) for label in labels], workers=2)


def test_surplus_energy_follows_the_efficiency(
    short_mission: tuple[Path, Analysis],
) -> None:
    """La energía generada es proporcional a la eficiencia; el consumo no cambia."""
    analysis = short_mission[1]
    effect = analysis.effects[0]
    nominal, minutes = analysis.nominal["energy"], 92.4
    consumed = 2.5 * minutes / 60.0
    for value, outcome in zip(effect.parameter.values, effect.outcomes, strict=True):
        expected = (nominal + consumed) * value / 0.27 - consumed
        assert outcome["energy"] == pytest.approx(expected, abs=1e-3)
        assert outcome["decay"] == analysis.nominal["decay"]


def test_discharge_covers_the_shadow(short_mission: tuple[Path, Analysis]) -> None:
    """En la sombra, la batería entrega el consumo y las pérdidas de descarga."""
    shadow, capacity = 34.7 / 60.0, 43.0
    expected = 100.0 * 2.5 * shadow / 0.95 / capacity
    # Cerca de la sombra los paneles pueden generar menos de lo que se consume.
    discharge = short_mission[1].nominal["discharge"]
    assert expected * 0.97 < discharge < expected * 1.3


def test_decay_matches_the_analytic_rate(short_mission: tuple[Path, Analysis]) -> None:
    """El semieje mayor de una órbita circular baja ``ρ·Cd·A/m·√(μa)`` por segundo."""
    analysis = short_mission[1]
    density, coefficient, mass = 3.725e-12, 2.2, 4.0
    rate = density * coefficient / mass * math.sqrt(MU_EARTH * (R_EARTH + 400e3))
    nominal = analysis.nominal["decay"]
    # La altitud real cambia con el achatamiento de la Tierra, y la densidad con ella.
    assert nominal == pytest.approx(0.039 * rate * 86400.0, rel=0.25)
    light, heavy = (outcome["decay"] for outcome in analysis.effects[1].outcomes)
    np.testing.assert_allclose([light, heavy], [nominal / 3, nominal * 3], rtol=0.02)


def test_link_margin_changes_by_the_same_decibels(
    short_mission: tuple[Path, Analysis],
) -> None:
    analysis = short_mission[1]
    nominal = analysis.nominal["margin"]
    power, station = analysis.effects[2:]
    half, double = (outcome["margin"] - nominal for outcome in power.outcomes)
    assert (half, double) == pytest.approx((-3.0103, 3.0103), abs=1e-4)
    worse, better = (outcome["margin"] - nominal for outcome in station.outcomes)
    assert (worse, better) == pytest.approx((-5.0, 4.0))


def test_report_shows_the_effects(
    short_mission: tuple[Path, Analysis], tmp_path: Path
) -> None:
    path, analysis = short_mission
    report = sensitivity_report(path, analysis)
    write_report(report, tmp_path / "sensibilidad.md")
    (row,) = (r for r in report.metrics.rows if r[0] == "G/T de la estación")
    assert [cell == "—" for cell in row[1:]] == [True] * 5 + [False]
    assert len(row) == len(OUTPUTS) + 1
    chart = (tmp_path / "sensibilidad_margin.svg").read_text("utf-8")
    assert chart.startswith("<?xml")
    assert [c.name for c in report.charts] == ["sensibilidad_margin"]


def test_short_simulation_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "mision.toml"
    text = MISSION.read_text("utf-8").replace("duracion_s = 86400", "duracion_s = 6000")
    path.write_text(text, "utf-8")
    with pytest.raises(ValueError, match="al menos dos órbitas"):
        analyze(path, [], workers=1)
