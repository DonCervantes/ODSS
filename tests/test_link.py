"""Enlace de radio (VAL-COM-01 y REQ-COM-001)."""

import math
from pathlib import Path

import numpy as np
import pytest

from odss.config import load_scenario
from odss.io.link_report import link_report
from odss.io.passes import passes_by_station
from odss.io.reports import write_report
from odss.io.results import Results, load_results, run_to_file
from odss.models.link import Link, Transmitter, free_space_loss

ROOT = Path(__file__).parents[1]
EXAMPLE = ROOT / "escenarios" / "pases_cu.toml"


@pytest.fixture(scope="module")
def results(tmp_path_factory: pytest.TempPathFactory) -> Results:
    """Ejemplo publicado."""
    path = tmp_path_factory.mktemp("enlace") / "enlace.h5"
    run_to_file(load_scenario(EXAMPLE), path)
    return load_results(path)


@pytest.mark.parametrize("megahertz", [145.9, 437.0, 2245.0, 8200.0])
@pytest.mark.parametrize("kilometers", [100.0, 500.0, 2000.0])
def test_free_space_loss(megahertz: float, kilometers: float) -> None:
    """VAL-COM-01: forma habitual en decibelios, con km y MHz.

    La constante es 20 log10(4π 10⁹ / 299 792 458) = 32.4478 dB.
    """
    expected = 20 * math.log10(kilometers) + 20 * math.log10(megahertz) + 32.4478
    loss = 10 * math.log10(free_space_loss(1e3 * kilometers, 1e6 * megahertz))
    assert loss == pytest.approx(expected, abs=1e-4)


def test_budget_matches_the_hand_calculation() -> None:
    """REQ-COM-001: cada término se calculó a mano, con dos decimales.

    EIRP = 3.01 + 2.00 - 1.00 = 4.01 dBW. Pérdida a 1000 km y 437 MHz = 145.26 dB.
    C/N0 = 4.01 - 145.26 - 5.00 - 12.00 + 228.60 = 70.35 dBHz.
    Eb/N0 = 70.35 - 10 log10(9600) = 70.35 - 39.82 = 30.53 dB.
    """
    link = Link(Transmitter(437e6, 2.0, 2.0, 1.0, 9600.0), 5.0, 12.0)
    assert link.transmitter.eirp == pytest.approx(4.01, abs=0.005)
    assert float(link.c_n0(1e6, -12.0)) == pytest.approx(70.35, abs=0.02)
    assert float(link.eb_n0(1e6, -12.0)) == pytest.approx(30.53, abs=0.02)
    assert float(link.margin(1e6, -12.0)) == pytest.approx(18.53, abs=0.02)
    # Al doble de distancia se pierden 6.02 dB.
    near, far = link.eb_n0(np.array([1e6, 2e6]), -12.0)
    assert near - far == pytest.approx(20 * math.log10(2))


@pytest.mark.parametrize(
    ("values", "error"),
    [
        ((0.0, 1.0, 0.0, 0.0, 9600.0), "frecuencia"),
        ((437e6, math.inf, 0.0, 0.0, 9600.0), "potencia"),
        ((437e6, 1.0, math.nan, 0.0, 9600.0), "ganancia"),
        ((437e6, 1.0, 0.0, -1.0, 9600.0), "pérdida de línea"),
        ((437e6, 1.0, 0.0, 0.0, math.nan), "tasa de bits"),
    ],
)
def test_invalid_transmitters_are_rejected(
    values: tuple[float, float, float, float, float], error: str
) -> None:
    with pytest.raises(ValueError, match=error):
        Transmitter(*values)


def test_invalid_links_are_rejected() -> None:
    transmitter = Transmitter(437e6, 1.0, 0.0, 0.0, 9600.0)
    with pytest.raises(ValueError, match="otras pérdidas"):
        Link(transmitter, -1.0, 12.0)
    with pytest.raises(ValueError, match="requerido"):
        Link(transmitter, 1.0, math.nan)


def test_report_matches_the_saved_budget(results: Results, tmp_path: Path) -> None:
    """Los extremos de cada pase acotan lo que la simulación guardó durante él."""
    report = link_report(results)
    rows = iter(report.metrics.rows)
    t = results.t - results.t[0]
    for k, items in enumerate(passes_by_station(results).values()):
        for item in items:
            row = next(rows)
            worst, best = (
                float(value.replace(",", ".")) for value in row[6].split(" y ")
            )
            inside = (t >= item.start) & (t <= item.end)
            saved = results.series["LinkBudget/eb_n0"][inside, k]
            assert worst - 0.05 <= np.min(saved) < worst + 1.5
            assert best - 1.5 < np.max(saved) <= best + 0.05
            assert float(row[7].replace(",", ".")) == pytest.approx(
                worst - 12, abs=0.11
            )
    assert next(rows, None) is None
    assert [criterion.passed for criterion in report.criteria] == [True, True]
    write_report(report, tmp_path / "enlace.md")
    for k in (1, 2):
        assert "<svg" in (tmp_path / f"enlace_{k}.svg").read_text("utf-8")


def test_weak_link_and_station_without_passes(tmp_path: Path) -> None:
    """Con 20 dB menos no hay enlace. Una estación sin pases no se evalúa."""
    text = EXAMPLE.read_text("utf-8")
    for old, new in (
        ("potencia_w = 1", "potencia_w = 0.01"),
        ("duracion_s = 86400", "duracion_s = 6000"),
    ):
        assert old in text
        text = text.replace(old, new)
    path = tmp_path / "e.toml"
    path.write_text(text, encoding="utf-8")
    run_to_file(load_scenario(path), tmp_path / "e.h5")
    report = link_report(load_results(tmp_path / "e.h5"))
    assert report.metrics.rows[0][:2] == ["Ciudad Universitaria, sin pases", "-"]
    (criterion,) = report.criteria
    assert "Svalbard" in criterion.description
    assert not criterion.passed
    margin = float(report.metrics.rows[1][7].replace(",", "."))
    assert criterion.measured == pytest.approx(-margin, abs=0.05)


def test_results_without_link_are_rejected() -> None:
    with pytest.raises(ValueError, match="no incluyen el enlace"):
        link_report(Results(np.zeros(2), {}, {}, {}))


def test_published_report_is_up_to_date(results: Results) -> None:
    """Si cambian el escenario o el modelo, hay que regenerar el reporte."""
    published = (ROOT / "docs" / "validacion" / "enlace.md").read_text("utf-8")
    for row in link_report(results).metrics.rows:
        assert f"| {' | '.join(row)} |" in published
