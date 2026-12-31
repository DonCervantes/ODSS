"""Reportes de validación."""

import math
from pathlib import Path

import numpy as np
import pytest

from odss.io.reports import (
    Chart,
    Criterion,
    Report,
    Series,
    Table,
    format_number,
    write_report,
)

X = np.arange(5.0)


def report(series: int = 2) -> Report:
    lines = [Series(f"serie {k}", X, X * (k + 1), points=k == 1) for k in range(series)]
    return Report(
        title="Prueba",
        summary="Resumen.",
        criteria=[
            Criterion("A", "bien", 0.01, 0.1, "m"),
            Criterion("B", "mal", 0.2, 0.1, "m"),
        ],
        model=["modelo"],
        assumptions=["supuesto"],
        configuration={"Semilla": "7"},
        metrics=Table(("Caso", "RMS"), [("uno", "2")]),
        charts=[
            Chart("figura", "Título", "x", "y", lines, [("Límite", 2.0)], log=True),
            Chart("lineal", "Otra", "x", "y", lines),
        ],
    )


def test_report_contains_every_section(tmp_path: Path) -> None:
    path = tmp_path / "nueva" / "reporte.md"
    write_report(report(), path)
    text = path.read_text("utf-8")
    assert "| A | bien | 0,010 m | 0,10 m | ✔ Cumple |" in text
    assert "| B | mal | 0,20 m | 0,10 m | ✘ No cumple |" in text
    assert "| Caso | RMS |\n| --- | --- |\n| uno | 2 |" in text
    assert "![Título](figura.svg)" in text
    for expected in ("- modelo", "- supuesto", "| Semilla | 7 |", report().identifier):
        assert expected in text
    assert "<svg" in path.with_name("figura.svg").read_text("utf-8")


def test_same_data_produces_the_same_files(tmp_path: Path) -> None:
    for name in ("a", "b"):
        write_report(report(), tmp_path / name / "reporte.md")
    for name in ("reporte.md", "figura.svg", "lineal.svg"):
        first, second = (tmp_path / folder / name for folder in ("a", "b"))
        assert first.read_bytes() == second.read_bytes()


def test_identifier_depends_on_the_configuration() -> None:
    first, second = report(), report()
    second.configuration["Semilla"] = "8"
    assert first.identifier != second.identifier


@pytest.mark.parametrize("measured", [0.1, 1.0, math.nan, math.inf])
def test_criterion_fails_at_the_limit_or_without_a_value(measured: float) -> None:
    assert not Criterion("A", "", measured, 0.1, "").passed


@pytest.mark.parametrize(
    ("measured", "passed"), [(0.0, True), (1e-9, False), (math.nan, False)]
)
def test_inclusive_criterion_accepts_the_limit(measured: float, passed: bool) -> None:
    assert Criterion("A", "", measured, 0.0, "", inclusive=True).passed is passed


@pytest.mark.parametrize("series", [0, 4])
def test_number_of_series_is_limited(tmp_path: Path, series: int) -> None:
    with pytest.raises(ValueError, match="de 1 a 3 series"):
        write_report(report(series), tmp_path / "reporte.md")


@pytest.mark.parametrize(
    ("value", "text"),
    [
        (0.0, "0"),
        (0.0166, "0,017"),
        (0.999, "1,0"),
        (12.34, "12"),
        (-0.5, "-0,50"),
        (6.82e-7, "6,8 × 10⁻⁷"),
        (9.99e-6, "1,0 × 10⁻⁵"),
        (5e4, "5,0 × 10⁴"),
        (math.nan, "nan"),
    ],
)
def test_format_number(value: float, text: str) -> None:
    assert format_number(value) == text
