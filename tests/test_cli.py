"""Línea de comandos (T-8.1)."""

import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import odss
from odss.cli import _show_progress, main
from odss.config import load_scenario
from odss.io import results
from odss.io.results import load_results, run_to_file
from odss.io.summary_report import summary_report

SCENARIOS = Path(__file__).parents[1] / "escenarios"
Capture = pytest.CaptureFixture[str]


def shorten(name: str, folder: Path, *changes: tuple[str, str]) -> Path:
    """Copiar un ejemplo con cambios, para que la prueba sea rápida."""
    text = (SCENARIOS / f"{name}.toml").read_text("utf-8")
    for old, new in changes:
        assert old in text
        text = text.replace(old, new)
    path = folder / f"{name}.toml"
    path.write_text(text, encoding="utf-8")
    return path


ORBIT = (("duracion_s = 86400", "duracion_s = 1200"),)
PASSES = (("duracion_s = 86400", "duracion_s = 6000"),)
ENERGY = (("duracion_s = 16680", "duracion_s = 9000"),)


def test_run_produces_results_and_reports(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: Capture
) -> None:
    """Criterio de aceptación de T-8.1, con la carpeta por defecto."""
    monkeypatch.chdir(tmp_path)
    path = shorten("pases_cu", tmp_path, *PASSES)
    assert main(["run", path.name]) == 0
    folder = tmp_path / "resultados" / "pases_cu"
    assert {item.name for item in folder.iterdir()} == {
        "resultados.h5",
        "resumen.md",
        "resumen_altitud.svg",
        "enlace.md",
        "enlace_1.svg",
    }
    assert load_results(folder / "resultados.h5").attributes["scenario"] == (
        path.read_text("utf-8")
    )
    output = capsys.readouterr()
    assert "  cumple: Eb/N0 que falta" in output.out
    assert output.err == ""
    summary = (folder / "resumen.md").read_text("utf-8")
    assert "| Ciudad Universitaria, sin pases | - | - | - |" in summary
    assert "| Svalbard | 2025-03-01 00:20:56 | 2,1 | 5,5 |" in summary
    assert "## Resultado" not in summary


def test_complete_mission_makes_every_report(tmp_path: Path) -> None:
    """Todos los subsistemas funcionan juntos y no cambian la órbita."""
    short = ("duracion_s = 86400", "duracion_s = 6000")
    path = shorten("mision_600km", tmp_path, short)
    folder = tmp_path / "completa"
    assert main(["run", str(path), "-o", str(folder)]) == 0
    names = {item.stem for item in folder.glob("*.md")}
    assert names == {"resumen", "energia", "temperatura", "enlace"}
    text = path.read_text("utf-8")
    path.write_text(text[: text.index("[actitud]")], encoding="utf-8")
    assert main(["run", str(path), "-o", str(tmp_path / "orbita")]) == 0
    complete, orbit = (
        load_results(tmp_path / name / "resultados.h5").series["OrbitState/r_eci"]
        for name in ("completa", "orbita")
    )
    assert np.max(np.abs(complete - orbit)) < 1e-3


def test_existing_files_are_not_replaced_by_accident(
    tmp_path: Path, capsys: Capture
) -> None:
    path, folder = shorten("heliosincrona_500km", tmp_path, *ORBIT), tmp_path / "salida"
    folder.mkdir()
    note = folder / "energia.md"
    note.write_text("importante", encoding="utf-8")
    assert main(["run", str(path), "-o", str(folder)]) == 1
    assert "no está vacía; usa --force" in capsys.readouterr().err
    assert list(folder.iterdir()) == [note]
    # Con --force se avisa de los reportes que no corresponden a esta ejecución.
    assert main(["run", str(path), "-o", str(folder), "--force"]) == 0
    assert f"Aviso: {note} es de una ejecución anterior" in capsys.readouterr().out
    assert note.read_text("utf-8") == "importante"
    assert main(["run", str(path), "-o", str(note)]) == 1
    assert "no es una carpeta" in capsys.readouterr().err


def test_report_uses_saved_results(tmp_path: Path, capsys: Capture) -> None:
    path = tmp_path / "datos.h5"
    run_to_file(load_scenario(shorten("energia_3u", tmp_path, *ENERGY)), path)
    assert main(["report", str(path)]) == 0
    first = (tmp_path / "energia.md").read_bytes()
    assert "Velocidad angular" in (tmp_path / "resumen.md").read_text("utf-8")
    assert main(["report", str(path)]) == 1
    assert "resumen.md; usa --force" in capsys.readouterr().err
    assert main(["report", str(path), "--force"]) == 0
    assert main(["report", str(path), "-o", str(tmp_path / "otra")]) == 0
    assert (tmp_path / "otra" / "energia.md").read_bytes() == first


def test_failed_criterion_is_shown_but_is_not_an_error(
    tmp_path: Path, capsys: Capture
) -> None:
    weak = ("potencia_w = 1", "potencia_w = 0.001")
    path = shorten("pases_cu", tmp_path, *PASSES, weak)
    assert main(["run", str(path), "-o", str(tmp_path / "salida")]) == 0
    assert "  NO CUMPLE: Eb/N0 que falta" in capsys.readouterr().out


def test_report_that_cannot_be_made_does_not_stop_the_others(
    tmp_path: Path, capsys: Capture
) -> None:
    """La energía por órbita necesita dos salidas por órbita."""
    sparse = [("duracion_s = 16680", "duracion_s = 9000")]
    sparse.append(("salida_s = 60", "salida_s = 3000"))
    path = shorten("energia_3u", tmp_path, *sparse)
    assert main(["run", str(path), "-o", str(tmp_path / "salida")]) == 1
    assert "no se pudo preparar" in capsys.readouterr().err
    assert (tmp_path / "salida" / "resumen.md").exists()


def test_validate_checks_every_file(tmp_path: Path, capsys: Capture) -> None:
    good = SCENARIOS / "termico_3u.toml"
    assert main(["validate", str(good)]) == 0
    assert (
        "válido. 9.25 h desde 2025-03-01 00:00 UTC (órbita, actitud, temperatura)"
        in capsys.readouterr().out
    )
    bad = shorten("termico_3u", tmp_path, ("altitud_km = 400", "altitud_km = 4"))
    missing = tmp_path / "no.toml"
    assert main(["validate", str(bad), str(missing), str(good)]) == 1
    output = capsys.readouterr()
    assert "orbita" in output.err
    assert f"no existe el archivo {missing}" in output.err
    assert "válido" in output.out
    assert main(["run", str(bad)]) == 1


def test_reentry_is_explained(tmp_path: Path, capsys: Capture) -> None:
    changes = [("duracion_s = 86400", "duracion_s = 86400")]
    changes.append(("altitud_km = 500", "altitud_km = 130"))
    path = shorten("heliosincrona_500km", tmp_path, *changes)
    folder = tmp_path / "salida"
    assert main(["run", str(path), "-o", str(folder)]) == 1
    error = capsys.readouterr().err
    assert "El satélite reentró" in error
    assert f"hasta entonces está en {folder / 'resultados.h5.partial'}" in error
    assert not (folder / "resultados.h5").exists()


def test_files_that_are_not_results_are_rejected(
    tmp_path: Path, capsys: Capture
) -> None:
    path = tmp_path / "datos.h5"
    assert main(["report", str(path)]) == 1
    assert "no existe el archivo" in capsys.readouterr().err
    path.write_text("no es HDF5", encoding="utf-8")
    assert main(["report", str(path)]) == 1
    assert "no es un archivo de resultados válido" in capsys.readouterr().err


def test_interruption(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: Capture
) -> None:
    def interrupt(*_: Any, **__: Any) -> None:
        raise KeyboardInterrupt

    monkeypatch.setattr(results, "run_to_file", interrupt)
    path = SCENARIOS / "pases_cu.toml"
    assert main(["run", str(path), "-o", str(tmp_path / "salida")]) == 130
    assert "interrumpido" in capsys.readouterr().err


def test_progress(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: Capture
) -> None:
    found: list[float] = []
    scenario = load_scenario(shorten("heliosincrona_500km", tmp_path, *ORBIT))
    run_to_file(scenario, tmp_path / "x.h5", progress=found.append)
    assert found == pytest.approx([0.0, 0.5, 1.0])
    _show_progress(0.5)
    assert capsys.readouterr().err == ""
    monkeypatch.setattr(sys.stderr, "isatty", lambda: True)
    _show_progress(0.5)
    assert capsys.readouterr().err == "\r 50 %"


def test_summary_of_a_known_orbit(tmp_path: Path) -> None:
    """Órbita circular sin perturbaciones sobre el ecuador: nada cambia."""
    path = tmp_path / "e.toml"
    path.write_text(
        "version = 1\n[simulacion]\ninicio = 2025-03-01T00:00:00Z\n"
        "duracion_s = 6000\nintervalo_s = 60\nsalida_s = 600\n"
        "[orbita]\naltitud_km = 500\ninclinacion_deg = 0.1\n"
        "[fuerzas]\nj2 = false\n",
        encoding="utf-8",
    )
    run_to_file(load_scenario(path), tmp_path / "e.h5")
    report = summary_report(load_results(tmp_path / "e.h5"))
    rows = {row[0]: row[1:] for row in report.metrics.rows}
    assert rows["Semieje mayor [km]"] == ["6878,14"] * 4
    assert rows["Excentricidad"] == ["0,00000"] * 4
    assert rows["Inclinación [°]"] == ["0,100"] * 4
    assert rows["Altitud [km]"] == ["500,00"] * 4
    assert report.configuration["Fuerzas"] == "j2 no"


def test_module_and_accents_work_when_redirected() -> None:
    scenario = str(SCENARIOS / "energia_3u.toml")
    done = subprocess.run(
        [sys.executable, "-m", "odss", "validate", scenario],
        capture_output=True,
        check=True,
    )
    assert "válido" in done.stdout.decode("utf-8")


@pytest.mark.parametrize(
    ("arguments", "code", "expected"),
    [
        (["--version"], 0, f"ODSS {odss.__version__}"),
        (["--help"], 0, "simula un escenario"),
        (["run", "--help"], 0, "muestra esta ayuda"),
        ([], 2, ""),
        (["simular"], 2, ""),
    ],
)
def test_help_and_wrong_arguments(
    arguments: list[str], code: int, expected: str, capsys: Capture
) -> None:
    with pytest.raises(SystemExit) as stop:
        main(arguments)
    assert stop.value.code == code
    assert expected in capsys.readouterr().out
