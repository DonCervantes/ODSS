"""El documento de verificación y validación está al día (T-7.7)."""

import re
from pathlib import Path

ROOT = Path(__file__).parents[1]
DOCUMENT = (ROOT / "docs/verificacion.md").read_text("utf-8")
SPECIFICATION = (ROOT / "docs/especificaciones.md").read_text("utf-8")


def test_every_requirement_and_case_appears_once() -> None:
    rows = re.findall(
        r"^\| ((?:REQ|NFR|VAL|BM)-[\w-]*\d) \|", SPECIFICATION, re.MULTILINE
    )
    assert len(rows) == 37
    first_cells = re.findall(r"^\| ((?:REQ|NFR|VAL|BM)[^|]*) \|", DOCUMENT, re.M)
    covered = [name for cell in first_cells for name in cell.split(", ")]
    assert sorted(covered) == sorted(rows)


def test_every_cited_test_exists() -> None:
    cited = re.findall(r"`(test_\w+\.py)::(test_\w+)`", DOCUMENT)
    assert len(cited) > 15
    for file, name in cited:
        text = (ROOT / "tests" / file).read_text("utf-8")
        assert f"def {name}(" in text, f"{file}::{name}"


def test_every_standard_requirement_is_addressed() -> None:
    """La norma tiene 43 requisitos, con números no consecutivos hasta el 51."""
    section = DOCUMENT.split("## 10.")[1].split("## Referencias")[0]
    cells = re.findall(r"^\| ([\d, ]+) \|", section, re.MULTILINE)
    numbers = sorted(int(x) for cell in cells for x in cell.split(", "))
    missing = {1, 2, 3, 4, 5, 7, 8, 20}
    assert numbers == [n for n in range(1, 52) if n not in missing]
