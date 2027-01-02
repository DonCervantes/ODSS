"""Pruebas de la estructura básica del paquete."""

import importlib
import re
from importlib.metadata import version
from pathlib import Path

import pytest

import odss

ROOT = Path(odss.__file__).parent
MODELS = [
    f"odss.{package}.{path.stem}"
    for package in ("models", "subsystems")
    for path in sorted((ROOT / package).glob("[!_]*.py"))
] + [
    "odss.core.elements",
    "odss.core.eop",
    "odss.core.frames",
    "odss.core.integrators",
    "odss.core.quaternion",
    "odss.core.time",
    "odss.validation.metrics",
]
"""Módulos con un modelo físico o matemático."""


def test_version_matches_metadata() -> None:
    assert odss.__version__ == version("odss")


@pytest.mark.parametrize(
    "name",
    ["config", "core", "models", "subsystems", "io", "validation"],
)
def test_subpackage_is_importable_and_documented(name: str) -> None:
    module = importlib.import_module(f"odss.{name}")
    assert module.__doc__


@pytest.mark.parametrize("name", MODELS)
def test_models_state_their_assumptions_and_references(name: str) -> None:
    """Lo pide NFR-003. Incluye los módulos nuevos de ``models`` y ``subsystems``."""
    doc = importlib.import_module(name).__doc__ or ""
    notes, _, references = doc.partition("\nReferences\n----------\n")
    assert re.search(r"\nNotes\n-----\n(.*\n)*Supuestos:\n\n- ", notes)
    assert references.strip()
