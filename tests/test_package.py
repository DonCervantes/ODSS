"""Pruebas de la estructura básica del paquete."""

import importlib
from importlib.metadata import version

import pytest

import odss


def test_version_matches_metadata() -> None:
    assert odss.__version__ == version("odss")


@pytest.mark.parametrize(
    "name",
    ["config", "core", "models", "subsystems", "adapters", "io", "validation"],
)
def test_subpackage_is_importable_and_documented(name: str) -> None:
    module = importlib.import_module(f"odss.{name}")
    assert module.__doc__
