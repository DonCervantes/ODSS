"""Resultados en archivos HDF5.

Cada archivo se describe a sí mismo: incluye el escenario original, la versión del
simulador y de las bibliotecas numéricas, y la unidad de cada serie. No guarda la
fecha de ejecución, para que dos ejecuciones iguales produzcan archivos idénticos.

Estructura::

    /t                      tiempos de salida [s TT desde J2000]
    /OrbitState/r_eci       un grupo por mensaje y una serie por campo
    /OrbitState/v_eci
    /EarthFixedState/...    posición y velocidad en ECEF
    /OsculatingElements/... elementos orbitales, en metros y radianes
"""

import json
import platform
from collections.abc import Callable, Iterable
from dataclasses import dataclass, fields
from importlib.metadata import version
from pathlib import Path
from types import TracebackType
from typing import Any, Self

import h5py
import numpy as np
from numpy.typing import NDArray

from odss.config import Scenario
from odss.core.bus import Bus
from odss.core.messages import Message

Array = NDArray[np.float64]

FORMAT_VERSION = 1
BATCH = 1000
"""Salidas que se acumulan en memoria antes de escribirlas."""


class ResultWriter:
    """Escritor de resultados por lotes, para usarse con ``with``.

    Escribe en un archivo ``.partial`` y lo renombra solo si la simulación termina.
    Si se interrumpe, el archivo parcial queda disponible para diagnóstico y nunca
    se confunde con un resultado completo.
    """

    def __init__(
        self,
        path: Path,
        kinds: Iterable[type[Message]],
        attributes: dict[str, Any],
        *,
        overwrite: bool = False,
    ) -> None:
        if path.exists() and not overwrite:
            raise FileExistsError(f"Ya existe {path}; usa overwrite para reemplazarlo")
        self._path = path
        self._partial = path.with_name(path.name + ".partial")
        self._kinds = sorted(kinds, key=lambda kind: kind.__name__)
        self._attributes = attributes
        self._rows: dict[str, list[Any]] = {"t": []}
        self._units = {"t": "s"}
        for kind in self._kinds:
            for item in fields(kind):
                if item.name != "t":
                    name = f"{kind.__name__}/{item.name}"
                    self._rows[name] = []
                    self._units[name] = item.metadata.get("unit", "")

    def __enter__(self) -> Self:
        self._file = h5py.File(self._partial, "w")
        self._file.attrs["format_version"] = FORMAT_VERSION
        for name, value in self._attributes.items():
            self._file.attrs[name] = value
        return self

    def __exit__(
        self,
        kind: type[BaseException] | None,
        error: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        try:
            self._flush()
        finally:
            self._file.close()
        if error is None:
            self._partial.replace(self._path)

    def record(self, t: float, bus: Bus) -> None:
        """Registrar el último valor de cada mensaje."""
        self._rows["t"].append(t)
        for kind in self._kinds:
            message = bus.latest(kind)
            for item in fields(kind):
                if item.name != "t":
                    value = getattr(message, item.name)
                    self._rows[f"{kind.__name__}/{item.name}"].append(value)
        if len(self._rows["t"]) >= BATCH:
            self._flush()

    def _create(self, name: str, shape: tuple[int, ...]) -> None:
        dataset = self._file.create_dataset(
            name,
            shape=(0, *shape),
            maxshape=(None, *shape),
            chunks=(BATCH, *shape),
            dtype="f8",
            compression="gzip",
            shuffle=True,
        )
        dataset.attrs["unit"] = self._units[name]
        if name == "t":
            dataset.attrs["description"] = "Segundos TT desde J2000.0"

    def _flush(self) -> None:
        for name, rows in self._rows.items():
            if rows:
                values = np.array(rows)
                # El tamaño de algunas series solo se conoce con el primer valor.
                if name not in self._file:
                    self._create(name, values.shape[1:])
                dataset = self._file[name]
                start = len(dataset)
                dataset.resize(start + len(rows), axis=0)
                dataset[start:] = values
                rows.clear()
        self._file.flush()


@dataclass(frozen=True, slots=True, eq=False)
class Results:
    """Resultados leídos de un archivo.

    Attributes
    ----------
    t
        Tiempos de salida [s TT desde J2000].
    series
        Series por nombre, como ``"OrbitState/r_eci"``. La primera dimensión es el
        tiempo.
    units
        Unidad de cada serie.
    attributes
        Metadatos: escenario, versiones y datos de orientación terrestre.
    """

    t: Array
    series: dict[str, Array]
    units: dict[str, str]
    attributes: dict[str, Any]


def run_to_file(
    scenario: Scenario,
    path: Path,
    *,
    overwrite: bool = False,
    progress: Callable[[float], None] | None = None,
) -> None:
    """Ejecutar un escenario y guardar sus resultados.

    Parameters
    ----------
    scenario
        Escenario.
    path
        Archivo de resultados.
    overwrite
        Reemplaza el archivo si ya existe.
    progress
        Se llama en cada salida con la fracción simulada, de 0 a 1.

    Raises
    ------
    FileExistsError
        Si el archivo ya existe y no se pidió reemplazarlo.
    """
    simulation = scenario.simulation()
    kinds = simulation.dynamics.outputs().union(
        *(subsystem.outputs() for subsystem in simulation.subsystems),
        {type(event) for event in simulation.events},
    )
    libraries = {name: version(name) for name in ("numpy", "scipy", "pyerfa", "h5py")}
    attributes = {
        "odss_version": version("odss"),
        "python_version": platform.python_version(),
        "libraries": json.dumps(libraries),
        "scenario": scenario.source,
        "start": scenario.start.isoformat(),
        "seed": scenario.seed,
        "eop_sha256": scenario.dynamics.eop.sha256,
    }
    with ResultWriter(path, kinds, attributes, overwrite=overwrite) as writer:

        def record(t: float, bus: Bus) -> None:
            writer.record(t, bus)
            if progress is not None:
                progress((t - simulation.t0) / simulation.duration)

        simulation.run(record)


def load_results(path: Path) -> Results:
    """Leer un archivo de resultados completo en memoria."""
    with h5py.File(path, "r") as file:
        attributes = {
            name: value.item() if isinstance(value, np.generic) else value
            for name, value in file.attrs.items()
        }
        found = attributes.get("format_version")
        if found != FORMAT_VERSION:
            raise ValueError(
                f"{path.name} tiene formato {found}; se esperaba {FORMAT_VERSION}"
            )
        series: dict[str, Array] = {}
        units: dict[str, str] = {}
        for group in file.values():
            if isinstance(group, h5py.Group):
                for dataset in group.values():
                    name = dataset.name.lstrip("/")
                    series[name] = dataset[:]
                    units[name] = dataset.attrs["unit"]
        return Results(file["t"][:], series, units, attributes)
