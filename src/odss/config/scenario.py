"""Escenarios en archivos TOML.

En el archivo, cada campo lleva su unidad en el nombre: kilómetros y grados donde
son más cómodos. Al leerlo se convierten a metros y radianes, las unidades del
resto del simulador.
"""

import math
import tomllib
from collections.abc import Collection
from dataclasses import dataclass
from datetime import datetime
from difflib import get_close_matches
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import R_EARTH
from odss.core.elements import OrbitalElements, elements_to_state
from odss.core.eop import EopTable, bundled_eop
from odss.core.integrators import DOP853, RK4, Integrator
from odss.core.scheduler import Dynamics, Simulation, Subsystem
from odss.core.time import tt_from_utc
from odss.models.atmosphere import ExponentialAtmosphere, Layer
from odss.models.attitude import RigidBody, SpacecraftDynamics
from odss.models.drag import Drag
from odss.models.orbit import OrbitDynamics
from odss.models.srp import SolarPressure
from odss.subsystems.adcs import (
    BdotController,
    MagneticEnvironment,
    Magnetorquer,
)
from odss.subsystems.orbit_products import OrbitProducts

FORMAT_VERSION = 1
MIN_ALTITUDE = 100e3
"""Altitud mínima del perigeo [m]."""
MAX_ALTITUDE = 2000e3
"""Altitud máxima del apogeo [m]: límite de la órbita baja."""

_FIRST_ROTATION = 0.5
"""Giro máximo en el primer paso de cada intervalo [rad]."""

_MAX_CONTROL_ROTATION = math.pi / 4
"""Giro inicial máximo por intervalo con B-dot [rad], la mitad del límite estable."""


class ScenarioError(ValueError):
    """El archivo de escenario no es válido."""


@dataclass(frozen=True, slots=True)
class InitialAttitude:
    """Cuerpo rígido y su actitud inicial.

    Attributes
    ----------
    body
        Cuerpo rígido con su inercia.
    q
        Cuaternión unitario de ECI a cuerpo, con el escalar al final.
    omega
        Velocidad angular respecto a ECI, en ejes del cuerpo [rad/s].
    """

    body: RigidBody
    q: tuple[float, ...]
    omega: tuple[float, ...]


@dataclass(frozen=True, slots=True)
class BdotControl:
    """Control B-dot y su actuador magnético.

    Attributes
    ----------
    gain
        Ganancia [A·m²·s/T].
    max_moment
        Momento magnético máximo [A·m²].
    """

    gain: float
    max_moment: float


@dataclass(frozen=True, slots=True)
class Scenario:
    """Escenario validado, en unidades SI y radianes.

    Attributes
    ----------
    start
        Fecha inicial, con zona horaria.
    duration, step, output_step
        Duración, intervalo de control y tiempo entre resultados [s].
    seed
        Semilla de la simulación.
    elements
        Elementos orbitales iniciales en GCRF.
    dynamics
        Dinámica orbital con las fuerzas elegidas y los datos de orientación terrestre.
    attitude
        Actitud inicial, o ``None`` para simular solo la órbita.
    control
        Control de actitud, o ``None`` para que el satélite gire libremente.
    integrator
        Integrador configurado.
    source
        Texto original del archivo, para guardarlo con los resultados.
    """

    start: datetime
    duration: float
    step: float
    output_step: float
    seed: int
    elements: OrbitalElements
    dynamics: OrbitDynamics
    attitude: InitialAttitude | None
    control: BdotControl | None
    integrator: Integrator
    source: str

    def simulation(self) -> Simulation:
        """Crear la simulación, que queda validada y lista para ejecutarse."""
        dynamics: Dynamics = self.dynamics
        eop = self.dynamics.eop
        subsystems: list[Subsystem] = [OrbitProducts(eop)]
        y0 = np.concatenate(elements_to_state(self.elements))
        if self.attitude is not None:
            magnetic = self.control is not None
            dynamics = SpacecraftDynamics(self.dynamics, self.attitude.body, magnetic)
            y0 = np.concatenate((y0, self.attitude.q, self.attitude.omega))
            subsystems.append(MagneticEnvironment(eop))
        if self.control is not None:
            subsystems.append(BdotController(self.control.gain))
            subsystems.append(Magnetorquer(self.control.max_moment))
        return Simulation(
            dynamics=dynamics,
            y0=y0,
            integrator=self.integrator,
            subsystems=subsystems,
            t0=tt_from_utc(self.start),
            duration=self.duration,
            step=self.step,
            output_every=round(self.output_step / self.step),
            seed=self.seed,
        )


def load_scenario(path: Path) -> Scenario:
    """Leer y validar un escenario.

    Raises
    ------
    ScenarioError
        Si el archivo no es TOML, le faltan campos, tiene campos desconocidos o
        algún valor está fuera de rango. El mensaje indica el campo.
    """
    try:
        # utf-8-sig también acepta la marca que añaden algunos editores de Windows.
        source = path.read_text(encoding="utf-8-sig")
        data = tomllib.loads(source)
    except (UnicodeDecodeError, tomllib.TOMLDecodeError) as error:
        raise ScenarioError(f"{path.name} no es un archivo TOML: {error}") from error
    try:
        scenario = _parse(data, source, path.parent)
        scenario.simulation()
    except ValueError as error:
        raise ScenarioError(f"{path.name}: {error}") from error
    return scenario


def _parse(data: dict[str, Any], source: str, folder: Path) -> Scenario:
    root = _Table("", data)
    version = root.integer("version", low=1)
    if version != FORMAT_VERSION:
        raise ScenarioError(
            f"version = {version}, pero este programa solo lee la {FORMAT_VERSION}"
        )

    table = root.table("simulacion")
    start = table.date("inicio")
    duration = table.number("duracion_s", above=0.0)
    step = table.number("intervalo_s", above=0.0)
    output_step = table.number("salida_s", above=0.0)
    ratio = output_step / step
    if round(ratio) < 1 or not math.isclose(ratio, round(ratio), rel_tol=1e-9):
        raise ScenarioError("simulacion.salida_s debe ser múltiplo de intervalo_s")
    seed = table.integer("semilla", low=0, default=0)
    eop_file = table.text("archivo_eop", default="")
    table.finish()

    elements = _parse_orbit(root.table("orbita"))

    eop = _load_eop(folder / eop_file) if eop_file else bundled_eop()
    inertia_needed = "actitud" in root
    dynamics, body = _parse_dynamics(root, eop, inertia_needed)
    attitude = None
    if body is not None and inertia_needed:
        attitude = _parse_attitude(root.table("actitud"), body)
    control = None
    if "control" in root:
        control = _parse_control(root.table("control"), step, attitude)
    integrator = _parse_integrator(
        root.table("integrador", optional=True), step, attitude
    )
    root.finish()
    return Scenario(
        start=start,
        duration=duration,
        step=step,
        output_step=output_step,
        seed=seed,
        elements=elements,
        dynamics=dynamics,
        attitude=attitude,
        control=control,
        integrator=integrator,
        source=source,
    )


def _parse_orbit(table: "_Table") -> OrbitalElements:
    altitude = table.number("altitud_km") * 1e3
    eccentricity = table.number("excentricidad", low=0.0, below=1.0, default=0.0)
    inclination = table.number("inclinacion_deg", low=0.0, high=180.0)
    angles = [
        math.radians(table.number(key, low=-360.0, high=360.0, default=0.0))
        for key in ("raan_deg", "argumento_perigeo_deg", "anomalia_verdadera_deg")
    ]
    table.finish()
    a = R_EARTH + altitude
    perigee = a * (1.0 - eccentricity) - R_EARTH
    apogee = a * (1.0 + eccentricity) - R_EARTH
    # El margen evita rechazar los límites exactos por redondeo.
    if perigee < MIN_ALTITUDE - 1e-3 or apogee > MAX_ALTITUDE + 1e-3:
        raise ScenarioError(
            f"orbita: el perigeo queda a {perigee / 1e3:.1f} km y el apogeo a "
            f"{apogee / 1e3:.1f} km; deben estar entre {MIN_ALTITUDE / 1e3:.0f} y "
            f"{MAX_ALTITUDE / 1e3:.0f} km"
        )
    return OrbitalElements(a, eccentricity, math.radians(inclination), *angles)


def _parse_dynamics(
    root: "_Table", eop: EopTable, inertia_needed: bool
) -> tuple[OrbitDynamics, RigidBody | None]:
    forces = root.table("fuerzas", optional=True)
    j2 = forces.boolean("j2", default=True)
    drag = forces.boolean("arrastre", default=False)
    pressure = forces.boolean("presion_solar", default=False)
    sun = forces.boolean("gravedad_sol", default=False)
    moon = forces.boolean("gravedad_luna", default=False)
    forces.finish()

    # Los datos de una fuerza apagada se admiten y se validan, pero no se exigen:
    # así se puede encender y apagar cada fuerza sin borrar el resto del archivo.
    unused = 1.0
    table = root.table("satelite", optional=not (drag or pressure or inertia_needed))
    mass = table.number(
        "masa_kg", above=0.0, default=None if drag or pressure else unused
    )
    drag_area = table.number(
        "area_arrastre_m2", above=0.0, default=None if drag else unused
    )
    drag_coefficient = table.number("coeficiente_arrastre", above=0.0, default=2.2)
    solar_area = table.number(
        "area_solar_m2", above=0.0, default=None if pressure else unused
    )
    solar_coefficient = table.number(
        "coeficiente_radiacion", low=1.0, high=2.0, default=1.5
    )
    body = _parse_body(table) if inertia_needed or "inercia_kg_m2" in table else None
    table.finish()
    atmosphere = _parse_atmosphere(root)
    dynamics = OrbitDynamics(
        j2=j2,
        drag=Drag(mass, drag_area, drag_coefficient, atmosphere) if drag else None,
        solar_pressure=(
            SolarPressure(mass, solar_area, solar_coefficient) if pressure else None
        ),
        sun_gravity=sun,
        moon_gravity=moon,
        eop=eop,
    )
    return dynamics, body


def _parse_body(table: "_Table") -> RigidBody:
    values = table.numbers("inercia_kg_m2", shapes=((3,), (3, 3)))
    matrix = np.diag(values) if values.ndim == 1 else values
    first, second, third = ((x, y, z) for x, y, z in matrix.tolist())
    try:
        return RigidBody((first, second, third))
    except ValueError as error:
        raise ScenarioError(f"satelite.inercia_kg_m2: {error}") from error


def _parse_attitude(table: "_Table", body: RigidBody) -> InitialAttitude:
    omega = np.radians(table.numbers("velocidad_angular_deg_s", shapes=((3,),)))
    q = table.numbers("cuaternion", shapes=((4,),), default=[0.0, 0.0, 0.0, 1.0])
    table.finish()
    norm = float(np.linalg.norm(q))
    # Se admite el redondeo de escribir pocas cifras, pero no un error de captura.
    if abs(norm - 1.0) > 1e-3:
        raise ScenarioError(f"actitud.cuaternion debe tener norma 1, no {norm:.4f}")
    return InitialAttitude(body, tuple((q / norm).tolist()), tuple(omega.tolist()))


def _parse_control(
    table: "_Table", step: float, attitude: InitialAttitude | None
) -> BdotControl:
    if attitude is None:
        raise ScenarioError("[control] necesita también la sección [actitud]")
    table.text("tipo", choices=("bdot",))
    control = BdotControl(
        gain=table.number("ganancia_a_m2_s_t", above=0.0),
        max_moment=table.number("momento_max_a_m2", above=0.0),
    )
    table.finish()
    speed = math.hypot(*attitude.omega)
    if speed * step > _MAX_CONTROL_ROTATION:
        raise ScenarioError(
            f"simulacion.intervalo_s = {step:g} es demasiado largo para B-dot: el "
            f"satélite gira {math.degrees(speed * step):.0f} grados por intervalo. "
            f"Usa {_MAX_CONTROL_ROTATION / speed:.3g} s o menos"
        )
    return control


def _parse_atmosphere(root: "_Table") -> ExponentialAtmosphere:
    if "atmosfera" not in root:
        return ExponentialAtmosphere()
    table = root.table("atmosfera")
    layer = Layer(
        base=table.number("altitud_base_km", low=0.0) * 1e3,
        density=table.number("densidad_base_kg_m3", above=0.0),
        scale=table.number("altura_escala_km", low=1.0) * 1e3,
    )
    table.finish()
    return ExponentialAtmosphere((layer,))


def _parse_integrator(
    table: "_Table", step: float, attitude: InitialAttitude | None
) -> Integrator:
    kind = table.text("tipo", default="dop853", choices=("dop853", "rk4"))
    integrator: Integrator
    if kind == "rk4":
        integrator = RK4(table.number("paso_s", above=0.0))
    else:
        rtol = table.number("rtol", low=1e-13, high=1e-3, default=1e-10)
        position = table.number("atol_posicion_m", above=0.0, default=1e-8)
        velocity = table.number("atol_velocidad_m_s", above=0.0, default=1e-12)
        quaternion = table.number("atol_cuaternion", above=0.0, default=1e-12)
        rate = table.number("atol_giro_rad_s", above=0.0, default=1e-12)
        atol: tuple[float, ...] = (position,) * 3 + (velocity,) * 3
        first_step = step
        if attitude is not None:
            atol += (quaternion,) * 4 + (rate,) * 3
            # Un primer paso de varias vueltas desbordaría la ecuación de Euler.
            speed = math.hypot(*attitude.omega)
            if speed > 0.0:
                first_step = min(step, _FIRST_ROTATION / speed)
        integrator = DOP853(rtol, atol, first_step=first_step)
    table.finish()
    return integrator


def _load_eop(path: Path) -> EopTable:
    try:
        return EopTable.from_file(path)
    except OSError as error:
        raise ScenarioError(
            f"simulacion.archivo_eop: no se puede leer {path}"
        ) from error


class _Table:
    """Lector de una tabla TOML que recuerda qué campos se han pedido."""

    def __init__(self, name: str, data: dict[str, Any]) -> None:
        self._name = name
        self._data = data
        self._known: list[str] = []

    def __contains__(self, key: str) -> bool:
        return key in self._data

    def table(self, key: str, optional: bool = False) -> "_Table":
        value = self._get(key, {} if optional else None)
        if not isinstance(value, dict):
            raise ScenarioError(f"{key} debe ser una sección: [{key}]")
        return _Table(key, value)

    def number(
        self,
        key: str,
        *,
        low: float = -math.inf,
        high: float = math.inf,
        above: float = -math.inf,
        below: float = math.inf,
        default: float | None = None,
    ) -> float:
        value = self._get(key, default)
        # En Python, bool es un tipo de entero.
        if isinstance(value, bool) or not isinstance(value, int | float):
            raise ScenarioError(f"{self._path(key)} debe ser un número")
        if not math.isfinite(value):
            raise ScenarioError(f"{self._path(key)} debe ser finito")
        limits = [
            (value >= low, f"mayor o igual a {low:g}"),
            (value <= high, f"menor o igual a {high:g}"),
            (value > above, f"mayor que {above:g}"),
            (value < below, f"menor que {below:g}"),
        ]
        for valid, text in limits:
            if not valid:
                raise ScenarioError(f"{self._path(key)} = {value} debe ser {text}")
        return float(value)

    def integer(self, key: str, *, low: int, default: int | None = None) -> int:
        value = self._get(key, default)
        if isinstance(value, bool) or not isinstance(value, int):
            raise ScenarioError(f"{self._path(key)} debe ser un número entero")
        if value < low:
            raise ScenarioError(
                f"{self._path(key)} = {value} debe ser mayor o igual a {low}"
            )
        return value

    def boolean(self, key: str, *, default: bool) -> bool:
        value = self._get(key, default)
        if not isinstance(value, bool):
            raise ScenarioError(f"{self._path(key)} debe ser true o false")
        return value

    def text(
        self, key: str, *, default: str | None = None, choices: Collection[str] = ()
    ) -> str:
        value = self._get(key, default)
        if not isinstance(value, str):
            raise ScenarioError(f"{self._path(key)} debe ser un texto entre comillas")
        if choices and value not in choices:
            raise ScenarioError(
                f"{self._path(key)} = {value!r} debe ser uno de: {', '.join(choices)}"
            )
        return value

    def numbers(
        self,
        key: str,
        *,
        shapes: Collection[tuple[int, ...]],
        default: list[float] | None = None,
    ) -> NDArray[np.float64]:
        value = self._get(key, default)
        try:
            array = np.array(value)
        except ValueError:  # Filas de distinto tamaño.
            array = np.array(None)
        if array.dtype.kind not in "if" or array.shape not in shapes:
            sizes = " o de ".join("x".join(map(str, shape)) for shape in shapes)
            raise ScenarioError(
                f"{self._path(key)} debe ser una lista de {sizes} números"
            )
        if not np.isfinite(array).all():
            raise ScenarioError(f"{self._path(key)} debe tener valores finitos")
        return array.astype(np.float64)

    def date(self, key: str) -> datetime:
        value = self._get(key, None)
        if not isinstance(value, datetime) or value.tzinfo is None:
            raise ScenarioError(
                f"{self._path(key)} debe ser una fecha con hora y zona, sin "
                "comillas, como 2025-03-01T00:00:00Z"
            )
        return value

    def finish(self) -> None:
        """Rechazar los campos que nadie pidió, casi siempre errores de escritura."""
        for key in self._data:
            if key not in self._known:
                close = get_close_matches(key, self._known, n=1)
                hint = f"; ¿quisiste decir {close[0]}?" if close else ""
                raise ScenarioError(f"{self._path(key)} no es un campo conocido{hint}")

    def _get(self, key: str, default: Any) -> Any:
        self._known.append(key)
        value = self._data.get(key, default)
        if value is None:
            raise ScenarioError(f"Falta {self._path(key)}")
        return value

    def _path(self, key: str) -> str:
        return f"{self._name}.{key}" if self._name else key
