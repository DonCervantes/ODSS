"""Escenarios en archivos TOML.

En el archivo, cada campo lleva su unidad en el nombre: kilómetros y grados donde
son más cómodos. Al leerlo se convierten a metros y radianes, las unidades del
resto del simulador.
"""

import math
import tomllib
from collections.abc import Collection, Iterator
from dataclasses import dataclass
from datetime import datetime
from difflib import get_close_matches
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from odss.core.constants import EARTH_ALBEDO, EARTH_INFRARED, R_EARTH
from odss.core.elements import OrbitalElements, elements_to_state
from odss.core.eop import EopTable, bundled_eop
from odss.core.integrators import DOP853, RK4, Integrator
from odss.core.messages import Message, OperatingMode
from odss.core.scheduler import Dynamics, Simulation, Subsystem
from odss.core.time import tt_from_utc
from odss.models.atmosphere import ExponentialAtmosphere, Layer
from odss.models.attitude import RigidBody, SpacecraftDynamics
from odss.models.drag import Drag
from odss.models.geopotential import MAX_DEGREE, Geopotential
from odss.models.link import Link, Transmitter
from odss.models.nrlmsise import Nrlmsise00
from odss.models.orbit import OrbitDynamics
from odss.models.power import Battery, SolarPanel
from odss.models.srp import SolarPressure
from odss.models.thermal import (
    Conductance,
    EarthRadiation,
    ThermalNetwork,
    ThermalNode,
    ThermalSurface,
)
from odss.models.visibility import MAX_SPACING, GroundStation
from odss.subsystems.adcs import (
    BdotController,
    MagneticEnvironment,
    Magnetorquer,
)
from odss.subsystems.comms import Downlink, GroundStations
from odss.subsystems.eps import PowerSystem
from odss.subsystems.orbit_products import OrbitProducts
from odss.subsystems.solar import SolarEnvironment
from odss.subsystems.thermal import ThermalSystem

FORMAT_VERSION = 1
MIN_ALTITUDE = 100e3
"""Altitud mínima del perigeo [m]."""
MAX_ALTITUDE = 2000e3
"""Altitud máxima del apogeo [m]: límite de la órbita baja."""

_FIRST_ROTATION = 0.5
"""Giro máximo en el primer paso de cada intervalo [rad]."""

_MAX_ROTATION = math.pi / 4
"""Giro inicial máximo por intervalo [rad].

Es la mitad del límite estable de B-dot. En la energía y el modelo térmico evita que
las muestras coincidan siempre con la misma orientación.
"""

_WATT_HOUR = 3600.0
_ZERO_CELSIUS = 273.15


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
class PowerConfiguration:
    """Paneles, batería y consumos.

    Attributes
    ----------
    panels
        Superficies solares.
    battery
        Batería.
    initial_energy
        Energía inicial de la batería [J].
    modes
        Nombre y consumo [W] de cada modo de operación.
    schedule
        Tiempo desde el inicio [s] y posición en ``modes`` de cada cambio de modo.
        El primero es el modo inicial.
    """

    panels: tuple[SolarPanel, ...]
    battery: Battery
    initial_energy: float
    modes: tuple[tuple[str, float], ...]
    schedule: tuple[tuple[float, int], ...]


@dataclass(frozen=True, slots=True)
class ThermalConfiguration:
    """Red de nodos térmicos.

    Attributes
    ----------
    names
        Nombre de cada nodo.
    network
        Nodos y conductancias.
    initial_temperature
        Temperatura inicial de cada nodo [K].
    earth
        Radiación de la Tierra.
    limits
        Temperatura mínima y máxima admitida en cada nodo [K]. Son infinitas si el
        escenario no las indica. No cambian la simulación: solo se usan en el reporte.
    """

    names: tuple[str, ...]
    network: ThermalNetwork
    initial_temperature: tuple[float, ...]
    earth: EarthRadiation
    limits: tuple[tuple[float, float], ...]


@dataclass(frozen=True, slots=True)
class LinkConfiguration:
    """Enlace de bajada con las estaciones.

    Attributes
    ----------
    link
        Transmisor, pérdidas y Eb/N0 requerido.
    g_t
        Ganancia de cada estación entre su temperatura de ruido [dB/K].
    """

    link: Link
    g_t: tuple[float, ...]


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
    power
        Sistema de energía, o ``None`` para no simularlo.
    thermal
        Modelo térmico, o ``None`` para no simularlo.
    stations
        Estaciones terrenas. Puede no haber ninguna.
    link
        Enlace de bajada, o ``None`` para no calcularlo.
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
    power: PowerConfiguration | None
    thermal: ThermalConfiguration | None
    stations: tuple[GroundStation, ...]
    link: LinkConfiguration | None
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
        if self.stations:
            subsystems.append(GroundStations(self.stations))
        if self.link is not None:
            subsystems.append(Downlink(self.link.link, self.link.g_t))
        t0 = tt_from_utc(self.start)
        events: list[Message] = []
        if self.power is not None or self.thermal is not None:
            subsystems.append(SolarEnvironment())
        if self.thermal is not None:
            subsystems.append(
                ThermalSystem(
                    self.thermal.network,
                    self.thermal.initial_temperature,
                    self.thermal.earth,
                )
            )
        if self.power is not None:
            loads = tuple(load for _, load in self.power.modes)
            subsystems.append(
                PowerSystem(
                    self.power.panels,
                    self.power.battery,
                    self.power.initial_energy,
                    loads,
                )
            )
            events += [OperatingMode(t0 + t, mode) for t, mode in self.power.schedule]
        return Simulation(
            dynamics=dynamics,
            y0=y0,
            integrator=self.integrator,
            subsystems=subsystems,
            t0=t0,
            duration=self.duration,
            step=self.step,
            output_every=round(self.output_step / self.step),
            events=events,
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
    power = None
    if "energia" in root:
        power = _parse_power(root.table("energia"), step, duration, attitude)
    thermal = None
    if "termico" in root:
        thermal = _parse_thermal(root.table("termico"), step, attitude)
    station_tables = root.tables("estaciones", optional=True)
    link = None
    if "enlace" in root:
        link = _parse_link(root.table("enlace"), station_tables)
    stations = _parse_stations(station_tables)
    if stations and output_step > MAX_SPACING:
        raise ScenarioError(
            f"simulacion.salida_s = {output_step:g} debe ser menor o igual a "
            f"{MAX_SPACING:g} para calcular los pases sobre las estaciones"
        )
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
        power=power,
        thermal=thermal,
        stations=stations,
        link=link,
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
    degree = forces.integer("grado_gravedad", low=2, high=MAX_DEGREE, default=2)
    if degree > 2 and not j2:
        raise ScenarioError("fuerzas.grado_gravedad mayor que 2 necesita j2 = true")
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
        geopotential=Geopotential(degree) if degree > 2 else None,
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
    _check_rotation(attitude, step, "B-dot")
    return control


def _check_rotation(attitude: InitialAttitude, step: float, user: str) -> None:
    speed = math.hypot(*attitude.omega)
    if speed * step > _MAX_ROTATION:
        raise ScenarioError(
            f"simulacion.intervalo_s = {step:g} es demasiado largo para {user}: el "
            f"satélite gira {math.degrees(speed * step):.0f} grados por intervalo. "
            f"Usa {_MAX_ROTATION / speed:.3g} s o menos"
        )


def _parse_power(
    table: "_Table", step: float, duration: float, attitude: InitialAttitude | None
) -> PowerConfiguration:
    if attitude is None:
        raise ScenarioError("[energia] necesita también la sección [actitud]")
    _check_rotation(attitude, step, "la energía")
    capacity = table.number("capacidad_wh", above=0.0) * _WATT_HOUR
    minimum = table.number("carga_minima", low=0.0, below=1.0)
    initial = table.number("carga_inicial", low=minimum, high=1.0)
    battery = Battery(
        capacity=capacity,
        minimum=minimum * capacity,
        charge_efficiency=table.number("eficiencia_carga", above=0.0, high=1.0),
        discharge_efficiency=table.number("eficiencia_descarga", above=0.0, high=1.0),
    )
    panels = tuple(_parse_panel(item) for item in table.tables("paneles"))

    loads = table.table("modos_w")
    modes = tuple((name, loads.number(name, low=0.0)) for name in loads)
    names = [name for name, _ in modes]
    schedule = [(0.0, names.index(table.text("modo_inicial", choices=names)))]
    for change in table.tables("cambios", optional=True):
        t = change.number("tiempo_s", above=schedule[-1][0], high=duration)
        if not math.isclose(t / step, round(t / step), rel_tol=1e-9):
            raise ScenarioError(
                f"{change.name}.tiempo_s debe ser múltiplo de simulacion.intervalo_s"
            )
        schedule.append((t, names.index(change.text("modo", choices=names))))
        change.finish()
    table.finish()
    return PowerConfiguration(
        panels, battery, initial * capacity, modes, tuple(schedule)
    )


def _parse_panel(table: "_Table") -> SolarPanel:
    panel = SolarPanel(
        normal=_parse_normal(table),
        area=table.number("area_m2", above=0.0),
        efficiency=table.number("eficiencia", above=0.0, high=1.0),
    )
    table.finish()
    return panel


def _parse_thermal(
    table: "_Table", step: float, attitude: InitialAttitude | None
) -> ThermalConfiguration:
    if attitude is None:
        raise ScenarioError("[termico] necesita también la sección [actitud]")
    _check_rotation(attitude, step, "el modelo térmico")
    earth = EarthRadiation(
        albedo=table.number("albedo", low=0.0, high=1.0, default=EARTH_ALBEDO),
        infrared=table.number(
            "infrarrojo_tierra_w_m2", low=0.0, default=EARTH_INFRARED
        ),
    )
    names: list[str] = []
    nodes, temperatures, limits = [], [], []
    for item in table.tables("nodos"):
        name = item.text("nombre")
        if name in names:
            raise ScenarioError(f"{item.name}.nombre = {name!r} está repetido")
        names.append(name)
        surfaces = item.tables("superficies", optional=True)
        nodes.append(
            ThermalNode(
                heat_capacity=item.number("capacidad_termica_j_k", low=1.0),
                surfaces=tuple(_parse_surface(surface) for surface in surfaces),
                internal_heat=item.number("calor_interno_w", low=0.0, default=0.0),
            )
        )
        initial = item.number("temperatura_inicial_c", above=-_ZERO_CELSIUS)
        temperatures.append(initial + _ZERO_CELSIUS)
        limits.append(_parse_temperature_limits(item))
        item.finish()
    if not nodes:
        raise ScenarioError("termico.nodos debe tener al menos un nodo")
    links = [
        _parse_conductance(item, names)
        for item in table.tables("conductancias", optional=True)
    ]
    table.finish()
    try:
        network = ThermalNetwork(tuple(nodes), tuple(links))
    except ValueError as error:
        raise ScenarioError(f"termico: {error}") from error
    return ThermalConfiguration(
        tuple(names), network, tuple(temperatures), earth, tuple(limits)
    )


def _parse_temperature_limits(table: "_Table") -> tuple[float, float]:
    low, high = -math.inf, math.inf
    if "temperatura_minima_c" in table:
        low = table.number("temperatura_minima_c", above=-_ZERO_CELSIUS)
    if "temperatura_maxima_c" in table:
        high = table.number("temperatura_maxima_c", above=max(low, -_ZERO_CELSIUS))
    return low + _ZERO_CELSIUS, high + _ZERO_CELSIUS


def _parse_conductance(table: "_Table", names: list[str]) -> Conductance:
    first = names.index(table.text("nodo_a", choices=names))
    second = names.index(table.text("nodo_b", choices=names))
    if first == second:
        raise ScenarioError(f"{table.name} debe unir dos nodos distintos")
    value = table.number("conductancia_w_k", above=0.0)
    table.finish()
    return Conductance(first, second, value)


def _parse_surface(table: "_Table") -> ThermalSurface:
    surface = ThermalSurface(
        normal=_parse_normal(table),
        area=table.number("area_m2", above=0.0),
        absorptivity=table.number("absortividad", low=0.0, high=1.0),
        emissivity=table.number("emisividad", above=0.0, high=1.0),
    )
    table.finish()
    return surface


def _parse_normal(table: "_Table") -> tuple[float, float, float]:
    x, y, z = table.numbers("normal", shapes=((3,),)).tolist()
    norm = math.hypot(x, y, z)
    if norm == 0.0:
        raise ScenarioError(f"{table.name}.normal no puede ser el vector nulo")
    return x / norm, y / norm, z / norm


def _parse_stations(tables: list["_Table"]) -> tuple[GroundStation, ...]:
    stations: list[GroundStation] = []
    for table in tables:
        name = table.text("nombre")
        if name in (station.name for station in stations):
            raise ScenarioError(f"{table.name}.nombre = {name!r} está repetido")
        stations.append(
            GroundStation.from_degrees(
                name,
                latitude=table.number("latitud_deg", low=-90.0, high=90.0),
                longitude=table.number("longitud_deg", low=-180.0, high=180.0),
                height=table.number("altura_m", low=-500.0, high=9000.0),
                min_elevation=table.number("elevacion_minima_deg", low=0.0, below=90.0),
            )
        )
        # Se admite sin [enlace], para poder apagarlo sin borrar datos.
        if "g_t_db_k" in table:
            table.number("g_t_db_k")
        table.finish()
    return tuple(stations)


def _parse_link(table: "_Table", stations: list["_Table"]) -> LinkConfiguration:
    if not stations:
        raise ScenarioError("[enlace] necesita al menos una estación: [[estaciones]]")
    transmitter = Transmitter(
        frequency=1e6 * table.number("frecuencia_mhz", above=0.0),
        power=table.number("potencia_w", above=0.0),
        antenna_gain=table.number("ganancia_antena_dbi"),
        line_loss=table.number("perdida_linea_db", low=0.0),
        bit_rate=table.number("tasa_bits_s", above=0.0),
    )
    link = Link(
        transmitter,
        other_losses=table.number("otras_perdidas_db", low=0.0),
        required_eb_n0=table.number("eb_n0_requerido_db"),
    )
    table.finish()
    return LinkConfiguration(
        link, tuple(station.number("g_t_db_k") for station in stations)
    )


def _parse_atmosphere(root: "_Table") -> ExponentialAtmosphere | Nrlmsise00:
    if "atmosfera" not in root:
        return ExponentialAtmosphere()
    table = root.table("atmosfera")
    models = ("exponencial", "nrlmsise00")
    atmosphere: ExponentialAtmosphere | Nrlmsise00
    if table.text("modelo", default=models[0], choices=models) == "nrlmsise00":
        # Los límites abarcan la actividad solar registrada desde 1957.
        flux = table.number("f107_sfu", low=50.0, high=400.0)
        atmosphere = Nrlmsise00(
            f107=flux,
            mean_f107=table.number(
                "f107_medio_sfu", low=50.0, high=400.0, default=flux
            ),
            ap=table.number("ap", low=0.0, high=400.0),
        )
    else:
        layer = Layer(
            base=table.number("altitud_base_km", low=0.0) * 1e3,
            density=table.number("densidad_base_kg_m3", above=0.0),
            scale=table.number("altura_escala_km", low=1.0) * 1e3,
        )
        atmosphere = ExponentialAtmosphere((layer,))
    table.finish()
    return atmosphere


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
        self.name = name
        self._data = data
        self._known: list[str] = []

    def __contains__(self, key: str) -> bool:
        return key in self._data

    def __iter__(self) -> Iterator[str]:
        return iter(self._data)

    def table(self, key: str, optional: bool = False) -> "_Table":
        value = self._get(key, {} if optional else None)
        if not isinstance(value, dict):
            path = self._path(key)
            raise ScenarioError(f"{path} debe ser una sección: [{path}]")
        return _Table(self._path(key), value)

    def tables(self, key: str, optional: bool = False) -> list["_Table"]:
        value = self._get(key, [] if optional else None)
        path = self._path(key)
        if not isinstance(value, list) or not all(isinstance(x, dict) for x in value):
            raise ScenarioError(f"{path} debe ser una lista de secciones: [[{path}]]")
        return [_Table(f"{path}[{k}]", item) for k, item in enumerate(value, start=1)]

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

    def integer(
        self,
        key: str,
        *,
        low: int,
        high: int | None = None,
        default: int | None = None,
    ) -> int:
        value = self._get(key, default)
        if isinstance(value, bool) or not isinstance(value, int):
            raise ScenarioError(f"{self._path(key)} debe ser un número entero")
        if value < low:
            raise ScenarioError(
                f"{self._path(key)} = {value} debe ser mayor o igual a {low}"
            )
        if high is not None and value > high:
            raise ScenarioError(
                f"{self._path(key)} = {value} debe ser menor o igual a {high}"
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
        return f"{self.name}.{key}" if self.name else key
