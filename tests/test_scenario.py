"""Pruebas de la lectura de escenarios."""

import dataclasses
import math
import re
import tomllib
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pytest

import odss.core.eop
from odss.config import ScenarioError, load_scenario
from odss.config.scenario import BdotControl
from odss.core.bus import Bus
from odss.core.constants import R_EARTH
from odss.core.elements import state_to_elements
from odss.core.integrators import DOP853, RK4
from odss.core.messages import (
    AttitudeState,
    LinkBudget,
    MagneticField,
    OrbitState,
    PowerState,
    ThermalState,
)
from odss.core.time import tt_from_utc
from odss.models.atmosphere import ExponentialAtmosphere, Layer
from odss.models.drag import Drag
from odss.models.geopotential import Geopotential
from odss.models.link import Link, Transmitter
from odss.models.nrlmsise import Nrlmsise00
from odss.models.orbit import OrbitDynamics
from odss.models.power import Battery
from odss.models.srp import SolarPressure
from odss.models.thermal import Conductance, EarthRadiation, ThermalNode, ThermalSurface

EXAMPLES = sorted((Path(__file__).parents[1] / "escenarios").glob("*.toml"))
MINIMAL = """\
version = 1
[simulacion]
inicio = 2025-03-01T00:00:00Z
duracion_s = 600
intervalo_s = 60
salida_s = 120
[orbita]
altitud_km = 500
inclinacion_deg = 97.4
"""
DRAG = """\
[fuerzas]
arrastre = true
[satelite]
area_arrastre_m2 = 0.03
masa_kg = 4
"""
SATELLITE = """\
masa_kg = 4
area_arrastre_m2 = 0.03
area_solar_m2 = 0.05
"""


def write(folder: Path, text: str) -> Path:
    path = folder / "prueba.toml"
    path.write_text(text, encoding="utf-8")
    return path


def test_minimal_file_uses_the_documented_defaults(tmp_path: Path) -> None:
    scenario = load_scenario(write(tmp_path, MINIMAL))
    assert scenario.start == datetime(2025, 3, 1, tzinfo=UTC)
    assert (scenario.duration, scenario.step, scenario.output_step) == (600, 60, 120)
    assert scenario.seed == 0
    assert scenario.dynamics == OrbitDynamics(j2=True)
    assert scenario.elements.a == R_EARTH + 500e3
    assert scenario.elements.i == math.radians(97.4)
    assert scenario.elements.e == scenario.elements.raan == 0.0
    assert scenario.integrator == DOP853(1e-10, (1e-8,) * 3 + (1e-12,) * 3, 60.0)
    assert scenario.source == MINIMAL


def test_example_shows_the_real_defaults(tmp_path: Path) -> None:
    """El ejemplo documenta los valores por defecto: no deben desactualizarse."""
    path = next(path for path in EXAMPLES if path.stem == "heliosincrona_500km")
    example = load_scenario(path)
    minimal = load_scenario(write(tmp_path, MINIMAL))
    same = dataclasses.replace(
        minimal,
        duration=86400.0,
        output_step=600.0,
        elements=dataclasses.replace(minimal.elements, raan=math.radians(120.0)),
        dynamics=OrbitDynamics(
            drag=Drag(4.0, 0.039, 2.2),
            solar_pressure=SolarPressure(4.0, 0.039, 1.5),
            sun_gravity=True,
            moon_gravity=True,
        ),
        source=example.source,
    )
    assert example == same


@pytest.mark.parametrize("path", EXAMPLES, ids=lambda path: path.stem)
def test_examples_are_valid(path: Path) -> None:
    load_scenario(path)


def test_reference_missions_change_only_the_orbit() -> None:
    """Las órbitas de D-14, con el mismo satélite en las tres."""
    tables = [
        tomllib.loads(path.read_text("utf-8"))
        for path in EXAMPLES
        if path.stem.startswith("mision_")
    ]
    orbits = [table.pop("orbita") for table in tables]
    assert [(o["altitud_km"], o["inclinacion_deg"]) for o in orbits] == [
        (400, 51.6),
        (500, 97.4),
        (600, 10.0),
    ]
    assert tables[0] == tables[1] == tables[2]


def test_scenario_runs_from_the_configured_orbit(tmp_path: Path) -> None:
    text = MINIMAL + "raan_deg = 30\nexcentricidad = 0.01\nanomalia_verdadera_deg = 45"
    states: list[OrbitState] = []
    scenario = load_scenario(write(tmp_path, text))

    def record(t: float, bus: Bus) -> None:
        states.append(bus.latest(OrbitState))

    scenario.simulation().run(record)
    t0 = tt_from_utc(datetime(2025, 3, 1, tzinfo=UTC))
    np.testing.assert_allclose(
        [state.t - t0 for state in states], np.arange(0, 601, 120), atol=1e-6
    )
    first = state_to_elements(states[0].r_eci, states[0].v_eci)
    for name in ("a", "e", "i", "raan", "nu"):
        expected = getattr(scenario.elements, name)
        assert getattr(first, name) == pytest.approx(expected, rel=1e-9)


def test_rk4_forces_and_seed(tmp_path: Path) -> None:
    text = MINIMAL.replace("salida_s", "semilla = 7\nsalida_s")
    text += '[fuerzas]\nj2 = false\n[integrador]\ntipo = "rk4"\npaso_s = 10\n'
    scenario = load_scenario(write(tmp_path, text))
    assert (scenario.seed, scenario.dynamics.j2) == (7, False)
    assert scenario.integrator == RK4(10.0)


def test_drag_with_a_custom_atmosphere(tmp_path: Path) -> None:
    text = (
        MINIMAL
        + DRAG
        + (
            "[atmosfera]\naltitud_base_km = 500\n"
            "densidad_base_kg_m3 = 2e-12\naltura_escala_km = 70\n"
        )
    )
    scenario = load_scenario(write(tmp_path, text))
    atmosphere = ExponentialAtmosphere((Layer(500e3, 2e-12, 70e3),))
    assert scenario.dynamics.drag == Drag(4.0, 0.03, 2.2, atmosphere)


def test_drag_with_solar_activity(tmp_path: Path) -> None:
    def atmosphere(text: str) -> ExponentialAtmosphere | Nrlmsise00:
        text = MINIMAL + DRAG + '[atmosfera]\nmodelo = "nrlmsise00"\n' + text
        drag = load_scenario(write(tmp_path, text)).dynamics.drag
        assert drag is not None
        return drag.atmosphere

    text = "f107_sfu = 157.2\nap = 17\n"
    assert atmosphere(text) == Nrlmsise00(157.2, 157.2, 17.0)
    text += "f107_medio_sfu = 174.2\n"
    assert atmosphere(text) == Nrlmsise00(157.2, 174.2, 17.0)
    with pytest.raises(ScenarioError, match="altitud_base_km"):
        atmosphere(text + "altitud_base_km = 500\n")
    with pytest.raises(ScenarioError, match="ap"):
        atmosphere("f107_sfu = 150\n")


def test_heaviest_satellite_is_less_affected_by_drag(tmp_path: Path) -> None:
    """REQ-SYS-001: con 6 kg, el máximo de un 3U, el arrastre pesa 4/6 que con 4 kg."""

    def final_position(text: str) -> np.ndarray:
        positions = []
        scenario = load_scenario(write(tmp_path, text))
        scenario.simulation().run(
            lambda t, bus: positions.append(bus.latest(OrbitState).r_eci)
        )
        return positions[-1]

    free = final_position(MINIMAL)
    light = final_position(MINIMAL + DRAG) - free
    heavy = final_position(MINIMAL + DRAG.replace("masa_kg = 4", "masa_kg = 6")) - free
    assert np.linalg.norm(light) > 0.01
    np.testing.assert_allclose(heavy, light * 4 / 6, atol=1e-4)


def test_gravity_degree(tmp_path: Path) -> None:
    def dynamics(degree: int) -> OrbitDynamics:
        text = f"{MINIMAL}[fuerzas]\ngrado_gravedad = {degree}"
        return load_scenario(write(tmp_path, text)).dynamics

    assert dynamics(2) == OrbitDynamics()
    assert dynamics(8) == OrbitDynamics(geopotential=Geopotential(8))


def test_each_force_is_selected_separately(tmp_path: Path) -> None:
    def dynamics(forces: str) -> OrbitDynamics:
        text = f"{MINIMAL}[fuerzas]\nj2 = false\n{forces}\n[satelite]\n{SATELLITE}"
        return load_scenario(write(tmp_path, text)).dynamics

    none = OrbitDynamics(j2=False)
    assert dynamics("grado_gravedad = 2") == none
    assert dynamics("") == none
    assert dynamics("arrastre = true") == dataclasses.replace(
        none, drag=Drag(4.0, 0.03, 2.2)
    )
    assert dynamics("presion_solar = true") == dataclasses.replace(
        none, solar_pressure=SolarPressure(4.0, 0.05, 1.5)
    )
    assert dynamics("gravedad_sol = true") == dataclasses.replace(
        none, sun_gravity=True
    )
    assert dynamics("gravedad_luna = true") == dataclasses.replace(
        none, moon_gravity=True
    )


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        ("masa_kg = 4", "", "Falta satelite.masa_kg"),
        ("masa_kg = 4", "masa_kg = 0", "masa_kg = 0 debe ser mayor que 0"),
        ("area_arrastre_m2 = 0.03", "area_m2 = 1", "Falta satelite.area_arrastre_m2"),
        ("[satelite]", "[satelites]", "Falta satelite"),
        ("arrastre = true", "presion_solar = true", "Falta satelite.area_solar_m2"),
        ("masa_kg = 4", "masa_kg = 4\ncoeficiente_radiacion = 3", "igual a 2"),
        ("arrastre = true", "arrastre = false\nx = 1", "fuerzas.x no es un campo"),
        ("masa_kg = 4", "masa_kg = 4\n[atmosfera]", "Falta atmosfera.altitud_base_km"),
    ],
)
def test_invalid_drag_is_explained(
    tmp_path: Path, old: str, new: str, error: str
) -> None:
    assert old in DRAG
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL + DRAG.replace(old, new)))


ATTITUDE = """\
[satelite]
inercia_kg_m2 = [0.041, 0.042, 0.0067]
[actitud]
velocidad_angular_deg_s = [4, 0, 180]
cuaternion = [0, 0, 0.7071, 0.7071]
"""


def test_attitude_is_converted_and_simulated(tmp_path: Path) -> None:
    scenario = load_scenario(write(tmp_path, MINIMAL + ATTITUDE))
    assert scenario.attitude is not None
    assert scenario.attitude.body.inertia[1] == (0.0, 0.042, 0.0)
    assert scenario.attitude.omega == pytest.approx((math.radians(4), 0, math.pi))
    half = math.sqrt(0.5)
    assert scenario.attitude.q == pytest.approx((0, 0, half, half), abs=1e-15)
    states: list[AttitudeState] = []
    fields: list[MagneticField] = []

    def record(t: float, bus: Bus) -> None:
        states.append(bus.latest(AttitudeState))
        fields.append(bus.latest(MagneticField))

    scenario.simulation().run(record)
    np.testing.assert_allclose(states[0].omega, scenario.attitude.omega)
    assert len(states) == 6
    for field in fields:
        assert 15e-6 < np.linalg.norm(field.b_body) < 60e-6


def test_full_inertia_matrix(tmp_path: Path) -> None:
    rows = "[[0.04, 0.001, 0], [0.001, 0.04, 0], [0, 0, 0.01]]"
    text = MINIMAL + ATTITUDE.replace("[0.041, 0.042, 0.0067]", rows)
    attitude = load_scenario(write(tmp_path, text)).attitude
    assert attitude is not None
    assert attitude.body.inertia[0] == (0.04, 0.001, 0.0)


def test_without_attitude_only_the_orbit_is_simulated(tmp_path: Path) -> None:
    text = MINIMAL + ATTITUDE[: ATTITUDE.index("[actitud]")]
    scenario = load_scenario(write(tmp_path, text))
    assert scenario.attitude is None
    assert scenario.simulation().dynamics is scenario.dynamics


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        ("inercia_kg_m2", "# inercia_kg_m2", "Falta satelite.inercia_kg_m2"),
        ("[0.041, 0.042, 0.0067]", "[1, 1]", "lista de 3 o de 3x3 números"),
        ("[0.041, 0.042, 0.0067]", "[[1, 0], [1]]", "lista de 3 o de 3x3 números"),
        ("[0.041, 0.042, 0.0067]", '["1", "1", "1"]', "lista de 3 o de 3x3"),
        ("[0.041, 0.042, 0.0067]", "[true, true, true]", "lista de 3 o de 3x3"),
        ("[0.041, 0.042, 0.0067]", "[1, 1, 3]", "inercia_kg_m2: Inercia imposible"),
        ("[4, 0, 180]", "[4, 0, nan]", "deg_s debe tener valores finitos"),
        ("velocidad_angular_deg_s", "giro", "Falta actitud.velocidad_angular_deg_s"),
        ("0.7071]", "0.5]", "debe tener norma 1, no 0.866"),
    ],
)
def test_invalid_attitude_is_explained(
    tmp_path: Path, old: str, new: str, error: str
) -> None:
    assert old in ATTITUDE
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL + ATTITUDE.replace(old, new)))


CONTROL = """\
[control]
tipo = "bdot"
ganancia_a_m2_s_t = 5e4
momento_max_a_m2 = 0.2
"""


def test_control_is_read(tmp_path: Path) -> None:
    slow = ATTITUDE.replace("[4, 0, 180]", "[0.3, 0, 0.4]")
    scenario = load_scenario(write(tmp_path, MINIMAL + slow + CONTROL))
    assert scenario.control == BdotControl(gain=5e4, max_moment=0.2)
    names = [subsystem.name for subsystem in scenario.simulation().subsystems]
    assert "control B-dot" in names
    assert "actuador magnético" in names


@pytest.mark.parametrize(
    ("text", "error"),
    [
        (CONTROL, "necesita también la sección .actitud."),
        (ATTITUDE + CONTROL, "10803 grados por intervalo. Usa 0.25 s o menos"),
        (ATTITUDE + CONTROL.replace("bdot", "pid"), "control.tipo"),
        (ATTITUDE + CONTROL.replace("5e4", "0"), "control.ganancia_a_m2_s_t"),
        (ATTITUDE + CONTROL.replace("0.2", "-1"), "control.momento_max_a_m2"),
    ],
)
def test_invalid_control_is_explained(tmp_path: Path, text: str, error: str) -> None:
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL + text))


SLOW = ATTITUDE.replace("[4, 0, 180]", "[0.3, 0, 0.4]")
POWER = """\
[energia]
capacidad_wh = 40
carga_inicial = 0.5
carga_minima = 0.2
eficiencia_carga = 0.9
eficiencia_descarga = 0.8
modo_inicial = "normal"
[energia.modos_w]
seguro = 1
normal = 3
[[energia.cambios]]
tiempo_s = 120
modo = "seguro"
[[energia.paneles]]
normal = [0, 3, 4]
area_m2 = 0.02
eficiencia = 0.3
"""


def test_power_is_read_and_simulated(tmp_path: Path) -> None:
    scenario = load_scenario(write(tmp_path, MINIMAL + SLOW + POWER))
    power = scenario.power
    assert power is not None
    assert power.battery == Battery(144e3, 28.8e3, 0.9, 0.8)
    assert power.initial_energy == 72e3
    assert power.modes == (("seguro", 1.0), ("normal", 3.0))
    assert power.schedule == ((0.0, 1), (120.0, 0))
    assert power.panels[0].normal == pytest.approx((0.0, 0.6, 0.8))
    loads: list[float] = []

    def record(_: float, bus: Bus) -> None:
        loads.append(bus.latest(PowerState).p_load)

    scenario.simulation().run(record)
    assert loads == [3.0] + [1.0] * 5


def test_mode_changes_are_optional(tmp_path: Path) -> None:
    start, end = POWER.index("[[energia.cambios]]"), POWER.index("[[energia.paneles]]")
    text = MINIMAL + SLOW + POWER[:start] + POWER[end:]
    power = load_scenario(write(tmp_path, text)).power
    assert power is not None
    assert power.schedule == ((0.0, 1),)


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        ("carga_inicial = 0.5", "carga_inicial = 0.1", "mayor o igual a 0.2"),
        ("carga_minima = 0.2", "carga_minima = 1", "energia.carga_minima"),
        ("capacidad_wh = 40", "capacidad_wh = 0", "energia.capacidad_wh"),
        ("eficiencia_carga = 0.9", "", "Falta energia.eficiencia_carga"),
        ('modo_inicial = "normal"', 'modo_inicial = "otro"', "seguro, normal"),
        ("seguro = 1", "seguro = -1", "energia.modos_w.seguro"),
        ('modo = "seguro"', 'modo = "otro"', r"energia.cambios\[1\].modo"),
        ("tiempo_s = 120", "tiempo_s = 90", "múltiplo de simulacion.intervalo_s"),
        ("tiempo_s = 120", "tiempo_s = 0", "debe ser mayor que 0"),
        ("tiempo_s = 120", "tiempo_s = 660", "debe ser menor o igual a 600"),
        ("tiempo_s = 120", "tiempo = 120", "Falta energia.cambios"),
        ("[0, 3, 4]", "[0, 0, 0]", r"paneles\[1\].normal no puede ser el vector nulo"),
        ("area_m2 = 0.02", "area = 0.02", r"Falta energia.paneles\[1\].area_m2"),
        ("[[energia.paneles]]", "[energia.paneles]", r"\[\[energia.paneles\]\]"),
        ("[energia.modos_w]", "[energia.modos]", "Falta energia.modos_w"),
    ],
)
def test_invalid_power_is_explained(
    tmp_path: Path, old: str, new: str, error: str
) -> None:
    assert old in POWER
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL + SLOW + POWER.replace(old, new)))


def test_power_needs_a_slow_enough_attitude(tmp_path: Path) -> None:
    with pytest.raises(ScenarioError, match="necesita también la sección .actitud."):
        load_scenario(write(tmp_path, MINIMAL + POWER))
    with pytest.raises(ScenarioError, match="demasiado largo para la energía"):
        load_scenario(write(tmp_path, MINIMAL + ATTITUDE + POWER))


THERMAL = """\
[termico]
[[termico.nodos]]
nombre = "caja"
capacidad_termica_j_k = 3000
temperatura_inicial_c = 10
[[termico.nodos.superficies]]
normal = [0, 0, -2]
area_m2 = 0.03
absortividad = 0.6
emisividad = 0.8
[[termico.nodos]]
nombre = "bateria"
capacidad_termica_j_k = 200
temperatura_inicial_c = 20
temperatura_minima_c = 0
calor_interno_w = 2
[[termico.conductancias]]
nodo_a = "bateria"
nodo_b = "caja"
conductancia_w_k = 0.4
"""


def test_thermal_model_is_read_and_simulated(tmp_path: Path) -> None:
    """Funciona con energía o sin ella, y no cambia por incluirla."""
    temperatures = []
    for text in (THERMAL, THERMAL + POWER):
        scenario = load_scenario(write(tmp_path, MINIMAL + SLOW + text))
        thermal = scenario.thermal
        assert thermal is not None
        surface = ThermalSurface((0.0, 0.0, -1.0), 0.03, 0.6, 0.8)
        assert thermal.names == ("caja", "bateria")
        assert thermal.network.nodes == (
            ThermalNode(3000.0, (surface,), 0.0),
            ThermalNode(200.0, (), 2.0),
        )
        assert thermal.network.conductances == (Conductance(1, 0, 0.4),)
        assert thermal.initial_temperature == pytest.approx((283.15, 293.15))
        assert thermal.earth == EarthRadiation(0.29, 239.7)
        assert thermal.limits == ((-math.inf, math.inf), (273.15, math.inf))
        states: list[ThermalState] = []

        def record(_: float, bus: Bus, states: list[ThermalState] = states) -> None:
            states.append(bus.latest(ThermalState))

        scenario.simulation().run(record)
        temperatures.append([state.temperature.tolist() for state in states])
    assert temperatures[0] == temperatures[1]
    assert temperatures[0][0] == pytest.approx([283.15, 293.15])


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        ("j_k = 3000", "j_k = 0.5", r"nodos\[1\].capacidad_termica_j_k"),
        ("inicial_c = 20", "inicial_c = -300", r"nodos\[2\].temperatura_inicial_c"),
        ("minima_c = 0", "minima_c = -274", r"nodos\[2\].temperatura_minima_c"),
        (
            "minima_c = 0",
            "minima_c = 0\ntemperatura_maxima_c = 0",
            r"nodos\[2\].temperatura_maxima_c = 0 debe ser mayor que 0",
        ),
        ("interno_w = 2", "interno_w = -2", r"nodos\[2\].calor_interno_w"),
        ("[termico]", "[termico]\nalbedo = 1.2", "termico.albedo"),
        ("[termico]", "[termico]\ninfrarrojo_tierra_w_m2 = -1", "infrarrojo_tierra"),
        ("[0, 0, -2]", "[0, 0, 0]", r"nodos\[1\].superficies\[1\].normal"),
        ("absortividad = 0.6", "absortividad = 1.6", r"superficies\[1\].absortividad"),
        ("emisividad = 0.8", "", r"Falta termico.nodos\[1\].superficies\[1\].emis"),
        ('nombre = "bateria"', 'nombre = "caja"', "'caja' está repetido"),
        ('nodo_b = "caja"', 'nodo_b = "otro"', r"conductancias\[1\].nodo_b"),
        ('nodo_b = "caja"', 'nodo_b = "bateria"', "debe unir dos nodos distintos"),
        ("w_k = 0.4", "w_k = 0", r"conductancias\[1\].conductancia_w_k"),
    ],
)
def test_invalid_thermal_model_is_explained(
    tmp_path: Path, old: str, new: str, error: str
) -> None:
    assert old in THERMAL
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL + SLOW + THERMAL.replace(old, new)))


def test_every_thermal_node_must_lose_heat(tmp_path: Path) -> None:
    text = MINIMAL + SLOW + THERMAL[: THERMAL.index("[[termico.conductancias]]")]
    with pytest.raises(ScenarioError, match="nodo térmico 2 no puede perder calor"):
        load_scenario(write(tmp_path, text))
    with pytest.raises(ScenarioError, match="al menos un nodo"):
        load_scenario(write(tmp_path, MINIMAL + SLOW + "[termico]\nnodos = []\n"))


def test_thermal_model_needs_attitude(tmp_path: Path) -> None:
    with pytest.raises(ScenarioError, match="termico. necesita también la sección"):
        load_scenario(write(tmp_path, MINIMAL + THERMAL))


def test_custom_eop_file_is_relative_to_the_scenario(tmp_path: Path) -> None:
    source = Path(odss.core.eop.__file__).parent / "data" / "eopc04_2024_2025.txt"
    lines = [
        line
        for line in source.read_text(encoding="utf-8").splitlines()
        if line.startswith(("#", "2025   2", "2025   3"))
    ]
    (tmp_path / "eop.txt").write_text("\n".join(lines), encoding="utf-8")
    text = MINIMAL.replace("salida_s", 'archivo_eop = "eop.txt"\nsalida_s')
    load_scenario(write(tmp_path, text))
    with pytest.raises(ScenarioError, match="fuera de los datos EOP"):
        load_scenario(write(tmp_path, text.replace("2025-03-01", "2025-06-01")))


def test_earth_orientation_is_required_even_without_j2(tmp_path: Path) -> None:
    """La salida en ECEF la necesita: debe fallar antes de simular."""
    text = MINIMAL.replace("2025-03-01", "2027-03-01") + "[fuerzas]\nj2 = false"
    with pytest.raises(ScenarioError, match="fuera de los datos EOP"):
        load_scenario(write(tmp_path, text))


def test_files_with_a_byte_order_mark_are_accepted(tmp_path: Path) -> None:
    path = tmp_path / "bloc.toml"
    path.write_text(MINIMAL, encoding="utf-8-sig")
    assert load_scenario(path).source == MINIMAL


@pytest.mark.parametrize(
    "line", [line for line in MINIMAL.splitlines() if " = " in line]
)
def test_every_required_field_is_reported_when_missing(
    tmp_path: Path, line: str
) -> None:
    key = line.split(" = ")[0]
    with pytest.raises(ScenarioError, match=rf"prueba.toml: Falta (\w+\.)?{key}"):
        load_scenario(write(tmp_path, MINIMAL.replace(line, "")))


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        ("version = 1", "version = 2", "solo lee la 1"),
        ("version = 1", "version = true", "version debe ser un número entero"),
        ("version = 1", "version 1", "no es un archivo TOML"),
        ("version = 1", "version = 1\nfuerzas = 1", "fuerzas debe ser una sección"),
        ("2025-03-01T00:00:00Z", "2025-03-01T00:00:00", "fecha con hora y zona"),
        ("2025-03-01T00:00:00Z", "2025-03-01", "fecha con hora y zona"),
        ("2025-03-01T00:00:00Z", '"2025-03-01T00:00:00Z"', "sin comillas"),
        ("2025-03-01T00:00:00Z", "2027-03-01T00:00:00Z", "fuera de los datos EOP"),
        ("duracion_s = 600", "duracion_s = 0", "duracion_s = 0 debe ser mayor que 0"),
        ("duracion_s = 600", "duracion_s = nan", "duracion_s debe ser finito"),
        ("duracion_s = 600", 'duracion_s = "600"', "duracion_s debe ser un número"),
        ("duracion_s = 600", "duracion_s = true", "duracion_s debe ser un número"),
        ("duracion_s = 600", "duracion_s = 630", "múltiplo del intervalo"),
        ("duracion_s = 600", "duracion_s = 660", "múltiplo del intervalo de salida"),
        ("salida_s = 120", "salida_s = 90", "salida_s debe ser múltiplo"),
        ("salida_s = 120", "salida_s = 1e-9", "salida_s debe ser múltiplo"),
        ("salida_s = 120", "salida_s = 120\nsemilla = -1", "mayor o igual a 0"),
        ("salida_s = 120", "salida_s = 120\nsemilla = 1.5", "número entero"),
        ("salida_s = 120", 'salida_s = 120\narchivo_eop = "x"', "no se puede leer"),
        ("altitud_km = 500", "altitud_km = 50", "perigeo queda a 50.0 km"),
        ("altitud_km = 500", "altitud_km = 500000", "entre 100 y 2000 km"),
        ("altitud_km = 500", "altitud_km = 500\nexcentricidad = 0.1", "perigeo"),
        ("altitud_km = 500", "altitud_km = 500\nexcentricidad = 1", "menor que 1"),
        ("altitud_km = 500", "altitud = 500", "Falta orbita.altitud_km"),
        ("= 97.4", "= 181", "inclinacion_deg = 181 debe ser menor o igual a 180"),
        ("= 97.4", "= 97.4\nran_deg = 3", "ran_deg no es .*quisiste decir raan_deg"),
        ("= 97.4", "= 97.4\n[integrado]", "quisiste decir integrador"),
        ("= 97.4", "= 97.4\n[propulsion]", "propulsion no es un campo conocido$"),
        ("= 97.4", "= 97.4\n[fuerzas]\nj2 = 1", "j2 debe ser true o false"),
        (
            "= 97.4",
            "= 97.4\n[fuerzas]\ngrado_gravedad = 21",
            "grado_gravedad = 21 debe ser menor o igual a 20",
        ),
        (
            "= 97.4",
            "= 97.4\n[fuerzas]\nj2 = false\ngrado_gravedad = 3",
            "necesita j2 = true",
        ),
        ("= 97.4", '= 97.4\n[integrador]\ntipo = "euler"', "uno de: dop853, rk4"),
        ("= 97.4", "= 97.4\n[integrador]\ntipo = 4", "texto entre comillas"),
        ("= 97.4", '= 97.4\n[integrador]\ntipo = "rk4"', "Falta integrador.paso_s"),
        ("= 97.4", "= 97.4\n[integrador]\npaso_s = 1", "paso_s no es un campo"),
        ("= 97.4", "= 97.4\n[integrador]\nrtol = 1e-20", "rtol = 1e-20 debe ser"),
    ],
)
def test_invalid_files_are_explained(
    tmp_path: Path, old: str, new: str, error: str
) -> None:
    assert old in MINIMAL
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL.replace(old, new)))


def test_errors_name_the_file(tmp_path: Path) -> None:
    with pytest.raises(ScenarioError, match=re.escape("prueba.toml: Falta version")):
        load_scenario(write(tmp_path, ""))


STATION = """\
[[estaciones]]
nombre = "CU"
latitud_deg = 19.33
longitud_deg = -99.18
altura_m = 2280
elevacion_minima_deg = 10
"""


def test_ground_stations_are_read(tmp_path: Path) -> None:
    other = STATION.replace("CU", "Otra").replace("19.33", "-90")
    scenario = load_scenario(write(tmp_path, MINIMAL + STATION + other))
    first, second = scenario.stations
    assert (first.name, second.name) == ("CU", "Otra")
    assert first.latitude == pytest.approx(math.radians(19.33))
    assert first.longitude == pytest.approx(math.radians(-99.18))
    assert first.height == 2280.0
    assert first.min_elevation == pytest.approx(math.radians(10))
    assert load_scenario(write(tmp_path, MINIMAL)).stations == ()


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        ("19.33", "91", r"estaciones\[1\].latitud_deg"),
        ("-99.18", "-181", r"estaciones\[1\].longitud_deg"),
        ("2280", "22800", r"estaciones\[1\].altura_m"),
        ("minima_deg = 10", "minima_deg = 90", r"estaciones\[1\].elevacion_minima_deg"),
        ("minima_deg = 10", "minima_deg = 10\nantena = 1", "antena"),
        ("altura_m = 2280", "", r"Falta estaciones\[1\].altura_m"),
    ],
)
def test_invalid_stations_are_explained(
    tmp_path: Path, old: str, new: str, error: str
) -> None:
    assert old in STATION
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL + STATION.replace(old, new)))


def test_stations_need_unique_names_and_frequent_outputs(tmp_path: Path) -> None:
    with pytest.raises(ScenarioError, match="'CU' está repetido"):
        load_scenario(write(tmp_path, MINIMAL + STATION + STATION))
    text = re.sub(r"salida_s = .*", "salida_s = 600", MINIMAL) + STATION
    with pytest.raises(ScenarioError, match="salida_s = 600 debe ser menor"):
        load_scenario(write(tmp_path, text))


LINK = """\
g_t_db_k = -12
[enlace]
frecuencia_mhz = 437
potencia_w = 2
ganancia_antena_dbi = 1.5
perdida_linea_db = 0.5
tasa_bits_s = 9600
otras_perdidas_db = 5
eb_n0_requerido_db = 12
"""


def test_link_is_read_and_simulated(tmp_path: Path) -> None:
    other = STATION.replace("CU", "Otra") + LINK.replace("-12", "3")
    scenario = load_scenario(
        write(tmp_path, MINIMAL + STATION + "g_t_db_k = -12\n" + other)
    )
    assert scenario.link is not None
    assert scenario.link.g_t == (-12.0, 3.0)
    assert scenario.link.link == Link(Transmitter(437e6, 2.0, 1.5, 0.5, 9600), 5, 12)
    found: list[LinkBudget] = []

    def record(_: float, bus: Bus) -> None:
        found.append(bus.latest(LinkBudget))

    scenario.simulation().run(record)
    # Las dos estaciones están en el mismo lugar: solo cambia G/T.
    for item in found:
        assert item.c_n0[1] - item.c_n0[0] == pytest.approx(15.0)
        assert item.eb_n0.shape == (2,)


@pytest.mark.parametrize(
    ("old", "new", "error"),
    [
        ("mhz = 437", "mhz = 0", "enlace.frecuencia_mhz"),
        ("potencia_w = 2", "potencia_w = -1", "enlace.potencia_w"),
        ("linea_db = 0.5", "linea_db = -0.5", "enlace.perdida_linea_db"),
        ("bits_s = 9600", "bits_s = 0", "enlace.tasa_bits_s"),
        ("otras_perdidas_db = 5", "otras_perdidas_db = -5", "enlace.otras_perdidas_db"),
        ("eb_n0_requerido_db = 12", "", "Falta enlace.eb_n0_requerido_db"),
        ("g_t_db_k = -12", "", r"Falta estaciones\[1\].g_t_db_k"),
    ],
)
def test_invalid_link_is_explained(
    tmp_path: Path, old: str, new: str, error: str
) -> None:
    assert old in LINK
    with pytest.raises(ScenarioError, match=error):
        load_scenario(write(tmp_path, MINIMAL + STATION + LINK.replace(old, new)))


def test_link_needs_a_station_but_not_the_reverse(tmp_path: Path) -> None:
    link = LINK[LINK.index("[enlace]") :]
    with pytest.raises(ScenarioError, match="al menos una estación"):
        load_scenario(write(tmp_path, MINIMAL + link))
    text = MINIMAL + STATION + "g_t_db_k = -12\n"
    assert load_scenario(write(tmp_path, text)).link is None
