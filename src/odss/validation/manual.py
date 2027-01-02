"""Validación frente a cálculos manuales.

Cubre la sombra (VAL-ORB-03), la energía (VAL-EPS-01), la temperatura (VAL-THM-01) y el
enlace de radio (VAL-COM-01). Las fórmulas se escriben aquí, sin usar los modelos.
"""

import math
import platform
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from importlib.metadata import version

import numpy as np

from odss.core.bus import Bus
from odss.core.messages import Array, EnergyBalance, OperatingMode, ThermalState
from odss.core.scheduler import Subsystem
from odss.io.reports import (
    Chart,
    Criterion,
    Report,
    Series,
    Table,
    format_number,
    format_values,
)
from odss.models.link import decibels, free_space_loss
from odss.models.power import Battery, SolarPanel
from odss.models.srp import sunlit_fraction
from odss.models.thermal import (
    EarthRadiation,
    ThermalNetwork,
    ThermalNode,
    ThermalSurface,
)
from odss.subsystems.eps import PowerSystem
from odss.subsystems.solar import SolarEnvironment
from odss.subsystems.thermal import ThermalSystem
from odss.validation.circular import (
    IRRADIANCE,
    PERIOD,
    SIDE,
    SUN,
    T0,
    half_shadow,
    initial_state,
    orbit_normal,
    simulate,
)

LIMITS = {
    "VAL-ORB-03": ("Mayor diferencia en la duración de la sombra", 1.0, "s"),
    "VAL-EPS-01": ("Mayor diferencia en la energía de una órbita", 1.0, "%"),
    "VAL-THM-01": ("Mayor diferencia en la temperatura de equilibrio", 1.0, "K"),
    "VAL-COM-01": ("Mayor diferencia en la pérdida en espacio libre", 0.01, "dB"),
}
"""Descripción, límite y unidad del criterio de cada caso."""

_BETAS = (0.0, 15.0, 30.0, 45.0, 60.0, 70.0, 75.0)
_PANEL_AREA, _PANEL_EFFICIENCY = 0.02, 0.3
_PLATE_AREA, _PLATE_CAPACITY, _PLATE_HEAT = 0.05, 60.0, 3.0
_FRONT, _BACK = (0.7, 0.85), (0.3, 0.6)
"""Absortividad y emisividad de las dos caras de la placa."""


@dataclass(frozen=True, slots=True)
class ManualComparison:
    """Un resultado de ODSS y el mismo valor calculado a mano.

    Attributes
    ----------
    case
        Caso de validación.
    conditions
        Condiciones del cálculo.
    expected, measured
        Valor calculado a mano y valor de ODSS.
    unit
        Unidad de los dos.
    """

    case: str
    conditions: str
    expected: float
    measured: float
    unit: str

    @property
    def difference(self) -> float:
        """Diferencia, en la unidad del límite de su caso."""
        error = abs(self.measured - self.expected)
        return 100.0 * error / self.expected if LIMITS[self.case][2] == "%" else error


def compare_manual() -> list[ManualComparison]:
    """Repetir con ODSS los cálculos manuales de los cuatro casos."""
    return [*_shadow(), *_energy(), *_temperature(), *_link()]


def _shadow() -> Iterator[ManualComparison]:
    """Calcular el tiempo en sombra de una órbita, con el Sol fijo."""
    for beta in _BETAS:
        state = initial_state(orbit_normal(beta))
        dark = 1.0 - sunlit_fraction(state[:3], state[3:], SUN, PERIOD)
        # Sin sombra, la suma de los intervalos deja un residuo de 1e-11 s.
        measured = round(PERIOD * dark, 6)
        yield ManualComparison(
            "VAL-ORB-03", f"β = {beta:.0f}°", _shadow_time(beta), measured, "s"
        )


def _energy() -> Iterator[ManualComparison]:
    """Calcular la energía que genera un panel en una órbita."""
    for beta, incidence in ((0.0, 0.0), (40.0, 0.0), (80.0, 0.0), (80.0, 60.0)):
        x, y, z = _tilted(incidence)
        panel = SolarPanel((x, y, z), _PANEL_AREA, _PANEL_EFFICIENCY)
        system = PowerSystem([panel], Battery(100e3, 0.0, 1.0, 1.0), 0.0, [0.0])
        bus = _simulate([SolarEnvironment(), system], beta)
        power = _PANEL_EFFICIENCY * _PANEL_AREA * IRRADIANCE
        light = math.cos(math.radians(incidence)) * (PERIOD - _shadow_time(beta))
        yield ManualComparison(
            "VAL-EPS-01",
            f"β = {beta:.0f}°, incidencia de {incidence:.0f}°",
            power * light / 1e3,
            bus.latest(EnergyBalance).generated / 1e3,
            "kJ",
        )


def _temperature() -> Iterator[ManualComparison]:
    """Calcular la temperatura de equilibrio de una placa que no pasa por la sombra."""
    emission = 5.670374419e-8 * _PLATE_AREA * (_FRONT[1] + _BACK[1])
    for incidence, (absorptivity, _), initial in (
        (0.0, _FRONT, 150.0),
        (0.0, _FRONT, 400.0),
        (60.0, _FRONT, 150.0),
        (180.0, _BACK, 150.0),
    ):
        x, y, z = _tilted(incidence)
        front = ThermalSurface((x, y, z), _PLATE_AREA, *_FRONT)
        back = ThermalSurface((-x, -y, -z), _PLATE_AREA, *_BACK)
        plate = ThermalNode(_PLATE_CAPACITY, (front, back), _PLATE_HEAT)
        system = ThermalSystem(
            ThermalNetwork((plate,)), (initial,), EarthRadiation(0.0, 0.0)
        )
        bus = _simulate([SolarEnvironment(), system], 80.0)
        light = IRRADIANCE * abs(math.cos(math.radians(incidence)))
        heat = absorptivity * _PLATE_AREA * light + _PLATE_HEAT
        yield ManualComparison(
            "VAL-THM-01",
            f"Incidencia de {incidence:.0f}°, desde {initial:.0f} K",
            (heat / emission) ** 0.25,
            float(bus.latest(ThermalState).temperature[0]),
            "K",
        )


def _link() -> Iterator[ManualComparison]:
    """Calcular la pérdida en espacio libre."""
    for megahertz, kilometers in (
        (145.9, 500.0),
        (437.0, 500.0),
        (437.0, 2000.0),
        (2245.0, 2000.0),
        (8200.0, 2000.0),
    ):
        loss = float(free_space_loss(1e3 * kilometers, 1e6 * megahertz))
        yield ManualComparison(
            "VAL-COM-01",
            f"{format_values([megahertz], 'MHz')}, {kilometers:.0f} km",
            20.0 * math.log10(kilometers) + 20.0 * math.log10(megahertz) + 32.4478,
            decibels(loss),
            "dB",
        )


def _shadow_time(beta: float) -> float:
    return PERIOD * half_shadow(orbit_normal(beta)) / math.pi


def _tilted(incidence: float) -> Array:
    """Calcular un vector unitario a un ángulo dado del Sol [grados]."""
    angle = math.radians(incidence)
    vector: Array = math.cos(angle) * SUN + math.sin(angle) * SIDE
    return vector


def _simulate(subsystems: Sequence[Subsystem], beta: float) -> Bus:
    """Simular una órbita y devolver el bus, con los últimos mensajes."""
    buses: list[Bus] = []
    # Con 93 intervalos, cada uno dura un minuto.
    simulate(
        subsystems,
        orbit_normal(beta),
        93,
        lambda _, bus: buses.append(bus),
        events=[OperatingMode(T0, 0)],
    )
    return buses[-1]


def manual_report(comparisons: Sequence[ManualComparison]) -> Report:
    """Preparar el reporte con el resultado de `compare_manual`."""
    angles = np.linspace(0.0, 80.0, 161)
    shadow = [item.measured for item in comparisons if item.case == "VAL-ORB-03"]
    return Report(
        title="Cálculos manuales",
        summary=(
            "Compara ODSS con cuatro cálculos que se pueden repetir con una "
            "calculadora: la duración de la sombra, la energía de un panel, la "
            "temperatura de una placa y la pérdida de una señal de radio."
        ),
        criteria=[
            Criterion(
                case,
                description,
                max(item.difference for item in comparisons if item.case == case),
                limit,
                unit,
            )
            for case, (description, limit, unit) in LIMITS.items()
        ],
        metrics=Table(
            ("Caso", "Condiciones", "Cálculo manual", "ODSS", "Diferencia"),
            [_row(item) for item in comparisons],
        ),
        charts=[
            Chart(
                name="manuales_sombra",
                title="Duración de la sombra en una órbita de 400 km",
                x_label="Ángulo β entre el plano de la órbita y el Sol [°]",
                y_label="Sombra por órbita [min]",
                series=[
                    Series(
                        "Cálculo manual",
                        angles,
                        np.array([_shadow_time(beta) for beta in angles]) / 60.0,
                    ),
                    Series(
                        "ODSS", np.array(_BETAS), np.array(shadow) / 60.0, points=True
                    ),
                ],
            )
        ],
        model=[
            r"Sombra: $\frac{P}{\pi} \arccos \frac{\sqrt{1 - (R/a)^2}}{\cos \beta}$. "
            "$P$ es el periodo, $R$ el radio de la Tierra y $a$ el de la órbita. Si la "
            "fracción es mayor que 1, no hay sombra.",
            r"Energía: $\eta A G \cos \theta \, t$. $\eta$ es la eficiencia del panel, "
            r"$A$ su área, $G$ la irradiancia, $\theta$ el ángulo de incidencia y $t$ "
            "el tiempo al Sol, que sale de la fórmula anterior.",
            r"Temperatura: $\left( \frac{\alpha A G \cos \theta + Q}{\sigma A "
            r"(\varepsilon_1 + \varepsilon_2)} \right)^{1/4}$. El calor que absorbe la "
            "cara iluminada, más el interno $Q$, es igual al que radian las dos caras.",
            r"Pérdida en espacio libre: $20 \log_{10} d + 20 \log_{10} f + 32{,}4478$, "
            "con la distancia $d$ en km y la frecuencia $f$ en MHz.",
        ],
        assumptions=[
            "La órbita es circular y no tiene perturbaciones. El satélite no gira.",
            "El cálculo manual supone que el Sol no se mueve. En ODSS se mueve 0,06° "
            "por órbita, salvo en el caso de la sombra, donde también está fijo.",
            "La placa está siempre al Sol, con β = 80°, y no recibe calor de la "
            "Tierra.",
            "Un cálculo manual comprueba que la ecuación está bien programada, no que "
            "el modelo represente a un satélite real.",
        ],
        configuration={
            "Altitud": "400 km",
            "Irradiancia": "1361 / 0,9909² W/m², la del 1 de marzo de 2025",
            "Panel": f"{format_values([_PANEL_AREA], 'm²')}, eficiencia de "
            f"{format_values([100.0 * _PANEL_EFFICIENCY], '%')}",
            "Placa": f"{format_values([_PLATE_AREA], 'm²')} por cara, "
            f"{format_values([_PLATE_CAPACITY], 'J/K')} y calor interno de "
            f"{format_values([_PLATE_HEAT], 'W')}",
            "Absortividad y emisividad de la cara 1": format_values(_FRONT),
            "Absortividad y emisividad de la cara 2": format_values(_BACK),
            "ODSS": version("odss"),
            "Python": platform.python_version(),
            "NumPy": version("numpy"),
            "SciPy": version("scipy"),
        },
    )


def _row(item: ManualComparison) -> list[str]:
    return [
        item.case,
        item.conditions,
        format_values([item.expected], item.unit),
        format_values([item.measured], item.unit),
        f"{format_number(item.difference)} {LIMITS[item.case][2]}",
    ]
