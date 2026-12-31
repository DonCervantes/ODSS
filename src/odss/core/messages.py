"""Mensajes que los componentes intercambian por el bus.

Cada subsistema define aquí su mensaje cuando se implementa. Todas las
magnitudes están en unidades SI. Los metadatos de cada campo indican la forma de su
arreglo y su unidad, que también se guarda con los resultados. En la forma, ``None``
admite cualquier tamaño.
"""

import math
from dataclasses import dataclass, field, fields

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


@dataclass(frozen=True, slots=True, eq=False)
class Message:
    """Base de todos los mensajes.

    Los mensajes son inmutables. Los arreglos se copian y quedan como solo
    lectura, para que ni quien publica ni quien recibe puedan alterar lo que ven
    los demás.

    Attributes
    ----------
    t
        Tiempo interno [s TT desde J2000].
    """

    t: float

    def __post_init__(self) -> None:
        for name, shape in _shapes(type(self)):
            value = getattr(self, name)
            if shape is None:
                finite = math.isfinite(value)
            else:
                value = np.array(value, dtype=np.float64)
                if value.shape != shape and not _matches(value.shape, shape):
                    raise ValueError(
                        f"{type(self).__name__}.{name} debe tener forma "
                        f"{shape}, no {value.shape}"
                    )
                value.setflags(write=False)
                object.__setattr__(self, name, value)
                # En arreglos tan cortos, esto es más rápido que NumPy.
                finite = all(map(math.isfinite, value.ravel().tolist()))
            if not finite:
                raise ValueError(f"{type(self).__name__}.{name} no es finito")


Shape = tuple[int | None, ...]

_SHAPES: dict[type, list[tuple[str, Shape | None]]] = {}


def _shapes(kind: type[Message]) -> list[tuple[str, Shape | None]]:
    """Obtener el nombre y la forma de cada campo, o ``None`` si es un número."""
    # Se guarda porque se crean varios mensajes en cada intervalo.
    if kind not in _SHAPES:
        _SHAPES[kind] = [(f.name, f.metadata.get("shape")) for f in fields(kind)]
    return _SHAPES[kind]


def _matches(shape: tuple[int, ...], expected: Shape) -> bool:
    return len(shape) == len(expected) and all(
        size in (None, found) for found, size in zip(shape, expected, strict=True)
    )


@dataclass(frozen=True, slots=True, eq=False)
class OrbitState(Message):
    """Estado orbital en ECI (GCRF).

    Attributes
    ----------
    r_eci
        Posición [m].
    v_eci
        Velocidad [m/s].
    """

    r_eci: Array = field(metadata={"shape": (3,), "unit": "m"})
    v_eci: Array = field(metadata={"shape": (3,), "unit": "m/s"})


@dataclass(frozen=True, slots=True, eq=False)
class AttitudeState(Message):
    """Estado de actitud.

    Attributes
    ----------
    q
        Cuaternión de ECI a cuerpo, con el escalar al final [-].
    omega
        Velocidad angular del cuerpo respecto a ECI, en ejes del cuerpo [rad/s].
    """

    q: Array = field(metadata={"shape": (4,), "unit": "-"})
    omega: Array = field(metadata={"shape": (3,), "unit": "rad/s"})


@dataclass(frozen=True, slots=True, eq=False)
class EarthFixedState(Message):
    """Estado orbital en ECEF (ITRF).

    Attributes
    ----------
    r_ecef
        Posición [m].
    v_ecef
        Velocidad relativa a la Tierra en rotación [m/s].
    """

    r_ecef: Array = field(metadata={"shape": (3,), "unit": "m"})
    v_ecef: Array = field(metadata={"shape": (3,), "unit": "m/s"})


@dataclass(frozen=True, slots=True, eq=False)
class OsculatingElements(Message):
    """Elementos orbitales osculadores, referidos a GCRF.

    En una órbita casi circular, ``argp`` y ``nu`` cambian mucho de un instante a
    otro, porque el perigeo está mal definido. Su suma sí varía de forma suave.

    Attributes
    ----------
    a
        Semieje mayor [m].
    e
        Excentricidad [-].
    i
        Inclinación [rad].
    raan
        Ascensión recta del nodo ascendente [rad].
    argp
        Argumento del perigeo [rad].
    nu
        Anomalía verdadera [rad].
    """

    a: float = field(metadata={"unit": "m"})
    e: float = field(metadata={"unit": "-"})
    i: float = field(metadata={"unit": "rad"})
    raan: float = field(metadata={"unit": "rad"})
    argp: float = field(metadata={"unit": "rad"})
    nu: float = field(metadata={"unit": "rad"})


@dataclass(frozen=True, slots=True, eq=False)
class MagneticField(Message):
    """Campo magnético terrestre en la posición del satélite.

    Attributes
    ----------
    b_eci
        Campo en ECI [T].
    b_body
        Campo en ejes del cuerpo [T].
    """

    b_eci: Array = field(metadata={"shape": (3,), "unit": "T"})
    b_body: Array = field(metadata={"shape": (3,), "unit": "T"})


@dataclass(frozen=True, slots=True, eq=False)
class MomentCommand(Message):
    """Momento magnético que el control solicita al actuador.

    Attributes
    ----------
    m_body
        Momento en ejes del cuerpo [A·m²].
    """

    m_body: Array = field(metadata={"shape": (3,), "unit": "A·m²"})


@dataclass(frozen=True, slots=True, eq=False)
class MagneticMoment(Message):
    """Momento magnético que el actuador aplica durante el siguiente intervalo.

    Attributes
    ----------
    m_body
        Momento en ejes del cuerpo [A·m²].
    """

    m_body: Array = field(metadata={"shape": (3,), "unit": "A·m²"})


@dataclass(frozen=True, slots=True, eq=False)
class OperatingMode(Message):
    """Modo de operación del satélite, que determina su consumo.

    Attributes
    ----------
    index
        Posición del modo en la lista del escenario, desde cero.
    """

    index: int = field(metadata={"unit": "-"})


@dataclass(frozen=True, slots=True, eq=False)
class PowerState(Message):
    """Estado del sistema de energía.

    Attributes
    ----------
    p_gen
        Potencia generada en este instante [W].
    p_load
        Potencia demandada en este instante [W].
    energy
        Energía de la batería [J].
    soc
        Estado de carga: energía entre capacidad [-].
    """

    p_gen: float = field(metadata={"unit": "W"})
    p_load: float = field(metadata={"unit": "W"})
    energy: float = field(metadata={"unit": "J"})
    soc: float = field(metadata={"unit": "-"})


@dataclass(frozen=True, slots=True, eq=False)
class EnergyBalance(Message):
    """Energía acumulada desde el inicio de la simulación.

    Attributes
    ----------
    generated
        Energía que generan los paneles [J].
    consumed
        Energía que demandan las cargas, cubierta o no [J].
    lost
        Pérdidas de carga y descarga de la batería [J].
    discarded
        Generación que no cabe en la batería [J].
    deficit
        Demanda no cubierta [J].
    """

    generated: float = field(metadata={"unit": "J"})
    consumed: float = field(metadata={"unit": "J"})
    lost: float = field(metadata={"unit": "J"})
    discarded: float = field(metadata={"unit": "J"})
    deficit: float = field(metadata={"unit": "J"})


@dataclass(frozen=True, slots=True, eq=False)
class SolarIllumination(Message):
    """Luz solar que recibe el satélite.

    Attributes
    ----------
    to_sun_body
        Vector del satélite al Sol, en ejes del cuerpo [m].
    lit
        Vale 1 a la luz del Sol y 0 en la sombra de la Tierra [-].
    lit_fraction
        Fracción iluminada del intervalo que termina en este instante [-].
    """

    to_sun_body: Array = field(metadata={"shape": (3,), "unit": "m"})
    lit: float = field(metadata={"unit": "-"})
    lit_fraction: float = field(metadata={"unit": "-"})


@dataclass(frozen=True, slots=True, eq=False)
class ThermalState(Message):
    """Temperatura y flujos de calor de cada nodo en este instante.

    Attributes
    ----------
    temperature
        Temperatura [K].
    q_solar
        Calor solar absorbido [W].
    q_albedo
        Calor absorbido de la luz que refleja la Tierra [W].
    q_infrared
        Calor absorbido de la radiación infrarroja de la Tierra [W].
    q_internal
        Calor disipado en el interior [W].
    q_conducted
        Calor que recibe de los demás nodos [W]. Es negativo si lo entrega.
    q_radiated
        Calor radiado al espacio [W].
    """

    temperature: Array = field(metadata={"shape": (None,), "unit": "K"})
    q_solar: Array = field(metadata={"shape": (None,), "unit": "W"})
    q_albedo: Array = field(metadata={"shape": (None,), "unit": "W"})
    q_infrared: Array = field(metadata={"shape": (None,), "unit": "W"})
    q_internal: Array = field(metadata={"shape": (None,), "unit": "W"})
    q_conducted: Array = field(metadata={"shape": (None,), "unit": "W"})
    q_radiated: Array = field(metadata={"shape": (None,), "unit": "W"})


@dataclass(frozen=True, slots=True, eq=False)
class StationView(Message):
    """Geometría del satélite desde cada estación terrena.

    Attributes
    ----------
    elevation
        Elevación geométrica sobre el horizonte [rad]. Es negativa si está oculto.
    distance
        Distancia en línea recta [m].
    """

    elevation: Array = field(metadata={"shape": (None,), "unit": "rad"})
    distance: Array = field(metadata={"shape": (None,), "unit": "m"})


@dataclass(frozen=True, slots=True, eq=False)
class LinkBudget(Message):
    """Balance del enlace de bajada con cada estación terrena.

    Se calcula solo con la distancia, también cuando la Tierra tapa el satélite. Hay
    enlace únicamente si la elevación de `StationView` supera la mínima.

    Attributes
    ----------
    c_n0
        Relación de portadora a densidad de ruido [dBHz].
    eb_n0
        Relación de energía por bit a densidad de ruido [dB].
    """

    c_n0: Array = field(metadata={"shape": (None,), "unit": "dBHz"})
    eb_n0: Array = field(metadata={"shape": (None,), "unit": "dB"})
