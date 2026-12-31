"""Mensajes que los componentes intercambian por el bus.

Cada subsistema define aquí su mensaje cuando se implementa. Todas las
magnitudes están en unidades SI. Los metadatos de cada campo indican la forma de su
arreglo y su unidad, que también se guarda con los resultados.
"""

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
        for item in fields(self):
            value = getattr(self, item.name)
            if "shape" in item.metadata:
                value = np.array(value, dtype=np.float64)
                if value.shape != item.metadata["shape"]:
                    raise ValueError(
                        f"{type(self).__name__}.{item.name} debe tener forma "
                        f"{item.metadata['shape']}, no {value.shape}"
                    )
                value.setflags(write=False)
                object.__setattr__(self, item.name, value)
            if not np.isfinite(value).all():
                raise ValueError(f"{type(self).__name__}.{item.name} no es finito")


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
