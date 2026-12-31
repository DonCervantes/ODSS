"""Planificador de la simulación.

El tiempo avanza en intervalos fijos. En el inicio de cada intervalo:

1. se publica el estado dinámico y los eventos programados;
2. se ejecutan los subsistemas, cada uno después de los que producen sus entradas;
3. se registra la salida, si corresponde;
4. se integra la dinámica hasta el siguiente intervalo, con los comandos
   constantes.
"""

import math
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from graphlib import CycleError, TopologicalSorter
from typing import Protocol

import numpy as np
from numpy.typing import ArrayLike

from odss.core.bus import Bus, RestrictedBus
from odss.core.integrators import Array, Derivative, Integrator
from odss.core.messages import Message

MessageTypes = set[type[Message]]


class Subsystem(Protocol):
    """Componente discreto: lee mensajes del bus y publica los suyos."""

    @property
    def name(self) -> str:
        """Nombre único en la simulación."""
        ...

    def inputs(self) -> MessageTypes:
        """Tipos de mensaje que consume."""
        ...

    def outputs(self) -> MessageTypes:
        """Tipos de mensaje que publica."""
        ...

    def validate(self, t0: float, end: float) -> None:
        """Lanzar `ValueError` si no se puede simular de ``t0`` a ``end``."""
        ...

    def reset(self, bus: Bus, rng: np.random.Generator) -> None:
        """Volver al estado inicial, antes de cada ejecución.

        Toda la aleatoriedad del subsistema debe salir de ``rng``.
        """
        ...

    def step(self, t: float, bus: Bus) -> None:
        """Ejecutar un intervalo y publicar todas las salidas con tiempo ``t``.

        Un subsistema más lento que el intervalo debe volver a publicar su último
        valor: así, uno que deja de responder no pasa inadvertido.
        """
        ...


class Dynamics(Protocol):
    """Dinámica continua, con órbita y actitud en un solo vector de estado."""

    def inputs(self) -> MessageTypes:
        """Tipos de comando que consume."""
        ...

    def outputs(self) -> MessageTypes:
        """Tipos de mensaje en los que publica su estado."""
        ...

    def validate(self, t0: float, end: float) -> None:
        """Lanzar `ValueError` si no se puede simular de ``t0`` a ``end``."""
        ...

    def derivative(self, bus: Bus, end: float) -> Derivative:
        """Leer los comandos y devolver la derivada para el siguiente intervalo.

        La función devuelta debe ser pura: los comandos quedan fijos en ella y no
        vuelve a consultar el bus.
        """
        ...

    def messages(self, t: float, y: Array) -> Iterable[Message]:
        """Convertir el estado en mensajes."""
        ...


Recorder = Callable[[float, Bus], None]
"""Función que registra la salida a partir de los últimos mensajes."""


@dataclass(frozen=True, slots=True)
class Simulation:
    """Simulación lista para ejecutarse.

    La configuración se valida al crearla, antes de simular.

    Attributes
    ----------
    dynamics, y0
        Dinámica y su estado inicial.
    integrator
        Integrador de la dinámica.
    subsystems
        Subsistemas. Su orden aquí solo decide entre los que son independientes.
    t0
        Tiempo interno inicial [s TT desde J2000].
    duration
        Duración [s], múltiplo de ``step``.
    step
        Intervalo de control [s].
    output_every
        Intervalos entre registros de salida. Debe dividir al total de
        intervalos, para que el estado final siempre se registre.
    events
        Mensajes programados. Cada uno se publica en el primer intervalo que
        empieza en su tiempo o después.
    seed
        Semilla. Cada subsistema recibe un generador propio que depende de la
        semilla y de su nombre, así que añadir otro no cambia sus números.
    """

    dynamics: Dynamics
    y0: ArrayLike
    integrator: Integrator
    subsystems: Sequence[Subsystem]
    t0: float
    duration: float
    step: float
    output_every: int = 1
    events: Sequence[Message] = ()
    seed: int = 0

    def __post_init__(self) -> None:
        for value in (self.t0, self.duration, self.step):
            if not math.isfinite(value):
                raise ValueError("Los tiempos de la simulación deben ser finitos")
        if self.step <= 0.0 or self.duration <= 0.0:
            raise ValueError("La duración y el intervalo deben ser positivos")
        if not math.isclose(self._count * self.step, self.duration, rel_tol=1e-9):
            raise ValueError("La duración debe ser múltiplo del intervalo")
        if self.output_every < 1:
            raise ValueError("output_every debe ser al menos 1")
        if self._count % self.output_every:
            raise ValueError("La duración debe ser múltiplo del intervalo de salida")
        if self.seed < 0:
            raise ValueError("La semilla no puede ser negativa")
        end = self.t0 + self.duration
        for event in self.events:
            if not self.t0 <= event.t <= end:
                raise ValueError(
                    f"Evento {type(event).__name__} en t = {event.t} s fuera de la "
                    "simulación"
                )
        execution_order(self.dynamics, self.subsystems, self.events)
        self.dynamics.validate(self.t0, end)
        for subsystem in self.subsystems:
            subsystem.validate(self.t0, end)
        y0 = np.array(self.y0, dtype=np.float64)
        published = {type(message) for message in self.dynamics.messages(self.t0, y0)}
        if published != self.dynamics.outputs():
            raise ValueError("La dinámica no publica los mensajes que declara")

    @property
    def _count(self) -> int:
        return round(self.duration / self.step)

    def run(self, record: Recorder) -> None:
        """Ejecutar la simulación completa.

        Parameters
        ----------
        record
            Se llama con el tiempo y el bus en cada salida, incluida la inicial.
        """
        bus = Bus()
        order = execution_order(self.dynamics, self.subsystems, self.events)
        views = [
            RestrictedBus(bus, s.name, s.inputs() | s.outputs(), s.outputs())
            for s in order
        ]
        dynamics_view = RestrictedBus(
            bus, "dinámica", self.dynamics.inputs() | self.dynamics.outputs(), set()
        )
        for subsystem, view in zip(order, views, strict=True):
            subsystem.reset(view, _generator(self.seed, subsystem.name))
        events = sorted(self.events, key=lambda event: event.t)
        next_event = 0
        t = self.t0
        y = np.array(self.y0, dtype=np.float64)
        for k in range(self._count + 1):
            if k > 0:
                end = self.t0 + k * self.step
                y = self.integrator.integrate(
                    self.dynamics.derivative(dynamics_view, end), t, y, [end]
                )[-1]
                t = end
            for message in self.dynamics.messages(t, y):
                bus.publish(message)
            while next_event < len(events) and (
                events[next_event].t <= t + 1e-6 * self.step or k == self._count
            ):
                bus.publish(events[next_event])
                next_event += 1
            for subsystem, view in zip(order, views, strict=True):
                subsystem.step(t, view)
                _check_outputs(subsystem, t, bus)
            if k % self.output_every == 0:
                record(t, bus)


def execution_order(
    dynamics: Dynamics,
    subsystems: Sequence[Subsystem],
    events: Sequence[Message] = (),
) -> list[Subsystem]:
    """Ordenar los subsistemas para que cada entrada se produzca antes de usarse.

    Raises
    ------
    ValueError
        Si hay nombres repetidos, un mensaje con dos productores, una entrada sin
        productor o un ciclo entre subsistemas.
    """
    names = [subsystem.name for subsystem in subsystems]
    if len(set(names)) != len(names):
        raise ValueError(f"Hay subsistemas con el mismo nombre: {names}")

    producers: dict[type[Message], int | str] = {}
    sources: list[tuple[int | str, MessageTypes]] = [
        ("dinámica", dynamics.outputs()),
        ("eventos", {type(event) for event in events}),
        *((i, subsystem.outputs()) for i, subsystem in enumerate(subsystems)),
    ]
    for source, kinds in sources:
        for kind in kinds:
            if kind in producers:
                raise ValueError(f"{kind.__name__} tiene más de un productor")
            producers[kind] = source

    consumers = [("dinámica", dynamics.inputs())]
    consumers += [(subsystem.name, subsystem.inputs()) for subsystem in subsystems]
    for name, kinds in consumers:
        missing = sorted(kind.__name__ for kind in kinds - producers.keys())
        if missing:
            raise ValueError(f"Nadie produce {', '.join(missing)}, que usa {name}")

    # Los comandos que lee la dinámica no forman ciclos: actúan en el intervalo
    # siguiente.
    sorter = TopologicalSorter(
        {
            i: {p for kind in s.inputs() if isinstance(p := producers[kind], int)}
            for i, s in enumerate(subsystems)
        }
    )
    try:
        sorter.prepare()
    except CycleError as error:
        cycle = " -> ".join(names[i] for i in error.args[1])
        raise ValueError(f"Hay un ciclo entre subsistemas: {cycle}") from error
    order: list[Subsystem] = []
    while sorter.is_active():
        ready = sorted(sorter.get_ready())
        order += [subsystems[i] for i in ready]
        sorter.done(*ready)
    return order


def _check_outputs(subsystem: Subsystem, t: float, bus: Bus) -> None:
    """Comprobar que el subsistema publicó todas sus salidas en este intervalo."""
    for kind in subsystem.outputs():
        try:
            fresh = bus.latest(kind).t == t
        except LookupError:
            fresh = False
        if not fresh:
            raise RuntimeError(
                f"{subsystem.name} no publicó {kind.__name__} en t = {t} s"
            )


def _generator(seed: int, name: str) -> np.random.Generator:
    sequence = np.random.SeedSequence(seed, spawn_key=tuple(name.encode()))
    return np.random.default_rng(sequence)
