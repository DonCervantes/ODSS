"""Bus de mensajes tipado.

El tipo del mensaje identifica el canal. Un componente puede suscribirse a un
tipo o consultar el último valor publicado.
"""

from collections import deque
from collections.abc import Callable
from typing import Any, TypeVar

from odss.core.messages import Message

M = TypeVar("M", bound=Message)


class Bus:
    """Bus síncrono con orden de entrega determinista.

    Los suscriptores reciben cada mensaje en el orden en que se suscribieron. Si
    uno publica mientras atiende un mensaje, el nuevo se entrega cuando todos han
    recibido el actual, así que todos ven los mensajes en el mismo orden.
    """

    def __init__(self) -> None:
        self._handlers: dict[type[Message], list[Callable[[Any], None]]] = {}
        self._latest: dict[type[Message], Message] = {}
        self._pending: deque[Message] = deque()
        self._delivering = False

    def subscribe(self, kind: type[M], handler: Callable[[M], None]) -> None:
        """Llamar a ``handler`` con cada mensaje futuro de tipo ``kind``."""
        self._handlers.setdefault(kind, []).append(handler)

    def publish(self, message: Message) -> None:
        """Publicar un mensaje y entregarlo a sus suscriptores.

        Publicar sin suscriptores no es un error: el mensaje queda disponible en
        `latest`.

        Raises
        ------
        ValueError
            Si el mensaje es anterior al último del mismo tipo.
        """
        kind = type(message)
        previous = self._latest.get(kind)
        if previous is not None and message.t < previous.t:
            raise ValueError(
                f"{kind.__name__} en t = {message.t} s es anterior al último "
                f"publicado, en t = {previous.t} s"
            )
        self._latest[kind] = message
        self._pending.append(message)
        if self._delivering:
            return
        self._delivering = True
        try:
            while self._pending:
                current = self._pending.popleft()
                for handler in tuple(self._handlers.get(type(current), ())):
                    handler(current)
        finally:
            self._pending.clear()
            self._delivering = False

    def latest(self, kind: type[M]) -> M:
        """Obtener el último mensaje de tipo ``kind``.

        Raises
        ------
        LookupError
            Si todavía no se ha publicado ninguno.
        """
        message = self._latest.get(kind)
        if message is None:
            raise LookupError(f"Aún no se ha publicado ningún {kind.__name__}")
        assert isinstance(message, kind)
        return message


class RestrictedBus(Bus):
    """Vista del bus que solo permite los mensajes que un componente declaró.

    El orden de ejecución se calcula con esas declaraciones. Un mensaje sin
    declarar haría que el resultado dependiera del orden de la lista.
    """

    def __init__(
        self, bus: Bus, name: str, reads: set[type[Message]], writes: set[type[Message]]
    ) -> None:
        self._bus = bus
        self._name = name
        self._reads = reads
        self._writes = writes

    def subscribe(self, kind: type[M], handler: Callable[[M], None]) -> None:
        """Suscribirse a un mensaje declarado como entrada."""
        self._check(kind, self._reads, "lee")
        self._bus.subscribe(kind, handler)

    def publish(self, message: Message) -> None:
        """Publicar un mensaje declarado como salida."""
        self._check(type(message), self._writes, "publica")
        self._bus.publish(message)

    def latest(self, kind: type[M]) -> M:
        """Obtener el último mensaje de un tipo declarado como entrada."""
        self._check(kind, self._reads, "lee")
        return self._bus.latest(kind)

    def _check(
        self, kind: type[Message], allowed: set[type[Message]], verb: str
    ) -> None:
        if kind not in allowed:
            raise ValueError(f"{self._name} {verb} {kind.__name__} sin declararlo")
