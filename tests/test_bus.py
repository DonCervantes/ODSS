"""Pruebas del bus y de los mensajes."""

import dataclasses
import math

import numpy as np
import pytest

from odss.core.bus import Bus
from odss.core.messages import AttitudeState, Message, OrbitState


def orbit(t: float = 0.0) -> OrbitState:
    return OrbitState(t, np.array([7e6, 0.0, 0.0]), np.array([0.0, 7.5e3, 0.0]))


def attitude(t: float = 0.0) -> AttitudeState:
    return AttitudeState(t, np.array([0.0, 0.0, 0.0, 1.0]), np.zeros(3))


def test_messages_are_immutable() -> None:
    message = orbit()
    with pytest.raises(dataclasses.FrozenInstanceError):
        message.t = 1.0  # type: ignore[misc]
    with pytest.raises(ValueError, match="read-only"):
        message.r_eci[0] = 0.0


def test_messages_do_not_share_memory_with_the_publisher() -> None:
    r = np.array([7e6, 0.0, 0.0])
    message = OrbitState(0.0, r, np.zeros(3))
    r[0] = 0.0
    assert message.r_eci[0] == 7e6
    assert r.flags.writeable


@pytest.mark.parametrize(
    ("t", "r", "error"),
    [
        (0.0, [1.0, 2.0], "forma"),
        (0.0, [1.0, 2.0, math.nan], "r_eci no es finito"),
        (math.inf, [1.0, 2.0, 3.0], "t no es finito"),
    ],
)
def test_invalid_messages_are_rejected(t: float, r: list[float], error: str) -> None:
    with pytest.raises(ValueError, match=error):
        OrbitState(t, np.array(r), np.zeros(3))


def test_publishing_without_subscribers_keeps_the_latest_message() -> None:
    bus = Bus()
    first, second = orbit(0.0), orbit(1.0)
    bus.publish(first)
    bus.publish(second)
    assert bus.latest(OrbitState) is second


def test_reading_before_any_message_fails() -> None:
    bus = Bus()
    bus.publish(orbit())
    with pytest.raises(LookupError, match="AttitudeState"):
        bus.latest(AttitudeState)


def test_subscribers_only_receive_their_type_in_subscription_order() -> None:
    bus = Bus()
    log: list[tuple[str, Message]] = []
    bus.subscribe(OrbitState, lambda m: log.append(("c", m)))
    bus.subscribe(OrbitState, lambda m: log.append(("a", m)))
    bus.subscribe(OrbitState, lambda m: log.append(("b", m)))
    bus.subscribe(AttitudeState, lambda m: log.append(("actitud", m)))
    message = orbit()
    bus.publish(message)
    assert log == [("c", message), ("a", message), ("b", message)]


def test_nested_publications_keep_the_same_order_for_everyone() -> None:
    bus = Bus()
    log: list[str] = []

    def first(message: OrbitState) -> None:
        log.append("primero: órbita")
        bus.publish(attitude())

    bus.subscribe(OrbitState, first)
    bus.subscribe(AttitudeState, lambda m: log.append("segundo: actitud"))
    bus.subscribe(OrbitState, lambda m: log.append("segundo: órbita"))
    bus.publish(orbit())
    assert log == ["primero: órbita", "segundo: órbita", "segundo: actitud"]


def test_messages_cannot_go_back_in_time() -> None:
    bus = Bus()
    bus.publish(orbit(10.0))
    bus.publish(orbit(10.0))
    bus.publish(attitude(5.0))
    with pytest.raises(ValueError, match="anterior"):
        bus.publish(orbit(9.0))
    assert bus.latest(OrbitState).t == 10.0


def test_a_failing_subscriber_does_not_leave_pending_messages() -> None:
    bus = Bus()
    received: list[AttitudeState] = []

    def fail(message: OrbitState) -> None:
        bus.publish(attitude())
        raise RuntimeError("fallo")

    bus.subscribe(OrbitState, fail)
    bus.subscribe(AttitudeState, received.append)
    with pytest.raises(RuntimeError, match="fallo"):
        bus.publish(orbit())
    assert received == []
    last = attitude(1.0)
    bus.publish(last)
    assert received == [last]
