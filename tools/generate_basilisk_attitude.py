"""Generar con Basilisk los casos de actitud de referencia.

Basilisk calcula la órbita, la rotación, el campo dipolar y el par del actuador. De
ODSS solo se toman las condiciones iniciales, los coeficientes del dipolo y la
orientación terrestre, ya comparada con Orekit. La ley B-dot se programa aquí aparte.

No forma parte de la CI porque Basilisk es grande. Ejecutar desde la raíz (el
paquete se llama ``bsk``; el ``basilisk`` de PyPI es otro proyecto):

    uv run --with bsk==2.13.0 python tools/generate_basilisk_attitude.py
"""

import json
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np
from Basilisk.architecture import messaging, sysModel
from Basilisk.simulation import (
    MtbEffector,
    gravityEffector,
    magneticFieldCenteredDipole,
    spacecraft,
)
from Basilisk.utilities import SimulationBaseClass, macros

from odss.config import load_scenario
from odss.core.constants import EARTH_DIPOLE, MU_EARTH, R_EARTH, R_GEOMAGNETIC
from odss.core.elements import elements_to_state
from odss.core.eop import bundled_eop
from odss.core.frames import gcrf_to_itrf_matrix
from odss.core.time import tt_from_utc

ROOT = Path(__file__).parents[1]
OUTPUT = ROOT / "tests/data/basilisk_attitude.json"
SCENARIO = load_scenario(ROOT / "escenarios/frenado_bdot_3u.toml")
CONTROL_STEP = 1.0
DYNAMICS_STEP = 0.1
OUTPUT_STEP = 60.0


class Environment(sysModel.SysModel):  # type: ignore[misc]
    """Publica la orientación terrestre y el momento solicitado."""

    def __init__(self, t0: float, moment: Any) -> None:
        super().__init__()
        self.ModelTag = "entorno"
        self.t0 = t0
        self.moment = moment
        self.eop = bundled_eop()
        self.planet = messaging.SpicePlanetStateMsg()
        self.command = messaging.MTBCmdMsg()
        self.state: Any = None
        self.field: Any = None
        self.previous: Any = None

    def Reset(self, now: int) -> None:  # noqa: N802
        """Publicar los mensajes iniciales."""
        self.previous = None
        self._publish_planet(now)
        self._publish_moment(np.zeros(3), now)

    def UpdateState(self, now: int) -> None:  # noqa: N802
        """Actualizar la orientación y el momento en cada intervalo de control."""
        self._publish_planet(now)
        if self.moment is None:
            return
        if not isinstance(self.moment, float):
            self._publish_moment(self.moment, now)
            return
        to_body = rotation(np.array(self.state.read().sigma_BN))
        current = to_body @ np.array(self.field.read().magField_N)
        moment = np.zeros(3)
        if self.previous is not None:
            moment = -self.moment * (current - self.previous) / CONTROL_STEP
        self.previous = current
        assert SCENARIO.control is not None
        size = float(np.linalg.norm(moment))
        moment *= min(1.0, SCENARIO.control.max_moment / max(size, 1e-300))
        self._publish_moment(moment, now)

    def _publish_planet(self, now: int) -> None:
        # Queda fija hasta la siguiente llamada: se usa la de la mitad del intervalo.
        t = self.t0 + now * macros.NANO2SEC + CONTROL_STEP / 2
        payload = messaging.SpicePlanetStateMsgPayload()
        payload.J20002Pfix = gcrf_to_itrf_matrix(t, self.eop.at(t)).tolist()
        self.planet.write(payload, now, self.moduleID)

    def _publish_moment(self, moment: Any, now: int) -> None:
        payload = messaging.MTBCmdMsgPayload()
        payload.mtbDipoleCmds = [float(m) for m in moment]
        self.command.write(payload, now, self.moduleID)


def rotation(sigma: Any) -> Any:
    """Matriz [BN] a partir de los parámetros de Rodrigues modificados."""
    x, y, z = sigma
    skew = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    square = float(sigma @ sigma)
    numerator = 8.0 * skew @ skew - 4.0 * (1.0 - square) * skew
    return np.eye(3) + numerator / (1.0 + square) ** 2


def run(moment: Any, duration: float) -> dict[str, Any]:
    """Simular un caso.

    ``moment`` es ``None`` para la rotación libre, un vector constante [A·m²] o la
    ganancia de B-dot [A·m²·s/T].
    """
    assert SCENARIO.attitude is not None
    simulation = SimulationBaseClass.SimBaseClass()
    process = simulation.CreateNewProcess("proceso")
    fast, slow = macros.sec2nano(DYNAMICS_STEP), macros.sec2nano(CONTROL_STEP)
    process.addTask(simulation.CreateNewTask("dinámica", fast), 2)
    process.addTask(simulation.CreateNewTask("control", slow), 1)

    r, v = elements_to_state(SCENARIO.elements)
    body = spacecraft.Spacecraft()
    body.hub.mHub = 4.0
    body.hub.IHubPntBc_B = [list(row) for row in SCENARIO.attitude.body.inertia]
    body.hub.r_CN_NInit = r.tolist()
    body.hub.v_CN_NInit = v.tolist()
    body.hub.sigma_BNInit = [0.0, 0.0, 0.0]
    body.hub.omega_BN_BInit = list(SCENARIO.attitude.omega)
    earth = gravityEffector.GravBodyData()
    earth.planetName = "earth_planet_data"
    earth.mu = MU_EARTH
    earth.radEquator = R_EARTH
    earth.isCentralBody = True
    body.gravField.gravBodies = spacecraft.GravBodyVector([earth])

    environment = Environment(tt_from_utc(SCENARIO.start), moment)
    fields = []
    for _ in range(2):
        field = magneticFieldCenteredDipole.MagneticFieldCenteredDipole()
        field.g11, field.h11, field.g10 = EARTH_DIPOLE
        field.planetRadius = R_GEOMAGNETIC
        field.planetPosInMsg.subscribeTo(environment.planet)
        field.addSpacecraftToModel(body.scStateOutMsg)
        fields.append(field)
    measured, applied = fields
    # Basilisk deja fijo el campo durante cada paso. El par usa el de la mitad del
    # paso, para que ese error sea de segundo orden; el control, el del instante.
    # La opción solo actúa si el campo se calcula antes que el satélite.
    applied.setExtrapolateScStateToStepMidpoint(True)
    environment.state = body.scStateOutMsg
    environment.field = measured.envOutMsgs[0]

    simulation.AddModelToTask("dinámica", body, 3)
    simulation.AddModelToTask("dinámica", measured, 2)
    simulation.AddModelToTask("dinámica", applied, 4)
    simulation.AddModelToTask("control", environment)
    if moment is not None:
        layout = messaging.MTBArrayConfigMsgPayload()
        layout.numMTB = 3
        layout.GtMatrix_B = np.eye(3).ravel().tolist()
        layout.maxMtbDipoles = [1e3] * 3
        bars = messaging.MTBArrayConfigMsg().write(layout)
        actuator = MtbEffector.MtbEffector()
        actuator.mtbCmdInMsg.subscribeTo(environment.command)
        actuator.magInMsg.subscribeTo(applied.envOutMsgs[0])
        actuator.mtbParamsInMsg.subscribeTo(bars)
        body.addDynamicEffector(actuator)
        simulation.AddModelToTask("dinámica", actuator, 1)

    recorder = body.scStateOutMsg.recorder(macros.sec2nano(OUTPUT_STEP))
    simulation.AddModelToTask("dinámica", recorder, 0)
    simulation.InitializeSimulation()
    simulation.ConfigureStopTime(macros.sec2nano(duration))
    simulation.ExecuteSimulation()
    sigma = np.array(recorder.sigma_BN)
    square = np.sum(sigma**2, axis=1, keepdims=True)
    q = np.hstack((2.0 * sigma, 1.0 - square)) / (1.0 + square)
    return {
        "t": (np.array(recorder.times()) * macros.NANO2SEC).tolist(),
        "q": q.tolist(),
        "omega": np.array(recorder.omega_BN_B).tolist(),
        "r_eci": np.array(recorder.r_BN_N).tolist(),
    }


def main() -> None:
    """Calcular los tres casos y guardarlos en JSON."""
    assert SCENARIO.control is not None
    constant = [0.02, -0.03, 0.01]
    data = {
        "source": f"Basilisk (bsk {version('bsk')})",
        "scenario": "escenarios/frenado_bdot_3u.toml, sin J2",
        "constant_moment": constant,
        "free": run(None, 5580.0),
        "constant": run(np.array(constant), 5580.0),
        "bdot": run(SCENARIO.control.gain, 11100.0),
    }
    OUTPUT.write_text(json.dumps(data) + "\n", "utf-8", newline="\n")


if __name__ == "__main__":
    main()
