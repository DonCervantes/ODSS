# ODSS

Simulador modular de código abierto para evaluar los subsistemas de nanosatélites CubeSat: órbita, actitud, energía, térmico y comunicaciones.

Es parte de una tesis de maestría de la Facultad de Ingeniería, UNAM.

> **Estado:** en desarrollo inicial. Ya propaga órbitas con gravedad central y J2. Faltan las demás perturbaciones, la actitud, la energía, el modelo térmico y las comunicaciones.

## Instalación

Requiere Python 3.11 o superior.

```
pip install -e .
```

Para desarrollar, con las versiones exactas de `uv.lock`:

```
uv sync --locked
uv run pytest
```

## Escenarios

Una simulación se describe en un archivo TOML. El [ejemplo](escenarios/heliosincrona_500km.toml) explica cada campo.

```python
from pathlib import Path

from odss.config import load_scenario
from odss.core.messages import OrbitState

simulation = load_scenario(Path("escenarios/heliosincrona_500km.toml")).simulation()
simulation.run(lambda t, bus: print(t, bus.latest(OrbitState).r_eci))
```

## Documentación

- [Especificaciones técnicas](docs/especificaciones.md)
- [Cómo contribuir](CONTRIBUTING.md)

## Licencia

[Apache-2.0](LICENSE)
