# ODSS

Simulador modular de código abierto para evaluar los subsistemas de nanosatélites CubeSat: órbita, actitud, energía, térmico y comunicaciones.

Es parte de una tesis de maestría de la Facultad de Ingeniería, UNAM.

> **Estado:** en desarrollo inicial. Ya propaga órbitas con gravedad central, J2, arrastre atmosférico, presión de radiación solar y la gravedad del Sol y la Luna. También simula la rotación del satélite y su frenado con el control magnético B-dot, y la energía: paneles, batería y consumos. El modelo térmico calcula la temperatura de varios nodos, con el calor del Sol y de la Tierra. Las comunicaciones incluyen los pases sobre estaciones terrenas y el balance del enlace de bajada.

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

Una simulación se describe en un archivo TOML. El [ejemplo](escenarios/heliosincrona_500km.toml) explica cada campo, [otro](escenarios/giro_libre_3u.toml) añade la rotación del satélite, [un tercero](escenarios/frenado_bdot_3u.toml), el control B-dot, [otro más](escenarios/energia_3u.toml), la energía, [el siguiente](escenarios/termico_3u.toml), la temperatura, y [el último](escenarios/pases_cu.toml), las estaciones terrenas y el enlace de radio.

```python
from pathlib import Path

from odss.config import load_scenario
from odss.io.results import load_results, run_to_file

scenario = load_scenario(Path("escenarios/heliosincrona_500km.toml"))
run_to_file(scenario, Path("heliosincrona.h5"))

results = load_results(Path("heliosincrona.h5"))
print(results.t[-1], results.series["OrbitState/r_eci"][-1])
```

Si el escenario incluye la energía, `energy_report` resume cada órbita, como en [este ejemplo](docs/validacion/energia.md):

```python
from odss.io.energy_report import energy_report
from odss.io.reports import write_report

write_report(energy_report(results), Path("energia.md"))
```

Si incluye la temperatura, `thermal_report`, del módulo `odss.io.thermal_report`, señala cuándo sale cada nodo de sus límites, como en [este otro](docs/validacion/temperatura.md).

Si incluye estaciones terrenas, `passes_by_station` busca los pases sobre cada una, con los tiempos en segundos y los ángulos en radianes:

```python
from odss.io.passes import passes_by_station

for name, passes in passes_by_station(results).items():
    print(name, [(item.start, item.end, item.max_elevation) for item in passes])
```

Con la sección `[enlace]`, `link_report`, del módulo `odss.io.link_report`, añade la calidad de la señal en cada pase, como en [este ejemplo](docs/validacion/enlace.md).

El archivo HDF5 guarda también el escenario y las versiones usadas, para poder repetir la simulación.

## Documentación

- [Especificaciones técnicas](docs/especificaciones.md)
- [Cómo contribuir](CONTRIBUTING.md)

## Licencia

[Apache-2.0](LICENSE)
