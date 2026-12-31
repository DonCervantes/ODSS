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

Para simular uno:

```
odss run escenarios/pases_cu.toml
```

Los resultados y los reportes quedan en `resultados/pases_cu`. Siempre hay un resumen de la órbita. Los demás reportes dependen de lo que incluya el escenario: [energía](docs/validacion/energia.md), [temperatura](docs/validacion/temperatura.md) y [enlace de radio](docs/validacion/enlace.md).

| Comando | Qué hace |
| --- | --- |
| `odss validate escenario.toml` | Revisa el archivo sin simularlo. |
| `odss run escenario.toml -o carpeta` | Guarda todo en otra carpeta. |
| `odss report resultados.h5` | Prepara los reportes de unos resultados guardados. |

`run` y `report` no reemplazan archivos que ya existan, salvo con `--force`. Si un criterio no se cumple, el comando lo indica, pero no lo cuenta como error.

Desde Python, los resultados se leen así:

```python
from pathlib import Path

from odss.io.passes import passes_by_station
from odss.io.results import load_results

results = load_results(Path("resultados/pases_cu/resultados.h5"))
print(results.t[-1], results.series["OrbitState/r_eci"][-1])

# Tiempos en segundos y ángulos en radianes.
for name, passes in passes_by_station(results).items():
    print(name, [(item.start, item.end, item.max_elevation) for item in passes])
```

El archivo HDF5 guarda también el escenario y las versiones usadas, para poder repetir la simulación.

## Documentación

- [Especificaciones técnicas](docs/especificaciones.md)
- [Cómo contribuir](CONTRIBUTING.md)

## Licencia

[Apache-2.0](LICENSE)
