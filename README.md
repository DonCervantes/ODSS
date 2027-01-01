# ODSS

Simulador modular de código abierto para evaluar los subsistemas de nanosatélites CubeSat: órbita, actitud, energía, térmico y comunicaciones.

Es parte de una tesis de maestría de la Facultad de Ingeniería, UNAM.

> **Estado:** en desarrollo inicial. Ya propaga órbitas con gravedad central, J2, arrastre atmosférico, presión de radiación solar y la gravedad del Sol y la Luna. También simula la rotación del satélite y su frenado con el control magnético B-dot, y la energía: paneles, batería y consumos. El modelo térmico calcula la temperatura de varios nodos, con el calor del Sol y de la Tierra. Las comunicaciones incluyen los pases sobre estaciones terrenas y el balance del enlace de bajada.

## Probarlo sin instalar nada

El cuaderno [Primeros pasos](cuadernos/primeros_pasos.ipynb) simula un CubeSat completo y explica los resultados. Se puede [abrir en Google Colab](https://colab.research.google.com/github/DonCervantes/ODSS/blob/main/cuadernos/primeros_pasos.ipynb), que solo pide una cuenta de Google.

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

Una simulación se describe en un archivo TOML. Los ejemplos están comentados:

| Escenario | Qué muestra |
| --- | --- |
| [heliosincrona_500km](escenarios/heliosincrona_500km.toml) | Órbita. Explica todos los campos comunes. |
| [giro_libre_3u](escenarios/giro_libre_3u.toml) | Rotación del satélite. |
| [frenado_bdot_3u](escenarios/frenado_bdot_3u.toml) | Control B-dot. |
| [energia_3u](escenarios/energia_3u.toml) | Paneles, batería y consumos. |
| [termico_3u](escenarios/termico_3u.toml) | Temperatura de tres nodos. |
| [pases_cu](escenarios/pases_cu.toml) | Estaciones terrenas y enlace de radio. |
| [mision_400km](escenarios/mision_400km.toml) | Todos los subsistemas a 400 km y 51,6°. |
| [mision_500km](escenarios/mision_500km.toml) | Lo mismo, en órbita heliosíncrona. |
| [mision_600km](escenarios/mision_600km.toml) | Lo mismo, a 600 km y 10°. |

[Este reporte](docs/validacion/orbitas.md) compara los tres últimos. Para diseñar una misión, conviene copiar uno de ellos y cambiar sus valores.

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
- [Verificación y validación](docs/verificacion.md)
- [Cómo contribuir](CONTRIBUTING.md)

## Licencia

[Apache-2.0](LICENSE)
