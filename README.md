# ODSS

Simulador modular de código abierto para evaluar los subsistemas de nanosatélites CubeSat: órbita, actitud, energía, térmico y comunicaciones.

Es parte de una tesis de maestría de la Facultad de Ingeniería, UNAM.

> **Estado:** en desarrollo inicial. Por ahora solo existe la estructura del paquete; todavía no simula.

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

## Documentación

- [Especificaciones técnicas](docs/especificaciones.md)
- [Cómo contribuir](CONTRIBUTING.md)

## Licencia

[Apache-2.0](LICENSE)
