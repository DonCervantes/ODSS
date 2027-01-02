# Cómo contribuir

## Flujo de trabajo

1. Cada cambio corresponde a un ticket de las [especificaciones](docs/especificaciones.md).
2. Crea una rama desde `main` con el nombre `t-<épica>.<número>-<descripción>`, por ejemplo `t-1.2-tiempo`.
3. Abre un pull request. Se integra cuando la CI pasa y el autor del proyecto lo aprueba.

## Verificaciones

```
uv sync --locked
uv run ruff format --check
uv run ruff check
uv run mypy
uv run pytest
uv run mkdocs build --strict
```

## Convenciones

- Identificadores en inglés; docstrings y documentación en español.
- Unidades SI y ángulos en radianes. Los grados solo aparecen en entradas de usuario y reportes.
- Cada modelo físico documenta su ecuación, sus supuestos y su referencia (NFR-003), en las secciones `Notes` y `References` de su módulo.
- Cada modelo se prueba contra una solución analítica o una referencia independiente, no contra su propia salida.
- Si el código y las especificaciones difieren, se corrige uno de los dos en el mismo pull request.
