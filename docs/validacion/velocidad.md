# Velocidad de la simulación

Tiempo de cómputo de una órbita a 400 km y 51,6° (BM-01).

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| NFR-001 | Órbita con J2, repetición más lenta | 0,15 s | 10 s | ✔ Cumple |
| NFR-001 | Órbita con todas las fuerzas, repetición más lenta | 0,12 s | 10 s | ✔ Cumple |
| NFR-001 | Todos los subsistemas, repetición más lenta | 0,94 s | 10 s | ✔ Cumple |
| NFR-001 | Todos los subsistemas y control B-dot, repetición más lenta | 8,2 s | 10 s | ✔ Cumple |
| NFR-001 | `odss run`: todos los subsistemas y reportes, repetición más lenta | 6,7 s | 10 s | ✔ Cumple |

## Métricas

| Caso | Intervalo [s] | Mínimo [s] | Mediana [s] | Máximo [s] | Veces más rápido que el tiempo real |
| --- | --- | --- | --- | --- | --- |
| Órbita con J2 | 60 | 0,07 | 0,08 | 0,15 | 70431 |
| Órbita con todas las fuerzas | 60 | 0,11 | 0,11 | 0,12 | 50939 |
| Todos los subsistemas | 10 | 0,90 | 0,92 | 0,94 | 6064 |
| Todos los subsistemas y control B-dot | 1 | 7,92 | 8,12 | 8,22 | 687 |
| `odss run`: todos los subsistemas y reportes | 10 | 6,49 | 6,62 | 6,75 | 842 |

## Modelo

- Cada caso simula 5580 s, algo más que una órbita, y guarda una salida por minuto. Se mide desde que se lee el escenario hasta que se escriben los resultados.
- Cada caso se repite 5 veces. No se cuenta una primera ejecución, que carga las bibliotecas.
- La última fila mide el comando completo: arranque de Python, simulación, reportes y gráficas.

## Supuestos y límites

- Los tiempos son de una sola computadora y cambian con su carga, su temperatura y su modo de energía. Una portátil con batería puede ir a la mitad de velocidad.
- Cada simulación usa un solo proceso.

## Configuración

Ejecución `e25bd45fc5bc`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Computadora | Portátil con Intel Core 5 210H (8 núcleos) y 8 GB de memoria, con batería y en modo silencioso |
| Procesadores lógicos | 12 |
| Sistema operativo | Windows-10-10.0.26300-SP0 |
| Escenario de partida (SHA-256) | `f362e1b68f20f9ec` |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
