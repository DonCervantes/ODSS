# Velocidad de la simulación

Tiempo de cómputo de una órbita a 400 km y 51,6° (BM-01).

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| NFR-001 | Órbita con J2, repetición más lenta | 0,089 s | 10 s | ✔ Cumple |
| NFR-001 | Órbita con todas las fuerzas, repetición más lenta | 0,087 s | 10 s | ✔ Cumple |
| NFR-001 | Órbita con todas las fuerzas y modelos detallados, repetición más lenta | 0,28 s | 10 s | ✔ Cumple |
| NFR-001 | Todos los subsistemas, repetición más lenta | 1,0 s | 10 s | ✔ Cumple |
| NFR-001 | Todos los subsistemas y control B-dot, repetición más lenta | 6,3 s | 10 s | ✔ Cumple |
| NFR-001 | Todos los subsistemas, B-dot y modelos detallados, repetición más lenta | 14 s | 10 s | ✘ No cumple |
| NFR-001 | `odss run`: todos los subsistemas y reportes, repetición más lenta | 5,9 s | 10 s | ✔ Cumple |

## Métricas

| Caso | Intervalo [s] | Mínimo [s] | Mediana [s] | Máximo [s] | Veces más rápido que el tiempo real |
| --- | --- | --- | --- | --- | --- |
| Órbita con J2 | 60 | 0,05 | 0,07 | 0,09 | 81938 |
| Órbita con todas las fuerzas | 60 | 0,08 | 0,08 | 0,09 | 66089 |
| Órbita con todas las fuerzas y modelos detallados | 60 | 0,24 | 0,25 | 0,28 | 22564 |
| Todos los subsistemas | 10 | 0,73 | 0,73 | 1,01 | 7631 |
| Todos los subsistemas y control B-dot | 1 | 5,91 | 6,21 | 6,26 | 899 |
| Todos los subsistemas, B-dot y modelos detallados | 1 | 12,85 | 13,14 | 13,64 | 425 |
| `odss run`: todos los subsistemas y reportes | 10 | 5,21 | 5,53 | 5,94 | 1009 |

## Modelo

- Cada caso simula 5580 s, algo más que una órbita, y guarda una salida por minuto. Se mide desde que se lee el escenario hasta que se escriben los resultados.
- Cada caso se repite 5 veces. No se cuenta una primera ejecución, que carga las bibliotecas.
- Los modelos detallados son opcionales: la gravedad terrestre hasta grado 20 y la atmósfera NRLMSISE-00. Los demás casos usan J2 y la atmósfera exponencial.
- La última fila mide el comando completo: arranque de Python, simulación, reportes y gráficas.

## Supuestos y límites

- Los tiempos son de una sola computadora y cambian con su carga, su temperatura y su modo de energía. Una portátil con batería puede ir a la mitad de velocidad.
- Cada simulación usa un solo proceso.

## Configuración

Ejecución `1c1d6474a8a5`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Computadora | Portátil con Intel Core 5 210H (8 núcleos) y 8 GB de memoria, enchufada y en modo de alto rendimiento, con el navegador abierto |
| Procesadores lógicos | 12 |
| Sistema operativo | Windows-10-10.0.26300-SP0 |
| Escenario de partida (SHA-256) | `f362e1b68f20f9ec` |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
