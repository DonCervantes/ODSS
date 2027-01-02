# Órbitas de satélites reales

Compara ODSS con las órbitas medidas de 7 CubeSats de Spire y 62 de Planet durante un día. ODSS parte de un estado medido y predice el resto sin más ajustes.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Spire | 687 m | 1000 m | ✔ Cumple |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Planet | 362 m | 1000 m | ✔ Cumple |

## Satélites de Spire

| Satélite | Altitud [km] | Inclinación [°] | Duración [h] | Planos, máximo [m] | Posición, máximo [km] | Posición con ajuste, máximo [km] |
| --- | --- | --- | --- | --- | --- | --- |
| 126 | 519 | 97,7 | 24,2 | 687 | 12 | 3,7 |
| 173 | 566 | 97,8 | 17,6 | 493 | 2,5 | 7,1 |
| 174 | 567 | 97,8 | 22,0 | 584 | 7,3 | 3,5 |
| 194 | 501 | 99,4 | 21,0 | 534 | 17 | 7,1 |
| 196 | 572 | 97,8 | 22,5 | 666 | 3,1 | 7,3 |
| 197 | 569 | 97,8 | 24,0 | 641 | 13 | 4,0 |
| 199 | 563 | 97,8 | 20,5 | 471 | 7,5 | 2,9 |

## Efecto del arrastre a lo largo de la órbita, en Planet

| Arrastre | Media [km] | Desviación estándar [km] |
| --- | --- | --- |
| Sin arrastre | -7,4 | 6,0 |
| × 1 | -4,2 | 5,9 |
| × 3 | 2,2 | 6,1 |

## Métricas

| Diferencia al final | Mediana | Percentil 95 | Máximo |
| --- | --- | --- | --- |
| Spire: planos orbitales [m] | 310 | 453 | 493 |
| Spire: radial [km] | 0,28 | 0,40 | 0,42 |
| Spire: a lo largo de la órbita [km] | 6,7 | 15 | 17 |
| Spire: adelanto o retraso [s] | 0,88 | 2,0 | 2,2 |
| Planet: planos orbitales [m] | 313 | 342 | 362 |
| Planet: radial [km] | 0,32 | 0,50 | 0,63 |
| Planet: a lo largo de la órbita [km] | 6,1 | 12 | 14 |
| Planet: adelanto o retraso [s] | 0,80 | 1,5 | 1,8 |

![Separación de los planos orbitales entre ODSS y la órbita real](reales_planos.svg)

![Distancia entre la posición de ODSS y la real](reales_posicion.svg)

## Modelo

- ODSS: J2, arrastre, presión solar y gravedad del Sol y la Luna.
- Spire: órbitas calculadas por UCAR con el GPS de cada satélite, en tramos de unas 2 horas con un estado por minuto. Donde dos tramos se solapan, difieren 0,20 m de mediana y 1,9 m en el percentil 95.
- Planet: un estado al día de cada satélite, calculado por Planet con GPS y radio. En 2015, su error medio en un satélite fue de 0,45 km.
- La separación de los planos incluye el nodo, la inclinación y sus oscilaciones, a la distancia del satélite. En Planet solo se conoce al cabo de 24 horas, sin las oscilaciones intermedias.
- «Con ajuste» parte del estado que mejor sigue el primer tramo, de unas 2 horas, en lugar del primer estado medido.
- En el efecto del arrastre, una media negativa indica que ODSS va por detrás del satélite real. La media es la parte común a todos, y la desviación, la que cambia de uno a otro.
- El adelanto o retraso es la diferencia a lo largo de la órbita dividida entre la velocidad del satélite.

## Supuestos y límites

- El límite se fijó antes de descargar los datos. Solo se aplica a los planos orbitales.
- Se comparan todos los satélites de Spire y los Flock de Planet, que son CubeSats 3U, con una altitud de 400 a 600 km.
- No se conocen la masa ni el área de los de Spire: se usan las de los escenarios `mision_*.toml`. En los de Planet se usa el coeficiente de arrastre que publica. La presión solar es la misma en todos.
- No se descartan los satélites que maniobraron, si los hay.
- Solo valida la órbita, en un único día.
- Datos de Planet: © Planet Labs PBC, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/deed.es), de [sus órbitas públicas](https://ephemerides.planet-labs.com/). Aquí solo se publican diferencias calculadas con ellos.
- Datos de Spire: [UCAR COSMIC](https://data.cosmic.ucar.edu/gnss-ro/spire/noaa/nrt/), del 1 de marzo de 2025.

## Configuración

Ejecución `897d7a2d58f6`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| leoOrb_nrt_2025_060.tar.gz (SHA-256) | `7671d9e4db44e45c` |
| planet_20250301.states (SHA-256) | `163a15b387fd76f0` |
| planet_20250302.states (SHA-256) | `c7d47a2ed0d47285` |
| operational_status_v1.txt (SHA-256) | `e697b641a9f42b13` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Primer estado (TT desde J2000) | 794053631.184 s |
| Integrador | DOP853, con tolerancia relativa de 1e-10 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
