# Órbitas de satélites reales

Compara ODSS con las órbitas medidas de 7 CubeSats de Spire y 62 de Planet durante un día. ODSS parte de un estado medido y predice el resto sin más ajustes, con tres modelos: gravedad con solo J2; gravedad hasta grado 20; y esta última con la atmósfera NRLMSISE-00 en lugar de la exponencial.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Spire, solo J2 | 687 m | 1000 m | ✔ Cumple |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Spire, grado 20 | 38 m | 1000 m | ✔ Cumple |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Spire, NRLMSISE-00 | 37 m | 1000 m | ✔ Cumple |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Planet, solo J2 | 362 m | 1000 m | ✔ Cumple |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Planet, grado 20 | 307 m | 1000 m | ✔ Cumple |
| VAL-ORB-05 | Mayor separación de los planos orbitales, Planet, NRLMSISE-00 | 307 m | 1000 m | ✔ Cumple |

## Satélites de Spire

| Satélite | Altitud [km] | Inclinación [°] | Duración [h] | Planos, máximo, solo J2 [m] | Planos, máximo, grado 20 [m] | Posición, máximo, solo J2 [km] | Posición, máximo, grado 20 [km] | Posición, máximo, NRLMSISE-00 [km] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 126 | 519 | 97,7 | 24,2 | 687 | 23 | 12 | 12 | 9,7 |
| 173 | 566 | 97,8 | 17,6 | 493 | 13 | 2,5 | 3,9 | 3,2 |
| 174 | 567 | 97,8 | 22,0 | 584 | 38 | 7,3 | 4,6 | 3,6 |
| 194 | 501 | 99,4 | 21,0 | 534 | 19 | 17 | 14 | 11 |
| 196 | 572 | 97,8 | 22,5 | 666 | 14 | 3,1 | 4,7 | 3,6 |
| 197 | 569 | 97,8 | 24,0 | 641 | 13 | 13 | 6,4 | 5,2 |
| 199 | 563 | 97,8 | 20,5 | 471 | 15 | 7,5 | 4,6 | 3,6 |

## Efecto del arrastre a lo largo de la órbita, en Planet, con grado 20

| Atmósfera | Media [km] | Desviación estándar [km] |
| --- | --- | --- |
| Sin arrastre | -5,7 | 1,3 |
| Exponencial × 1 | -2,5 | 0,72 |
| Exponencial × 2 | 0,69 | 0,84 |
| NRLMSISE-00 | -1,2 | 0,65 |

## Métricas

| Diferencia al final | Mediana, solo J2 | Máximo, solo J2 | Mediana, grado 20 | Máximo, grado 20 | Mediana, NRLMSISE-00 | Máximo, NRLMSISE-00 |
| --- | --- | --- | --- | --- | --- | --- |
| Spire: planos orbitales [m] | 310 | 493 | 13 | 36 | 13 | 36 |
| Spire: radial [km] | 0,28 | 0,42 | 0,084 | 0,16 | 0,063 | 0,15 |
| Spire: a lo largo de la órbita [km] | 6,7 | 17 | 4,7 | 14 | 3,6 | 11 |
| Spire: adelanto o retraso [s] | 0,88 | 2,2 | 0,62 | 1,8 | 0,48 | 1,5 |
| Planet: planos orbitales [m] | 313 | 362 | 22 | 307 | 22 | 307 |
| Planet: radial [km] | 0,32 | 0,63 | 0,033 | 0,14 | 0,012 | 0,13 |
| Planet: a lo largo de la órbita [km] | 6,1 | 14 | 2,5 | 4,1 | 1,3 | 2,8 |
| Planet: adelanto o retraso [s] | 0,80 | 1,8 | 0,33 | 0,54 | 0,17 | 0,37 |

![Separación de los planos orbitales, satélites de Spire](reales_planos.svg)

![Distancia entre la posición de ODSS y la real, satélites de Spire](reales_posicion.svg)

## Modelo

- ODSS: gravedad terrestre, arrastre, presión solar y gravedad del Sol y la Luna. Los términos de la gravedad terrestre son los de EGM96.
- NRLMSISE-00 usa la actividad solar del día UTC en que está la mitad de cada órbita, y la mantiene constante. El flujo F10.7 del día anterior, su media de 81 días y el índice Ap son 157 sfu, 174 sfu y 17 en Spire; 152 sfu, 173 sfu y 5 en Planet. Salen del archivo de CelesTrak que incluye GMAT R2026a. La atmósfera exponencial no depende de la fecha.
- Spire: órbitas calculadas por UCAR con el GPS de cada satélite, en tramos de unas 2 horas con un estado por minuto. Donde dos tramos se solapan, difieren 0,20 m de mediana y 1,9 m en el percentil 95.
- Planet: un estado al día de cada satélite, a las 22:10 UTC, calculado por Planet con GPS y radio. En 2015, su error medio en un satélite fue de 0,45 km.
- La separación de los planos incluye el nodo, la inclinación y sus oscilaciones, a la distancia del satélite. En Planet solo se conoce al cabo de 24 horas, sin las oscilaciones intermedias.
- En el efecto del arrastre, una media negativa indica que ODSS va por detrás del satélite real. La media es la parte común a todos, y la desviación, la que cambia de uno a otro.
- El adelanto o retraso es la diferencia a lo largo de la órbita dividida entre la velocidad del satélite.

## Supuestos y límites

- El límite se fijó antes de descargar los datos. Solo se aplica a los planos orbitales. Los términos de la gravedad se añadieron a ODSS después de ver la diferencia con solo J2, y NRLMSISE-00, después de ver el retraso con la atmósfera exponencial. No se ajustó ningún valor.
- Se comparan todos los satélites de Spire y los Flock de Planet, que son CubeSats 3U, con una altitud de 400 a 600 km.
- No se conocen la masa ni el área de los de Spire: se usan las de los escenarios `mision_*.toml`. En los de Planet se usa el coeficiente de arrastre que publica. La presión solar es la misma en todos.
- No se descartan los satélites que maniobraron, si los hay. Con grado 20, 2 de los 62 de Planet se apartan más de 100 m del plano previsto. No se conoce la causa: podría ser una maniobra o un error en su estado.
- Solo valida la órbita, durante un día de cada satélite: el 1 de marzo de 2025 en Spire, y las 24 horas siguientes a las 22:10 UTC de ese día en Planet.
- Datos de Planet: © Planet Labs PBC, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/deed.es), de [sus órbitas públicas](https://ephemerides.planet-labs.com/). Aquí solo se publican diferencias calculadas con ellos.
- Datos de Spire: [UCAR COSMIC](https://data.cosmic.ucar.edu/gnss-ro/spire/noaa/nrt/).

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
