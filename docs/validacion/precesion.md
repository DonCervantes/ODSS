# Precesión del nodo

Compara la órbita con J2 de ODSS con SGP4, el modelo estándar para predecir satélites a partir de elementos TLE, durante 24 horas.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| VAL-ORB-02 | Separación de los planos orbitales en 24 h, 400 km, 51,6° | 119 m | 1000 m | ✔ Cumple |
| VAL-ORB-02 | Separación de los planos orbitales en 24 h, 500 km, 97,4° | 284 m | 1000 m | ✔ Cumple |
| VAL-ORB-02 | Separación de los planos orbitales en 24 h, 600 km, 10° | 452 m | 1000 m | ✔ Cumple |

## Métricas

| Órbita | Referencia | Precesión en SGP4 [°/día] | Precesión en ODSS [°/día] | Separación de los planos en 24 h [m] | Posición, máximo [m] | Posición sin ajustar, máximo [m] |
| --- | --- | --- | --- | --- | --- | --- |
| 400 km, 51,6° | SGP4 | -5,0044 | -5,0057 | 119 | 364 | 783 |
| 500 km, 97,4° | SGP4 | 0,9837 | 0,9861 | 284 | 436 | 3902 |
| 600 km, 10° | SGP4 | -7,1890 | -7,1676 | 452 | 308 | 741 |
| 400 km, 51,6° | SGP4, solo J2 | -5,0057 | -5,0057 | 3,1 | 4,1 | 218 |
| 500 km, 97,4° | SGP4, solo J2 | 0,9860 | 0,9860 | 3,9 | 3,0 | 961 |
| 600 km, 10° | SGP4, solo J2 | -7,1675 | -7,1675 | 0,79 | 13 | 3665 |

![Separación acumulada de los planos orbitales entre ODSS y SGP4](precesion_planos.svg)

## Modelo

- ODSS: gravedad central y J2, integradas numéricamente.
- SGP4: teoría analítica con J2, J3 y J4 y constantes WGS72. El arrastre se anula con B* = 0.
- «Solo J2» es la misma teoría sin J3 ni J4 y con las constantes de ODSS. Muestra cuánto de la diferencia viene de lo que ODSS no incluye.
- Los estados de SGP4 se convierten de TEME a GCRF. El nodo se mide sobre el ecuador de la fecha.
- La separación en 24 h es la tendencia, sin la oscilación de cada órbita.

## Supuestos y límites

- El límite es la exactitud de un TLE en su instante inicial, alrededor de 1 km según Vallado et al. (2006), página 30. Después empeora, pero aquí no se añade margen por ello.
- ODSS parte del estado que mejor se ajusta a las 24 horas de SGP4, igual que un TLE se obtiene ajustando observaciones. La última columna muestra el resultado sin ese ajuste.
- Las posiciones se comparan cada 10 minutos.

## Configuración

Ejecución `3d35c546d77d`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Referencia | SGP4 (sgp4 2.27) |
| Referencia (SHA-256) | `197667d505d8a293` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Inicio | 2025-03-01T00:00:00+00:00 |
| Integrador | DOP853, con tolerancia relativa de 1e-10 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
