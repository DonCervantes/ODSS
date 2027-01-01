# Sombra y pases

Compara con GMAT, el programa de diseño de misiones de la NASA, los instantes en que el satélite entra y sale de la sombra de la Tierra y los pases sobre tres estaciones, durante 24 horas.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| VAL-COM-02 | Diferencia máxima en el inicio o el fin de un pase, 400 km, 51,6° | 0,00069 s | 1,0 s | ✔ Cumple |
| VAL-COM-02 | Diferencia máxima en el inicio o el fin de un pase, 500 km, 97,4° | 0,00057 s | 1,0 s | ✔ Cumple |
| VAL-COM-02 | Diferencia máxima en el inicio o el fin de un pase, 600 km, 10° | 0,00051 s | 1,0 s | ✔ Cumple |

## Pases

| Órbita | Estación | Pases | Inicio, diferencia máxima [s] | Fin, diferencia máxima [s] |
| --- | --- | --- | --- | --- |
| 400 km, 51,6° | Ciudad Universitaria | 3 | 0,0003 | 0,0003 |
| 400 km, 51,6° | Svalbard | 0 | — | — |
| 400 km, 51,6° | Malindi | 6 | 0,0007 | 0,0005 |
| 500 km, 97,4° | Ciudad Universitaria | 3 | 0,0005 | 0,0004 |
| 500 km, 97,4° | Svalbard | 14 | 0,0006 | 0,0005 |
| 500 km, 97,4° | Malindi | 4 | 0,0005 | 0,0004 |
| 600 km, 10° | Ciudad Universitaria | 5 | 0,0005 | 0,0004 |
| 600 km, 10° | Svalbard | 0 | — | — |
| 600 km, 10° | Malindi | 14 | 0,0005 | 0,0005 |

## Métricas

| Órbita | Ángulo beta [°] | Sombra en ODSS [min] | Frente a la umbra, Tierra esférica [s] | Frente a la penumbra, Tierra esférica [s] | Frente a la umbra, elipsoide [s] | Frente a la penumbra, elipsoide [s] | Sombra de más por órbita [s] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 400 km, 51,6° | 28,0 | 34,7 | 4,7 | -4,8 | 8,5 | -1,0 | 7,5 |
| 500 km, 97,4° | 42,2 | 31,4 | 6,1 | -6,2 | 15,3 | 3,0 | 18,3 |
| 600 km, 10° | 17,4 | 34,8 | 4,5 | -4,6 | 4,7 | -4,5 | 0,2 |
| 500 km, 97,4°, beta 0° | 0,2 | 35,8 | 4,2 | -4,3 | 11,4 | 2,9 | 14,4 |
| 500 km, 97,4°, beta 60° | 60,0 | 22,0 | 11,7 | -11,8 | 22,1 | -1,1 | 20,9 |

![Cuánto sobresale la sombra de ODSS de la umbra de GMAT](eventos_sombra.svg)

## Modelo

- Ambos programas propagan la órbita solo con J2 y las mismas constantes. Al cabo de 24 horas, las posiciones difieren en 7,4 mm como máximo.
- ODSS: la sombra es un cilindro con el radio ecuatorial, sin penumbra.
- GMAT: la sombra es un cono, con umbra (sombra total) y penumbra (parcial).
- Las cuatro columnas centrales son el promedio de todos los cruces. Un valor positivo indica que la sombra de ODSS es más larga.
- «Sombra de más» compara la duración con la mitad de la penumbra del elipsoide, que es donde queda visible cerca de medio Sol.
- En la gráfica, los puntos de la órbita de 10° casi se superponen, porque cerca del ecuador el achatamiento no cambia la sombra.

## Supuestos y límites

- VAL-ORB-04 se reporta sin límite, porque mide un modelo simplificado y no un error de cálculo.
- Con una Tierra esférica, la única diferencia es la forma de la sombra. Con el elipsoide se añade el achatamiento, que ODSS no tiene en cuenta en la sombra.
- Ninguno de los dos corrige el tiempo que tarda la luz ni la refracción de la atmósfera.

## Configuración

Ejecución `7aac5068ceea`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Referencia | GMAT R2026a |
| Referencia (SHA-256) | `0d673cc42faaef76` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Inicio | 2025-03-01T00:00:00+00:00 |
| Integrador | DOP853, con tolerancia relativa de 1e-10 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
