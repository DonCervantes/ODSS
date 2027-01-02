# Órbita frente a Orekit

Compara la órbita de ODSS con la de Orekit, una biblioteca de dinámica orbital independiente, durante 24 horas y con las mismas fuerzas.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| VAL-ORB-01 | Mayor diferencia de posición en 24 h, J2 | 0,0049 m | 1,0 m | ✔ Cumple |
| VAL-ORB-01 | Mayor diferencia de posición en 24 h, gravedad de grado 20 | 0,0050 m | 1,0 m | ✔ Cumple |
| VAL-ORB-01 | Mayor diferencia de posición en 24 h, J2 + arrastre | 0,0042 m | 1,0 m | ✔ Cumple |
| VAL-ORB-01 | Mayor diferencia de posición en 24 h, J2 + arrastre con NRLMSISE-00 | 0,014 m | 1,0 m | ✔ Cumple |
| VAL-ORB-01 | Mayor diferencia de posición en 24 h, J2 + arrastre + presión solar + Sol + Luna | 0,0096 m | 1,0 m | ✔ Cumple |

## Métricas

| Fuerzas | Órbita | Posición, RMS [mm] | Posición, máximo [mm] | Velocidad, máximo [mm/s] |
| --- | --- | --- | --- | --- |
| J2 | 400 km, 51,6° | 3,4 | 4,9 | 0,0056 |
| J2 | 500 km, heliosíncrona | 0,61 | 0,93 | 0,0010 |
| J2 | 600 km, 10° | 1,3 | 1,8 | 0,0020 |
| gravedad de grado 20 | 400 km, 51,6° | 3,4 | 5,0 | 0,0056 |
| gravedad de grado 20 | 500 km, heliosíncrona | 0,60 | 0,91 | 0,0010 |
| gravedad de grado 20 | 600 km, 10° | 1,2 | 1,8 | 0,0020 |
| J2 + arrastre | 400 km, 51,6° | 2,9 | 4,2 | 0,0048 |
| J2 + arrastre | 500 km, heliosíncrona | 0,69 | 1,1 | 0,0012 |
| J2 + arrastre | 600 km, 10° | 1,3 | 1,8 | 0,0020 |
| J2 + arrastre con NRLMSISE-00 | 400 km, 51,6° | 7,6 | 14 | 0,015 |
| J2 + arrastre con NRLMSISE-00 | 500 km, heliosíncrona | 3,3 | 7,0 | 0,0079 |
| J2 + arrastre con NRLMSISE-00 | 600 km, 10° | 0,62 | 1,1 | 0,0012 |
| J2 + arrastre + presión solar + Sol + Luna | 400 km, 51,6° | 5,9 | 9,6 | 0,011 |
| J2 + arrastre + presión solar + Sol + Luna | 500 km, heliosíncrona | 0,53 | 0,89 | 0,00086 |
| J2 + arrastre + presión solar + Sol + Luna | 600 km, 10° | 2,0 | 4,7 | 0,0049 |

![Diferencia de posición entre ODSS y Orekit, con J2 + arrastre + presión solar + Sol + Luna](orekit_posicion.svg)

## Modelo

- ODSS integra con DOP853, una tolerancia relativa de 1e-10 e intervalos de 60 s. Orekit, con DOP853 y una tolerancia relativa de 1e-14.
- La gravedad de grado 20 incluye J2. Los demás casos solo tienen J2.
- La atmósfera exponencial es de una sola capa, la de la altitud inicial, porque Orekit solo admite una. NRLMSISE-00 usa un flujo F10.7 de 157 sfu, una media de 174 sfu y un Ap de 17.
- La sombra que interrumpe la presión solar es cilíndrica en los dos. Ahí Orekit usa pasos de 10 s como máximo: con pasos más largos resuelve mal las entradas y salidas.
- Las órbitas empiezan circulares. Se compara un estado por hora.

## Supuestos y límites

- Los dos programas usan las mismas constantes, los mismos coeficientes de la gravedad, la misma orientación terrestre y las mismas posiciones del Sol y la Luna. La comparación prueba las fuerzas y la integración, no esos datos.
- Coincidir con Orekit muestra que las ecuaciones están bien programadas, no cuánto se acercan a la realidad. Eso se mide con los [satélites reales](reales.md).

## Configuración

Ejecución `76427e4090ec`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Referencia | orekit-jpype 13.1.9.1 |
| `orekit_j2_orbits.json` (SHA-256) | `579dc9582b748ef6` |
| `orekit_gravity_orbits.json` (SHA-256) | `da5c5f0cd414acc9` |
| `orekit_drag_orbits.json` (SHA-256) | `d13e7222198e0dde` |
| `orekit_nrlmsise_orbits.json` (SHA-256) | `84e5a7150035b9ff` |
| `orekit_full_orbits.json` (SHA-256) | `d11fe6b529e8b4b7` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Inicio | 2025-03-01T00:00:00+00:00 |
| Masa | 4 kg |
| Área | 0,03 m² |
| Coeficientes de arrastre y de presión solar | 2,2; 1,5 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
