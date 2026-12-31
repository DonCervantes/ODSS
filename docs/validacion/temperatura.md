# Temperatura de los nodos

Temperatura de cada nodo durante la simulación, con los periodos en que sale de los límites que indica el escenario.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| REQ-THM-002 | Exceso máximo de «paneles» fuera de sus límites (-40 a 85) | 0 K | 0 K | ✔ Cumple |
| REQ-THM-002 | Exceso máximo de «estructura» fuera de sus límites (-30 a 85) | 0 K | 0 K | ✔ Cumple |
| REQ-THM-002 | Exceso máximo de «bateria» fuera de sus límites (0 a 45) | 3,9 K | 0 K | ✘ No cumple |

## Violaciones

| Nodo | Límite | Inicio [h] | Duración [min] | Peor temperatura [°C] | Exceso [K] |
| --- | --- | --- | --- | --- | --- |
| bateria | mínimo | 4,24 | 26,5 | -1,0 | 1,0 |
| bateria | mínimo | 5,64 | 42,7 | -2,5 | 2,5 |
| bateria | mínimo | 7,13 | 50,1 | -3,2 | 3,2 |
| bateria | mínimo | 8,61 | 38,5 (sin terminar) | -3,9 | 3,9 |

## Métricas

| Nodo | Límites [°C] | Mínima [°C] | Media [°C] | Máxima [°C] | Fuera de límites [min] | Fuera de límites [% del tiempo] |
| --- | --- | --- | --- | --- | --- | --- |
| paneles | -40 a 85 | -21,1 | -1,6 | 22,7 | 0,0 | 0,0 |
| estructura | -30 a 85 | -7,8 | 2,6 | 21,0 | 0,0 | 0,0 |
| bateria | 0 a 45 | -3,9 | 4,5 | 21,2 | 157,7 | 28,4 |

![Temperatura de «paneles»](temperatura_1.svg)

![Temperatura de «estructura»](temperatura_2.svg)

![Temperatura de «bateria»](temperatura_3.svg)

## Modelo

- Cada nodo tiene una sola temperatura. Recibe calor del Sol, del albedo y del infrarrojo de la Tierra, de su interior y de los nodos vecinos, y radia al espacio.
- Las violaciones se buscan en las temperaturas guardadas. Su inicio y su final se interpolan linealmente entre dos salidas.

## Supuestos y límites

- Una violación más corta que el tiempo entre salidas puede no aparecer.
- Los límites no cambian la simulación: al salir de ellos no se enciende un calentador ni se apaga ningún equipo.
- El albedo y el infrarrojo de la Tierra son iguales en toda su superficie.
- El calor interno y las conductancias son constantes.
- Las superficies no se dan sombra entre ellas.

## Configuración

Ejecución `fc73f0e6dcc7`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Escenario (SHA-256) | `5b13eabfc6b69e52` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Inicio | 2025-03-01T00:00:00+00:00 |
| Duración | 33300 s |
| Intervalo | 10 s |
| Tiempo entre salidas | 60 s |
| Nodos | paneles, 700 J/K, inicio a 20 °C, calor interno 0 W; estructura, 2640 J/K, inicio a 20 °C, calor interno 2,3 W; bateria, 260 J/K, inicio a 20 °C, calor interno 0,2 W |
| Conductancias | paneles a estructura, 1 W/K; estructura a bateria, 0,2 W/K |
| Semilla | 0 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
