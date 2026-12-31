# Enlace de radio por pase

Calidad de la señal que recibe cada estación durante los pases del satélite. El margen es lo que sobra de Eb/N0 respecto a lo que necesita el receptor.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| REQ-COM-001 | Eb/N0 que falta en el peor instante de los pases sobre «Ciudad Universitaria» | 0 dB | 0 dB | ✔ Cumple |
| REQ-COM-001 | Eb/N0 que falta en el peor instante de los pases sobre «Svalbard» | 0 dB | 0 dB | ✔ Cumple |

## Métricas

| Estación | Inicio (UTC) | Duración [min] | Elevación máxima [°] | Distancia menor y mayor [km] | C/N0 peor y mejor [dBHz] | Eb/N0 peor y mejor [dB] | Margen peor [dB] |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Ciudad Universitaria | 2025-03-01 03:11:49 | 5,8 | 22,4 | 1111 y 1699 | 60,7 y 64,4 | 20,9 y 24,6 | 8,9 |
| Ciudad Universitaria | 2025-03-01 04:47:03 | 2,3 | 11,2 | 1617 y 1695 | 60,8 y 61,2 | 20,9 y 21,3 | 8,9 |
| Ciudad Universitaria | 2025-03-01 16:23:57 | 7,0 | 47,8 | 647 y 1686 | 60,8 y 69,1 | 21,0 y 29,3 | 9,0 |
| Svalbard | 2025-03-01 00:20:56 | 2,1 | 5,5 | 2070 y 2117 | 58,8 y 59,0 | 19,0 y 19,2 | 7,0 |
| Svalbard | 2025-03-01 05:07:22 | 4,2 | 7,4 | 1917 y 2117 | 58,8 y 59,7 | 19,0 y 19,9 | 7,0 |
| Svalbard | 2025-03-01 06:41:16 | 7,0 | 14,1 | 1482 y 2117 | 58,8 y 61,9 | 19,0 y 22,1 | 7,0 |
| Svalbard | 2025-03-01 08:15:15 | 8,5 | 27,5 | 989 y 2117 | 58,8 y 65,4 | 19,0 y 25,6 | 7,0 |
| Svalbard | 2025-03-01 09:49:11 | 9,2 | 58,0 | 596 y 2117 | 58,8 y 69,8 | 19,0 y 30,0 | 7,0 |
| Svalbard | 2025-03-01 11:22:59 | 9,2 | 73,3 | 534 y 2117 | 58,8 y 70,8 | 19,0 y 31,0 | 7,0 |
| Svalbard | 2025-03-01 12:56:35 | 9,0 | 47,5 | 676 y 2117 | 58,8 y 68,7 | 19,0 y 28,9 | 7,0 |
| Svalbard | 2025-03-01 14:29:56 | 9,0 | 42,2 | 734 y 2115 | 58,8 y 68,0 | 19,0 y 28,2 | 7,0 |
| Svalbard | 2025-03-01 16:03:12 | 9,1 | 51,2 | 644 y 2113 | 58,8 y 69,2 | 19,0 y 29,3 | 7,0 |
| Svalbard | 2025-03-01 17:36:40 | 9,3 | 83,8 | 517 y 2115 | 58,8 y 71,1 | 19,0 y 31,3 | 7,0 |
| Svalbard | 2025-03-01 19:10:39 | 9,1 | 48,4 | 668 y 2115 | 58,8 y 68,8 | 19,0 y 29,0 | 7,0 |
| Svalbard | 2025-03-01 20:45:28 | 8,3 | 23,5 | 1104 y 2116 | 58,8 y 64,5 | 19,0 y 24,7 | 7,0 |
| Svalbard | 2025-03-01 22:21:16 | 6,5 | 12,2 | 1594 y 2116 | 58,8 y 61,3 | 19,0 y 21,5 | 7,0 |
| Svalbard | 2025-03-01 23:58:16 | 1,7 (incompleto) | 6,4 | 1999 y 2116 | 58,8 y 59,3 | 19,0 y 19,5 | 7,0 |

![Eb/N0 en cada pase sobre «Ciudad Universitaria»](enlace_1.svg)

![Eb/N0 en cada pase sobre «Svalbard»](enlace_2.svg)

## Modelo

- Los pases se calculan con la posición de la estación sobre el elipsoide WGS84 y con su elevación mínima.
- C/N0 = EIRP - pérdida en espacio libre - otras pérdidas + G/T - k, en decibelios. Eb/N0 descuenta la tasa de bits.
- El peor instante de un pase es su inicio o su fin, con el satélite más lejos. El mejor es el de elevación máxima.

## Supuestos y límites

- La antena del satélite radia igual en todas las direcciones: el enlace no depende de la actitud.
- Las otras pérdidas y la temperatura de ruido son iguales en todo el pase, aunque en la realidad aumentan cerca del horizonte.
- No se incluyen la refracción, el efecto Doppler ni las interferencias.

## Configuración

Ejecución `1c0f7f43e987`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Escenario (SHA-256) | `faba131adb13b56d` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Inicio | 2025-03-01T00:00:00+00:00 |
| Duración | 86400 s |
| Tiempo entre salidas | 60 s |
| Frecuencia | 437 MHz |
| EIRP | -1 dBW |
| Tasa de bits | 9600 bit/s |
| Otras pérdidas | 5 dB |
| Eb/N0 requerido | 12 dB |
| Estaciones | Ciudad Universitaria, 19,33; -99,18 °, 2280 m, elevación mínima 10 °, G/T -12 dB/K; Svalbard, 78,23; 15,39 °, 450 m, elevación mínima 5 °, G/T -12 dB/K |
| Semilla | 0 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
