# Cálculos manuales

Compara ODSS con cuatro cálculos que se pueden repetir con una calculadora: la duración de la sombra, la energía de un panel, la temperatura de una placa y la pérdida de una señal de radio.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| VAL-ORB-03 | Mayor diferencia en la duración de la sombra | 0,00086 s | 1,0 s | ✔ Cumple |
| VAL-EPS-01 | Mayor diferencia en la energía de una órbita | 0,048 % | 1,0 % | ✔ Cumple |
| VAL-THM-01 | Mayor diferencia en la temperatura de equilibrio | 0,053 K | 1,0 K | ✔ Cumple |
| VAL-COM-01 | Mayor diferencia en la pérdida en espacio libre | 1,7 × 10⁻⁵ dB | 0,010 dB | ✔ Cumple |

## Métricas

| Caso | Condiciones | Cálculo manual | ODSS | Diferencia |
| --- | --- | --- | --- | --- |
| VAL-ORB-03 | β = 0° | 2166,5 s | 2166,5 s | 0,00080 s |
| VAL-ORB-03 | β = 15° | 2144 s | 2144 s | 0,00086 s |
| VAL-ORB-03 | β = 30° | 2067 s | 2067 s | 3,3 × 10⁻⁵ s |
| VAL-ORB-03 | β = 45° | 1894,5 s | 1894,5 s | 0,00077 s |
| VAL-ORB-03 | β = 60° | 1462,4 s | 1462,4 s | 0,00078 s |
| VAL-ORB-03 | β = 70° | 255,88 s | 255,88 s | 0,00054 s |
| VAL-ORB-03 | β = 75° | 0 s | 0 s | 0 s |
| VAL-EPS-01 | β = 0°, incidencia de 0° | 28,17 kJ | 28,171 kJ | 0,0050 % |
| VAL-EPS-01 | β = 40°, incidencia de 0° | 29,822 kJ | 29,823 kJ | 0,0044 % |
| VAL-EPS-01 | β = 80°, incidencia de 0° | 46,188 kJ | 46,193 kJ | 0,011 % |
| VAL-EPS-01 | β = 80°, incidencia de 60° | 23,094 kJ | 23,105 kJ | 0,048 % |
| VAL-THM-01 | Incidencia de 0°, desde 150 K | 334,58 K | 334,58 K | 0,0080 K |
| VAL-THM-01 | Incidencia de 0°, desde 400 K | 334,58 K | 334,58 K | 0,0080 K |
| VAL-THM-01 | Incidencia de 60°, desde 150 K | 285,35 K | 285,41 K | 0,053 K |
| VAL-THM-01 | Incidencia de 180°, desde 150 K | 275,82 K | 275,82 K | 0,0062 K |
| VAL-COM-01 | 145,9 MHz, 500 km | 129,71 dB | 129,71 dB | 1,7 × 10⁻⁵ dB |
| VAL-COM-01 | 437 MHz, 500 km | 139,24 dB | 139,24 dB | 1,7 × 10⁻⁵ dB |
| VAL-COM-01 | 437 MHz, 2000 km | 151,28 dB | 151,28 dB | 1,7 × 10⁻⁵ dB |
| VAL-COM-01 | 2245 MHz, 2000 km | 165,49 dB | 165,49 dB | 1,7 × 10⁻⁵ dB |
| VAL-COM-01 | 8200 MHz, 2000 km | 176,74 dB | 176,74 dB | 1,7 × 10⁻⁵ dB |

![Duración de la sombra en una órbita de 400 km](manuales_sombra.svg)

## Modelo

- Sombra: $\frac{P}{\pi} \arccos \frac{\sqrt{1 - (R/a)^2}}{\cos \beta}$. $P$ es el periodo, $R$ el radio de la Tierra y $a$ el de la órbita. Si la fracción es mayor que 1, no hay sombra.
- Energía: $\eta A G \cos \theta \, t$. $\eta$ es la eficiencia del panel, $A$ su área, $G$ la irradiancia, $\theta$ el ángulo de incidencia y $t$ el tiempo al Sol, que sale de la fórmula anterior.
- Temperatura: $\left( \frac{\alpha A G \cos \theta + Q}{\sigma A (\varepsilon_1 + \varepsilon_2)} \right)^{1/4}$. El calor que absorbe la cara iluminada, más el interno $Q$, es igual al que radian las dos caras.
- Pérdida en espacio libre: $20 \log_{10} d + 20 \log_{10} f + 32{,}4478$, con la distancia $d$ en km y la frecuencia $f$ en MHz.

## Supuestos y límites

- La órbita es circular y no tiene perturbaciones. El satélite no gira.
- El cálculo manual supone que el Sol no se mueve. En ODSS se mueve 0,06° por órbita, salvo en el caso de la sombra, donde también está fijo.
- La placa está siempre al Sol, con β = 80°, y no recibe calor de la Tierra.
- Un cálculo manual comprueba que la ecuación está bien programada, no que el modelo represente a un satélite real.

## Configuración

Ejecución `120c5155c8fa`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Altitud | 400 km |
| Irradiancia | 1361 / 0,9909² W/m², la del 1 de marzo de 2025 |
| Panel | 0,02 m², eficiencia de 30 % |
| Placa | 0,05 m² por cara, 60 J/K y calor interno de 3 W |
| Absortividad y emisividad de la cara 1 | 0,7; 0,85 |
| Absortividad y emisividad de la cara 2 | 0,3; 0,6 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
