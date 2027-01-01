# Sensibilidad a los datos supuestos

Cuánto cambian los resultados de `mision_400km.toml` al variar cada dato supuesto entre los extremos de su intervalo, con los demás en su valor nominal.

## Resultados nominales

| Resultado | Valor nominal |
| --- | --- |
| Energía sobrante por órbita [Wh] | 2,97 |
| Mayor descarga de la batería [%] | 3,5 |
| Temperatura mínima de la batería [°C] | -4,0 |
| Temperatura máxima de los paneles [°C] | 9,7 |
| Pérdida de altitud [m/día] | 336 |
| Margen del enlace en el peor instante [dB] | 10,3 |

## Datos e intervalos

| Dato | Nominal | Intervalo | Origen del intervalo |
| --- | --- | --- | --- |
| Nodo ascendente de la órbita [°] | 30 | 0 a 315 | Todos los posibles. Equivale a cambiar la hora de lanzamiento. |
| Arrastre, como área equivalente [m²] | 0,039 | 0,013 a 0,117 | De un tercio al triple, sobre todo por la actividad solar. |
| Velocidad de giro [°/s] | 0,548 | 0,25 a 1 | Supuesto: alrededor de la mitad y el doble. |
| Eficiencia de los paneles | 0,27 | 0,24 a 0,3 | Supuesto. El máximo es el de la celda, sin otras pérdidas. |
| Consumo, que también es calor interno [W] | 2,5 | 2 a 3 | Supuesto: ±20 %. |
| Capacidad de la batería [Wh] | 43 | 34,4 a 51,6 | Supuesto: ±20 %. |
| Eficiencia de carga y de descarga | 0,95 | 0,9 a 0,99 | Supuesto. |
| Absortividad exterior | 0,7 | 0,6 a 0,8 | Supuesto: ±0,10. |
| Emisividad exterior | 0,85 | 0,8 a 0,9 | Supuesto: ±0,05. |
| Conductancia entre paneles y estructura [W/K] | 1 | 0,5 a 2 | Supuesto: la mitad y el doble. |
| Conductancia entre estructura y batería [W/K] | 0,2 | 0,1 a 0,4 | Supuesto: la mitad y el doble. |
| Capacidad térmica, en los paneles [J/K] | 700 | 560 a 840 | Supuesto: ±20 %. |
| Albedo de la Tierra | 0,29 | 0,25 a 0,35 | Guía GD-AP-2301 de la NASA. |
| Infrarrojo de la Tierra [W/m²] | 240 | 214 a 267 | Guía GD-AP-2301 de la NASA, tabla 1. |
| Potencia de transmisión [W] | 1 | 0,5 a 2 | Supuesto: la mitad y el doble. |
| Ganancia de la antena del satélite [dBi] | 0 | -5 a 2 | Supuesto, según hacia dónde apunte. |
| Pérdida entre el transmisor y la antena [dB] | 1 | 0,5 a 2 | Supuesto: la mitad y el doble. |
| Otras pérdidas del enlace [dB] | 5 | 3 a 8 | Supuesto. |
| G/T de la estación [dB/K] | -12 | -17 a -8 | Supuesto, según la antena y el ruido local. |
| Eb/N0 requerido [dB] | 12 | 10 a 14 | Supuesto: ±2 dB. |

## Métricas

| Dato | Energía sobrante por órbita [Wh] | Mayor descarga de la batería [%] | Temperatura mínima de la batería [°C] | Temperatura máxima de los paneles [°C] | Pérdida de altitud [m/día] | Margen del enlace en el peor instante [dB] |
| --- | --- | --- | --- | --- | --- | --- |
| Nodo ascendente de la órbita | 2,83 … 3,86 | 2,8 … 3,7 | -4,5 … -0,7 | 8,6 … 10,0 | — | — |
| Arrastre, como área equivalente | — | 3,5 → 3,6 | — | — | 112 → 1013 | — |
| Velocidad de giro | 2,99 → 2,98 | 3,5 → 3,6 | -4,3 → -4,0 | 11,5 → 8,4 | — | — |
| Eficiencia de los paneles | 2,21 → 3,73 | — | — | — | — | — |
| Consumo, que también es calor interno | 3,74 → 2,20 | 2,8 → 4,3 | -5,4 → -2,6 | 8,9 → 10,5 | — | — |
| Capacidad de la batería | — | 4,4 → 3,0 | — | — | — | — |
| Eficiencia de carga y de descarga | — | 3,7 → 3,4 | — | — | — | — |
| Absortividad exterior | — | — | -10,3 → 1,8 | 1,3 → 17,5 | — | — |
| Emisividad exterior | — | — | -1,0 → -6,8 | 12,8 → 6,8 | — | — |
| Conductancia entre paneles y estructura | — | — | -1,5 → -5,5 | 13,1 → 6,9 | — | — |
| Conductancia entre estructura y batería | — | — | -1,8 → -5,7 | 9,7 → 9,6 | — | — |
| Capacidad térmica, en los paneles | — | — | -5,5 → -3,1 | 10,9 → 8,8 | — | — |
| Albedo de la Tierra | — | — | -4,9 → -2,8 | 8,3 → 11,8 | — | — |
| Infrarrojo de la Tierra | — | — | -6,0 → -2,0 | 7,8 → 11,7 | — | — |
| Potencia de transmisión | — | — | — | — | — | 7,3 → 13,4 |
| Ganancia de la antena del satélite | — | — | — | — | — | 5,3 → 12,3 |
| Pérdida entre el transmisor y la antena | — | — | — | — | — | 10,8 → 9,3 |
| Otras pérdidas del enlace | — | — | — | — | — | 12,3 → 7,3 |
| G/T de la estación | — | — | — | — | — | 5,3 → 14,3 |
| Eb/N0 requerido | — | — | — | — | — | 12,3 → 8,3 |

![Energía sobrante por órbita](sensibilidad_energy.svg)

![Mayor descarga de la batería](sensibilidad_discharge.svg)

![Temperatura mínima de la batería](sensibilidad_battery.svg)

![Temperatura máxima de los paneles](sensibilidad_panels.svg)

![Margen del enlace en el peor instante](sensibilidad_margin.svg)

## Modelo

- `a → b` es el resultado con el valor menor y con el valor mayor del dato. En el nodo, `a … b` son el mínimo y el máximo de los ocho valores. Una raya indica que el resultado no cambia con los decimales de la tabla.
- En las gráficas, la línea vertical es el resultado nominal. Solo aparecen los datos que cambian el resultado, de mayor a menor efecto.
- Cada caso repite la simulación completa, salvo los del enlace, que solo cambian su balance.
- La energía sobrante es la generada menos la consumida. La descarga es la mayor caída de la carga desde un máximo anterior: no depende de la carga inicial, salvo que la batería se llene.
- Las temperaturas son las de la segunda mitad de la simulación.
- La capacidad térmica de los demás nodos cambia en la misma proporción que la de los paneles.
- La densidad, el área y el coeficiente de arrastre se multiplican, así que un cambio de cualquiera equivale a uno del área.

## Supuestos y límites

- Casi todos los intervalos son supuestos. El orden de los datos depende de ellos: conviene ajustarlos a cada satélite.
- Varía un dato cada vez. Varios cambios a la vez pueden sumarse, y el caso más desfavorable puede ser peor que cualquiera de los mostrados.
- La absortividad y la eficiencia de los paneles varían por separado. En una celda real, la luz que se convierte en electricidad no la calienta.
- Los resultados valen para esta órbita y esta fecha.
- No incluye los errores de los propios modelos, como el arrastre con área constante.

## Configuración

Ejecución `d1ef4356f7e0`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| mision_400km.toml (SHA-256) | `f362e1b68f20f9ec` |
| Datos e intervalos (SHA-256) | `bd8dd5ee4cd43e95` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
