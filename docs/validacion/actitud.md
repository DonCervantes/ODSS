# Validación de la actitud

Compara la rotación del satélite en ODSS con Basilisk (bsk 2.13.0), un simulador independiente, en tres casos: rotación libre, momento magnético constante y frenado con el control B-dot.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| VAL-ACT-01 | Velocidad angular al cabo de 2 órbitas de frenado | 0,12 °/s | 0,50 °/s | ✔ Cumple |
| VAL-ACT-02 | Error máximo de actitud en 1 órbita de frenado | 0,017 ° | 0,10 ° | ✔ Cumple |

## Métricas

| Caso | Actitud, RMS [°] | Actitud, percentil 95 [°] | Actitud, máximo [°] | Giro, máximo [°/s] | Posición, máximo [m] |
| --- | --- | --- | --- | --- | --- |
| Rotación libre, 1 órbita | 4,4 × 10⁻⁶ | 9,1 × 10⁻⁶ | 1,0 × 10⁻⁵ | 2,7 × 10⁻⁷ | 2,0 × 10⁻⁶ |
| Momento constante, 1 órbita | 0,00020 | 0,00046 | 0,00058 | 9,2 × 10⁻⁵ | 2,1 × 10⁻⁶ |
| Frenado B-dot, 1 órbita | 0,0089 | 0,015 | 0,017 | 7,5 × 10⁻⁵ | 1,5 × 10⁻⁶ |
| Frenado B-dot, 2 órbitas | 0,027 | 0,061 | 0,066 | 0,00013 | 3,3 × 10⁻⁶ |

![Diferencia de actitud entre ODSS y Basilisk](actitud_error.svg)

![Velocidad angular durante el frenado B-dot](actitud_frenado.svg)

## Modelo

- Cuerpo rígido con cinemática de cuaterniones y ecuación de Euler. Basilisk usa parámetros de Rodrigues modificados.
- Gravedad central, sin J2 ni otras perturbaciones.
- Campo magnético de un dipolo inclinado que gira con la Tierra (IGRF-14, época 2025).
- Actuador magnético ideal, con límite en la magnitud del momento.
- Control B-dot con diferencias finitas, programado por separado en cada simulador.

## Supuestos y límites

- Los dos simuladores usan el mismo dipolo. La comparación valida la implementación, no la aproximación del campo.
- De ODSS se toman las condiciones iniciales, los coeficientes del dipolo y la orientación terrestre, ya comparada con Orekit.
- El magnetómetro no tiene ruido ni mide el campo del propio actuador.
- La inercia y el momento máximo son los de un 3U típico, no los de un satélite concreto.
- Los errores se miden cada 60 s.

## Configuración

Ejecución `81c7ef4b46d4`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Escenario (SHA-256) | `15a7dc72f6425651` |
| Referencia | Basilisk (bsk 2.13.0) |
| Referencia (SHA-256) | `f0413c5e534d33ee` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Inicio | 2025-03-01T00:00:00+00:00 |
| Altitud | 400 km |
| Inclinación | 51,6° |
| Inercia, por filas | 0,041; 0; 0; 0; 0,042; 0; 0; 0; 0,0067 kg·m² |
| Velocidad angular inicial | 4; 8; 4,5 °/s |
| Ganancia de B-dot | 50000 A·m²·s/T |
| Momento máximo | 0,2 A·m² |
| Momento constante | 0,02; -0,03; 0,01 A·m² |
| Intervalo de control | 1 s |
| Integrador del frenado | `RK4(step=0.5)` |
| Semilla | 0 (no interviene ningún proceso aleatorio) |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
