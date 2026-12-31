# Energía por órbita

Energía generada, consumida y almacenada en cada órbita. Las órbitas se cuentan desde la posición inicial del satélite.

## Resultado

| Caso | Criterio | Medido | Límite | Resultado |
| --- | --- | --- | --- | --- |
| REQ-EPS-002 | Error máximo de conservación por órbita, respecto a lo generado | 4,7 × 10⁻¹² % | 0,10 % | ✔ Cumple |

## Métricas

| Órbita | Duración [min] | Generada [Wh] | Consumida [Wh] | Perdida [Wh] | Descartada [Wh] | No cubierta [Wh] | Carga final [%] | Carga mínima [%] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 92,4 | 6,849 | 6,325 | 0,263 | 0,000 | 0,000 | 80,6 | 78,9 |
| 2 | 92,4 | 6,483 | 5,376 | 0,266 | 0,000 | 0,000 | 82,6 | 77,5 |
| 3 | 92,4 | 6,773 | 3,851 | 0,300 | 0,000 | 0,000 | 88,7 | 82,6 |
| 4 (parcial) | 0,7 | 0,130 | 0,031 | 0,005 | 0,000 | 0,000 | 88,9 | 88,7 |
| **Total** | 278,0 | 20,235 | 15,583 | 0,834 | 0,000 | 0,000 | 88,9 | 77,5 |

![Potencia generada y consumida](energia_potencia.svg)

![Estado de carga de la batería](energia_carga.svg)

## Modelo

- Cada panel genera según su ángulo de incidencia, su distancia al Sol y la sombra cilíndrica de la Tierra.
- La generación alimenta primero las cargas. Solo la diferencia pasa por la batería, con sus pérdidas de carga y descarga.
- Con la batería llena, el excedente se descarta. En su carga mínima, la demanda restante queda sin cubrir.

## Supuestos y límites

- La eficiencia de los paneles y de la batería es constante: no depende de la temperatura, de la corriente ni del envejecimiento.
- Los paneles no se dan sombra entre ellos.
- El consumo es el del modo de operación. El del actuador magnético no se calcula aparte.
- El consumo incluye la demanda que no se cubrió.

## Configuración

Ejecución `3fe3e453689d`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| Escenario (SHA-256) | `aaae433d945c5d4d` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| Inicio | 2025-03-01T00:00:00+00:00 |
| Duración | 16680 s |
| Intervalo | 10 s |
| Capacidad de la batería | 43 Wh |
| Carga inicial y mínima | 80; 30 % |
| Eficiencia de carga y descarga | 0,95; 0,95 |
| Paneles | normal (1; 0; 0), 0,021 m², eficiencia 0,27; normal (-1; 0; 0), 0,021 m², eficiencia 0,27; normal (0; 1; 0), 0,021 m², eficiencia 0,27; normal (0; -1; 0), 0,021 m², eficiencia 0,27 |
| Consumo por modo | reposo, 2,5 W; carga_util, 6 W; transmision, 9 W |
| Semilla | 0 |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
