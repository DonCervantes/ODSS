# Órbitas de referencia

El mismo CubeSat 3U durante un día en las tres órbitas de referencia, con todos los subsistemas. Cada columna es un escenario: `mision_400km.toml`, `mision_500km.toml` y `mision_600km.toml`.

## Métricas

| Magnitud | 400 km, 51,6° | 500 km, 97,4° | 600 km, 10° |
| --- | --- | --- | --- |
| Duración de la órbita [min] | 92,4 | 94,5 | 96,4 |
| Tiempo en sombra por órbita [min] | 34,7 | 31,5 | 34,8 |
| Energía generada por órbita [Wh] | 6,82 | 7,49 | 7,30 |
| Energía consumida por órbita [Wh] | 3,85 | 3,94 | 4,02 |
| Carga mínima de la batería [%] | 79,8 | 78,4 | 80,0 |
| Temperatura de los paneles [°C] | -21,2 a 9,7 | -21,1 a 7,8 | -22,8 a 8,5 |
| Temperatura de la batería [°C] | -4,0 a 2,0 | -3,6 a 2,2 | -5,3 a 1,2 |
| Pases sobre Ciudad Universitaria | 3 | 3 | 5 |
| Tiempo total de pases [min] | 14,6 | 15,1 | 31,2 |
| Margen del enlace en el peor instante [dB] | 10,3 | 8,9 | 7,8 |

## Modelo

- Órbita con J2, arrastre, presión solar y gravedad del Sol y la Luna. Rotación libre, paneles y batería, tres nodos térmicos y enlace de bajada.
- La energía y el tiempo en sombra son promedios de las órbitas completas.
- Las temperaturas son las de las últimas 12 horas, cuando ya no influye la temperatura inicial.

## Supuestos y límites

- Los valores del satélite son típicos de un 3U, no los de uno concreto.
- El consumo es constante, 2,5 W, y no aumenta al transmitir.
- Un solo día: la sombra y las horas de los pases cambian durante el año.

## Configuración

Ejecución `74af2e72600a`, calculada a partir de esta tabla:

| Parámetro | Valor |
| --- | --- |
| mision_400km.toml (SHA-256) | `f362e1b68f20f9ec` |
| mision_500km.toml (SHA-256) | `6924bb2a4145c4b7` |
| mision_600km.toml (SHA-256) | `213eb71eb373abdb` |
| Orientación terrestre (SHA-256) | `ddb63fb46db6b82b` |
| ODSS | 0.1.0.dev0 |
| Python | 3.11.9 |
| NumPy | 2.4.6 |
| SciPy | 1.17.1 |
