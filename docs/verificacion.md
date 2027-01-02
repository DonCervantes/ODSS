# Verificación y validación

**Estado:** borrador para la revisión del asesor (T-7.7). Falta completar lo que indica la [sección 9](#9-pendientes).

Este documento reúne el plan, los casos y los resultados que respaldan a ODSS. Sigue la estructura de NASA-STD-7009B, *Standard for Models and Simulations* (2024), adaptada a una tesis. No es una certificación de la NASA.

En resumen:

- **Cumplen todos los casos de validación que tienen límite.** ODSS se comparó con Orekit, SGP4, GMAT y Basilisk, y con soluciones analíticas.
- **La meta de velocidad se cumple con los modelos por defecto.** Una órbita tarda como máximo 6,3 s. Con los modelos más detallados, que son opcionales, y el control B-dot cada segundo, tarda 14 s y no se cumple.
- **Solo la órbita se ha comparado con satélites reales:** 69 CubeSats, durante un día. Con solo J2, el plano orbital se aparta hasta 0,7 km y la posición hasta 17 km. Con la gravedad hasta grado 20, hasta 0,3 km y 14 km. Si además se usa la atmósfera NRLMSISE-00, la posición se aparta hasta 11 km.
- **La actitud, la energía, la temperatura y el enlace no se han comparado con datos reales.** Sus referencias son otros programas o cálculos, casi siempre con las mismas hipótesis físicas. Muestran que los modelos están bien programados, no cuánto se acercan a la realidad.
- **Falta una revisión independiente.**
- **Los resultados dependen de datos supuestos.** El [análisis de sensibilidad](validacion/sensibilidad.md) muestra cuáles importan más.

## 1. Uso previsto

ODSS sirve para comparar opciones de diseño de un CubeSat en las primeras fases de una misión, y para la enseñanza: órbita, rotación, energía, temperatura y enlace de radio en órbita baja.

No debe usarse para operar un satélite, evitar colisiones, predecir una reentrada ni aceptar equipos de vuelo.

**Criticidad.** La norma la estima con la consecuencia de una decisión equivocada y con cuánto influyen en ella los resultados. Aquí los resultados son académicos y la consecuencia es insignificante, el nivel más bajo, así que no exige aplicar la norma completa. Si se usa para decidir sobre un satélite real, hay que repetir esta evaluación.

## 2. Modelo y límites

Las [especificaciones](especificaciones.md) describen las ecuaciones (sección 6), las constantes con su fuente (4.4), las unidades y los marcos de referencia (4.3) y la arquitectura (5). Estas son las simplificaciones que más limitan los resultados:

| Simplificación | Consecuencia |
| --- | --- |
| Por defecto, la gravedad terrestre solo incluye J2. | El plano orbital se aparta entre 0,1 y 0,5 km por día de SGP4, y hasta 0,7 km de los satélites reales. Con `grado_gravedad = 20` baja a unos 20 m en la mayoría. No se incluyen las mareas. |
| Por defecto, la densidad de la atmósfera solo depende de la altitud. | No sigue la actividad solar, que la cambia varias veces a estas altitudes. Con `modelo = "nrlmsise00"` sí la sigue, pero hay que indicar esa actividad, que es constante durante la simulación y no se conoce de antemano. Es la mayor incertidumbre de la órbita a largo plazo. |
| La sombra es un cilindro con el radio ecuatorial. | Dura hasta 21 s de más por órbita. El tiempo al Sol baja alrededor de 0,5 %. |
| El campo magnético es un dipolo. | Difiere del IGRF completo 25 % en promedio y hasta 67 %. Cambia el tiempo de frenado. |
| La rotación no incluye el gradiente de gravedad, el arrastre ni la presión solar. | La actitud sin control solo es fiable a corto plazo. |
| El arrastre y la presión solar usan un área constante. | No dependen de la orientación. |
| Las temperaturas son de unos pocos nodos. | No hay diferencias dentro de una misma pieza. |
| El albedo y el infrarrojo de la Tierra son promedios globales. | No siguen las nubes, el terreno ni la estación del año. |
| El enlace no incluye refracción ni lluvia. | Estas pérdidas se suman a mano en `otras_perdidas_db`. |
| La orientación terrestre incluida cubre 2024 y 2025. | Para otras fechas hay que indicar otro archivo. Si falta, la simulación no empieza. |

## 3. Plan

- **Verificar** es comprobar que los modelos están bien programados. Cada uno se prueba con una solución analítica o una referencia independiente, nunca con su propia salida. La integración continua ejecuta todas las pruebas en cada cambio, en Linux y Windows y con Python 3.11 y 3.13.
- **Validar** es comprobar que los resultados se parecen a la realidad para el uso previsto. La órbita se compara con satélites reales. El resto solo se valida de forma indirecta, con programas reconocidos.

Los criterios están en las [especificaciones](especificaciones.md), sección 7. Casi todos se propusieron antes de programar. Hay dos excepciones, que se concretaron cuando ya había resultados:

- **VAL-ACT-01:** el plazo de 2 órbitas se eligió después de ver que el frenado tardaba menos de una (D-21).
- **VAL-ORB-02:** el límite de 1 km se eligió después de un primer cálculo. Es la exactitud inicial de un TLE según Vallado et al. (2006).

En VAL-ORB-05 se usa ese mismo límite. Se fijó antes de descargar los datos de los satélites, junto con la decisión de reportar la posición sin límite. Los términos de la gravedad hasta grado 20 se añadieron después de ver el resultado con solo J2, que ya cumplía. La atmósfera NRLMSISE-00 se añadió después de ver el retraso con la exponencial. En ninguno de los dos casos se ajustó un valor a los datos.

Las referencias externas se generan con los programas de `tools/` y se guardan en `tests/data/`, de modo que cualquiera puede repetir la comparación. Las órbitas de satélites reales son la excepción: por su licencia no están en el repositorio, y `tools/compare_real_orbits.py` indica de dónde descargarlas.

## 4. Resultados de los casos

| Caso | Referencia | Resultado | Límite | Estado | Evidencia |
| --- | --- | --- | --- | --- | --- |
| VAL-ORB-01 | Orekit, mismas fuerzas, 24 h | 0,0096 m de error máximo con J2 y las demás fuerzas; 0,005 m con la gravedad hasta grado 20; 0,014 m con la atmósfera NRLMSISE-00 | 1 m | Cumple | [Órbita frente a Orekit](validacion/orekit.md) |
| VAL-ORB-02 | SGP4, 24 h | 452 m entre planos orbitales | 1 km | Cumple | [Precesión](validacion/precesion.md) |
| VAL-ORB-03 | Cálculo manual | 0,0009 s en la duración de la sombra | 1 s | Cumple | [Cálculos manuales](validacion/manuales.md), `test_solar_forces.py::test_shadow_duration_matches_the_hand_calculation` |
| VAL-ORB-04 | GMAT, sombra cónica | De 4 a 12 s por cruce con una Tierra esférica | Sin límite | Se reporta | [Sombra y pases](validacion/eventos.md) |
| VAL-ORB-05 | 69 CubeSats de Spire y Planet, hasta 24 h | 687 m entre planos orbitales con solo J2 y 307 m con grado 20; 17 km y 14 km de posición, y 11 km con NRLMSISE-00, sin límite | 1 km entre planos | Cumple | [Satélites reales](validacion/reales.md) |
| VAL-ACT-01 | Basilisk, 2 órbitas | 0,12 °/s al final del frenado | 0,5 °/s | Cumple | [Actitud](validacion/actitud.md) |
| VAL-ACT-02 | Basilisk, 1 órbita | 0,017° de error máximo | 0,1° | Cumple | [Actitud](validacion/actitud.md) |
| VAL-EPS-01 | Cálculo manual | 0,05 % en la energía de una órbita | 1 % | Cumple | [Cálculos manuales](validacion/manuales.md) |
| VAL-THM-01 | Solución analítica | 0,05 K en la temperatura de equilibrio | 1 K | Cumple | [Cálculos manuales](validacion/manuales.md) |
| VAL-COM-01 | Fórmula cerrada | 0,00002 dB en la pérdida en espacio libre | 0,01 dB | Cumple | [Cálculos manuales](validacion/manuales.md) |
| VAL-COM-02 | Orekit y GMAT, 49 pases | 0,001 s en el inicio y el fin | 1 s | Cumple | [Sombra y pases](validacion/eventos.md), `test_visibility.py::test_passes_match_orekit` |
| BM-01 | Medición propia | 6,3 s en la repetición más lenta con los modelos por defecto; 14 s con los modelos detallados, que son opcionales | 10 s | Cumple con los modelos por defecto | [Velocidad](validacion/velocidad.md) |

Son los resultados más desfavorables de cada caso. Si un reporte se actualiza y difiere de esta tabla, vale el reporte.

**Qué muestran los satélites reales.** Al cabo de un día:

- **Plano orbital:** con solo J2 se aparta 313 m de mediana en los satélites de Planet. Con todos los términos de la gravedad hasta grado 20, la mediana baja a 22 m, así que esos términos eran la causa principal. Dos de los 62 satélites siguen apartándose más, 135 y 307 m, y no se sabe por qué.
- **Posición:** la mediana en los de Planet baja de 6,1 a 2,5 km con esos términos, y a 1,3 km si además se usa la atmósfera NRLMSISE-00: menos de 0,2 s de retraso. En los de Spire, el máximo baja de 17 a 14 y a 11 km.
- **Arrastre:** es lo que más pesa en lo que queda. Con la atmósfera exponencial, ODSS va por detrás de casi todos los satélites, y el retraso medio casi desaparece si el arrastre se multiplica por 1,8. NRLMSISE-00, con la actividad solar de esas fechas, da un 40 % más de densidad en las órbitas de Planet y reduce el retraso medio a la mitad, de 2,5 a 1,2 km. En lo que falta puede influir que ODSS usa el índice Ap del día, y no los de cada 3 horas, que tienen en cuenta los días anteriores.

Es suficiente para el uso previsto, pero no para apuntar una antena de haz estrecho ni para evitar colisiones.

## 5. Requisitos

| Requisito | Evidencia | Estado |
| --- | --- | --- |
| REQ-SYS-001 | Escenarios de un 3U de 4 kg y `test_scenario.py::test_heaviest_satellite_is_less_affected_by_drag`, con 6 kg | Cumple |
| REQ-SYS-002 | `pyproject.toml` e integración continua con Python 3.11 y 3.13 | Cumple |
| REQ-SYS-003 | Licencia Apache-2.0 en el repositorio | Cumple |
| REQ-SYS-004 | Cada módulo tiene sus propias pruebas | Cumple |
| REQ-SYS-005 | `test_scheduler.py::test_order_follows_the_messages` | Cumple |
| REQ-SYS-006 | `test_scheduler.py::test_separate_processes_give_the_same_hash`, `test_results.py::test_the_saved_scenario_reproduces_the_file` | Cumple |
| REQ-SYS-007 | `test_results.py::test_file_describes_how_it_was_made` | Cumple |
| REQ-ORB-001, REQ-ORB-002 | VAL-ORB-01 | Cumple |
| REQ-ORB-003 | [Órbitas de referencia](validacion/orbitas.md), `test_scenario.py::test_reference_missions_change_only_the_orbit` | Cumple |
| REQ-ORB-004 | VAL-ORB-03 y VAL-ORB-04 | Cumple |
| REQ-ORB-005 | `test_results.py::test_every_orbit_output_describes_the_same_state`, `test_orbit_products.py::test_matches_orekit` | Cumple |
| REQ-ACT-001 | `test_attitude.py::test_axisymmetric_body_matches_the_exact_attitude`, `test_attitude.py::test_tumbling_body_matches_jacobi_functions` | Cumple |
| REQ-ACT-002 | VAL-ACT-01 | Cumple; el umbral está por confirmar con el asesor (D-21) |
| REQ-ACT-003 | VAL-ACT-02 | Cumple |
| REQ-ACT-004 | `test_magnetic.py::test_saturation_limits_the_size_and_keeps_the_direction` | Cumple |
| REQ-EPS-001 | VAL-EPS-01 | Cumple |
| REQ-EPS-002 | [Energía](validacion/energia.md), `test_power.py::test_energy_is_conserved_through_every_limit` | Cumple |
| REQ-THM-001 | VAL-THM-01, `test_thermal.py::test_transient_of_three_nodes_matches_scipy` | Cumple |
| REQ-THM-002 | `test_thermal_report.py::test_known_violations_are_found` | Cumple: el simulador avisa. En los ejemplos, la batería baja de 0 °C |
| REQ-COM-001 | VAL-COM-01, `test_link.py::test_budget_matches_the_hand_calculation` | Cumple |
| REQ-COM-002 | VAL-COM-02 | Cumple |
| NFR-001 | BM-01 | Cumple con los modelos por defecto. No se cumple si se usan a la vez la gravedad de grado 20, NRLMSISE-00 y el control B-dot cada segundo |
| NFR-002 | Cobertura de 99 % en la integración continua | Cumple |
| NFR-003 | `test_package.py::test_models_state_their_assumptions_and_references` | Cumple: cada módulo con un modelo indica sus ecuaciones, sus supuestos y sus referencias |
| NFR-004 | Ruff y mypy en la integración continua | Cumple |

## 6. Dominio comprobado

Las comparaciones cubren estas condiciones. Fuera de ellas ODSS puede funcionar, pero sin este respaldo, y conviene decirlo al presentar los resultados.

| Magnitud | Condiciones comprobadas |
| --- | --- |
| Órbita | Circular, a 400, 500 y 600 km, con inclinaciones de 10°, 51,6° y 97,4° |
| Órbita, con satélites reales | De 469 a 572 km, con inclinaciones de 97,5° a 99,4° |
| Atmósfera NRLMSISE-00 | De 100 a 1000 km en cualquier lugar, con F10.7 de 70 a 250 y Ap de 4 a 80, frente a Orekit |
| Duración | 24 h para la órbita, la sombra y los pases; 2 órbitas para la actitud |
| Fecha | Las órbitas empiezan el 1 de marzo de 2025 |
| Ángulo beta | En la sombra, de 0 a 60° frente a GMAT y de 0 a 75° con un cálculo manual |
| Frenado | Desde 10 °/s, con la inercia de un 3U |
| Estaciones | Latitudes de −3° a 78° y elevación mínima de 0 a 10° |

## 7. Incertidumbre y sensibilidad

ODSS no calcula la incertidumbre de sus resultados. El [análisis de sensibilidad](validacion/sensibilidad.md) mide cuánto cambian al variar 20 datos de la misión de 400 km, uno cada vez. Casi todos los intervalos son supuestos, así que indica qué datos conviene conocer mejor, no cuánto se equivoca el simulador.

- **Temperatura:** la absortividad exterior es el dato que más influye. Entre 0,60 y 0,80, la temperatura mínima de la batería cambia 12 °C. En todos los casos menos con 0,80, la batería baja de 0 °C, el límite para cargarla.
- **Energía:** lo que más influye es el consumo y la eficiencia de los paneles. En todos los casos sobran al menos 2,2 Wh por órbita.
- **Enlace:** lo que más influye es la estación (G/T) y la antena del satélite. Cada dato por separado deja al menos 5,3 dB de margen. Si todos fueran desfavorables a la vez, faltarían unos 9 dB.
- **Órbita:** la pérdida de altitud es proporcional al arrastre: de 0,1 a 1 km por día.

Esta es la importancia de cada fuente de incertidumbre:

| Fuente | Resultado al que afecta | Importancia |
| --- | --- | --- |
| Densidad de la atmósfera | Altitud y posición después de varios días | Alta |
| Absortividad exterior | Temperaturas | Alta: 12 °C en la batería |
| Emisividad y conductancias | Temperaturas | Media: de 4 a 6 °C en la batería |
| Consumo y eficiencia de los paneles | Energía sobrante | Alta: 1,5 Wh por órbita cada uno, sobre 3 Wh |
| Nodo de la órbita, que depende del lanzamiento | Energía y temperaturas | Media: 1 Wh por órbita y 4 °C en la batería |
| Estación y antena del satélite | Margen del enlace | Alta: 9 y 7 dB |
| Campo magnético dipolar | Tiempo de frenado | Media |
| Albedo e infrarrojo de la Tierra | Temperaturas | Media: 2 y 4 °C en la batería |
| Forma de la sombra | Energía y temperaturas | Baja: alrededor de 0,5 % del tiempo al Sol |
| Posición del Sol y la Luna | Órbita | Muy baja: menos de 10 km frente a JPL DE441 |
| Integración numérica | Todos | Muy baja: menos de 1 cm en 24 h frente a Orekit |

Falta medir varios cambios a la vez y repetir el análisis en otras órbitas. El campo magnético, la sombra y la integración no están en el análisis: su importancia sale de las comparaciones de las secciones 2 y 4.

## 8. Evaluación de credibilidad

La norma valora cada factor de 0 a 4. El nivel 0 significa que no hay evidencia suficiente. Esta es una **autoevaluación propuesta**, para que el asesor la revise. Los objetivos también son una propuesta.

**Capacidad del simulador**

| Factor | Nivel | Objetivo | Motivo |
| --- | --- | --- | --- |
| Procedencia de los datos | 1 | 2 | Las constantes tienen fuente publicada. Faltan estimaciones de su incertidumbre. |
| Verificación | 2 | 2 | Métodos documentados para todos los módulos y errores dentro de los requisitos. |
| Validación | 1 | 2 | El modelo responde al uso previsto y coincide con otros programas. La órbita también se ha comparado con satélites reales. Para subir de nivel falta hacerlo con los demás subsistemas. |
| Revisión técnica del desarrollo | 0 | 1 | No hay una revisión registrada de este documento ni de las pruebas. |
| Gestión del proceso | 1 | 1 | Requisitos, control de versiones e integración continua, sin una aprobación formal. |

**Resultados de las misiones de ejemplo**

| Factor | Nivel | Objetivo | Motivo |
| --- | --- | --- | --- |
| Adecuación del uso | 1 | 1 | Es el uso previsto, y es la primera vez que se aplica. |
| Procedencia de las entradas | 1 | 2 | Los valores del satélite son típicos o supuestos, no de uno concreto. |
| Incertidumbre | 1 | 2 | Las fuentes están identificadas (sección 7), pero casi todos los intervalos son supuestos y no se combinan. |
| Robustez | 2 | 2 | Se conoce el efecto de 20 datos por separado, en una órbita. Falta combinarlos. |
| Revisión técnica del uso | 0 | 1 | Sin revisión. |
| Gestión del uso | 1 | 1 | Cada archivo de resultados guarda el escenario y las versiones usadas. |

**Cómo se desarrolla.** Un asistente de inteligencia artificial, Claude, escribe el código, y la persona autora del proyecto revisa y aprueba cada cambio antes de integrarlo. Los commits lo indican. Por eso las comparaciones con programas independientes son especialmente importantes, y por eso este documento no cuenta la revisión del desarrollo como una revisión técnica externa.

## 9. Pendientes

**Para el asesor**

- [ ] Revisar este documento y la autoevaluación de la sección 8.
- [ ] Confirmar el uso previsto y la criticidad de la sección 1.
- [ ] Confirmar el objetivo de frenado (D-21).

**Para la persona autora**

- [ ] Añadir las personas responsables y su formación y experiencia, que la norma pide incluir.
- [ ] Comprobar en los libros y artículos las referencias de cada módulo (NFR-003). Algunas solo se han comprobado por su ficha o su índice.

**Trabajo que aumentaría la credibilidad**

- [ ] Variar varios datos a la vez, con intervalos justificados. Subiría la incertidumbre y la robustez de los resultados.
- [ ] Comparar con datos de un satélite real la actitud, la energía, la temperatura y el enlace.
- [ ] Repetir la comparación de la órbita en otras fechas, altitudes e inclinaciones.
- [ ] Datos de un satélite concreto en lugar de valores típicos.

## 10. Correspondencia con la norma

NASA-STD-7009B tiene 43 requisitos, numerados M&S. Aquí se indica dónde está la evidencia de cada uno.

| Requisitos | Tema | Evidencia | Estado |
| --- | --- | --- | --- |
| 40, 14, 22, 23 | Uso previsto, permitido y propuesto | Secciones 1 y 6 | Propuesto |
| 6 | Criticidad | Sección 1 | Propuesto |
| 41, 42 | Plan y métricas del proyecto | Especificaciones, secciones 7 a 9 | Parcial: sin plan de mantenimiento |
| 43 | Criterios de aceptación | Secciones 4 y 8 | Parcial: sin criterios de incertidumbre ni de sensibilidad |
| 44, 38 | Registros que acompañan a los resultados | Reportes y archivos de resultados | Cubierto |
| 9, 36 | Revisiones técnicas | — | Pendiente |
| 51 | Registro de defectos | Historial de cambios | Parcial: sin una lista de defectos |
| 10, 24 | Datos del sistema real y entradas | Comentarios de los escenarios | Parcial: valores típicos |
| 45, 46 | Datos, programas, unidades y marcos | `tests/data/`, `uv.lock` y especificaciones, sección 4.3 | Cubierto |
| 11, 12, 13 | Supuestos, ecuaciones y límites | Sección 2 y especificaciones, sección 6 | Cubierto |
| 47, 25 | Guía de uso y preparación de las simulaciones | README, cuaderno y escenarios comentados | Cubierto |
| 15, 16 | Verificación y su dominio | Secciones 3 a 6 | Cubierto |
| 17, 18 | Validación y su dominio | Secciones 4 y 6 | Parcial: solo la órbita tiene datos reales |
| 19, 21, 28, 29, 33, 34 | Incertidumbre | Sección 7 | Parcial: sin una estimación estadística |
| 26, 27 | Uso fuera del dominio y mensajes de error | Sección 6; los escenarios no válidos se rechazan con una explicación | Parcial: no avisa al salir del dominio |
| 30 | Sensibilidad | Sección 7 y [reporte](validacion/sensibilidad.md) | Cubierto |
| 48, 50 | Evaluación de la capacidad | Sección 8 | Propuesto |
| 31, 35 | Evaluación de los resultados | Sección 8 | Propuesto |
| 32 | Avisos al presentar resultados | Resumen, sección 2 y reportes | Cubierto |
| 49, 39 | Riesgo de usar los resultados y su aceptación | Secciones 1 y 2 | Pendiente de aceptar |
| 37 | Formación y experiencia de las personas | — | Pendiente |

## Referencias

- NASA (2024). [NASA-STD-7009B, *Standard for Models and Simulations*](https://standards.nasa.gov/sites/default/files/standards/NASA/B/1/NASA-STD-7009B-Final-3-5-2024.pdf).
- Las demás están en las [especificaciones](especificaciones.md), sección 11.
