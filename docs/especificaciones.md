# ODSS: Simulador modular de código abierto para la evaluación de subsistemas de nanosatélites CubeSat

**Documento de especificaciones técnicas**
Incluye: PDR (Preliminary Design Review), TDR (Technical Design Review), diagrama del backend, fórmulas, plan de verificación y tickets de desarrollo.

| Campo | Valor |
|---|---|
| Proyecto | Tesis de maestría, Facultad de Ingeniería, UNAM |
| Autor | Daniel Adrián Elías Cruz Cervantes |
| Asesor | Pendiente |
| Versión | 0.3 (borrador para revisión) |
| Repositorio | `ODSS` (público en GitHub) |
| Fecha | 1 de enero de 2027 |
| Estado | Simulador programado y validado; falta la revisión del asesor |
| Herramienta base | Simulador propio en Python |
| Herramientas de validación | SGP4, Orekit, GMAT y Basilisk, como referencias externas |

---

## 0. Control del documento

### 0.1 Convenciones

- **Requisitos:** `REQ-<área>-<número>`. Áreas: SYS (sistema), ORB (órbita), ACT (actitud), EPS (energía), THM (térmico), COM (comunicaciones), VAL (validación), NFR (no funcionales).
- **Tickets:** `T-<épica>.<número>`.
- **Valores marcados como "propuesto"** son metas de diseño que se confirmarán con la validación. No son resultados medidos.
- **Unidades:** SI en todo el sistema. Ángulos en radianes internamente y en los archivos de resultados, que indican la unidad de cada serie; en grados solo en escenarios y reportes.
- **Marcos de referencia:** ECI (inercial geocéntrico) para la dinámica, ECEF (terrestre) para las estaciones, y cuerpo (B) para la actitud.

### 0.2 Registro de decisiones

| ID | Decisión | Estado | Justificación |
|---|---|---|---|
| D-01 | Maestría de cuatro semestres | Cerrada | Define el alcance. |
| D-02 | Eje de la tesis: arquitectura de software y modelado físico por igual | Cerrada | Define el peso del trabajo. |
| D-03 | Satélite de referencia: 3U genérico con parámetros de la especificación CubeSat | Cerrada | Evita depender de datos de un proyecto específico. |
| D-04 | Órbitas configurables, con un caso de referencia por cada órbita | Cerrada | Demuestra generalidad del simulador. |
| D-05 | Núcleo en Python en la primera versión; aceleración en C o C++ después | Cerrada | Accesibilidad y velocidad de desarrollo. |
| D-06 | Simulador propio en Python; Basilisk, solo como referencia externa de la actitud | Cerrada | Aporte propio y referencia sólida. Al principio se pensó en integrarlo, pero como referencia es más útil si no forma parte del simulador (T-3.6). |
| D-07 | Validación con SGP4, Orekit, GMAT y Basilisk | Cerrada | Cuatro referencias independientes. |
| D-08 | Asesor de tesis | Pendiente | Requisito administrativo. |
| D-09 | Licencia del código propio: Apache-2.0 | Cerrada | Permisiva, aprobada por la OSI y con cláusula de patentes. |
| D-10 | Términos de uso de Basilisk: licencia ISC | Cerrada | Verificada en el archivo LICENSE del repositorio oficial el 30 de diciembre de 2026. Es permisiva y no limita su uso. |
| D-11 | Versión de Python mínima: 3.11 | Cerrada | La 3.10 terminó su soporte en octubre de 2026. |
| D-12 | Arrastre y SRP con área constante en v1 | Cerrada | Permite validar la órbita por separado de la actitud. La interfaz admite después un cálculo por caras. |
| D-13 | Los modelos físicos son funciones puras que llama el integrador | Cerrada | DOP853 evalúa las fuerzas varias veces por paso. El bus solo recibe estados aceptados. |
| D-14 | Órbita configurable por el usuario, con tres casos de referencia | Cerrada | 400 km a 51,6°, 500 km heliosíncrona y 600 km a baja inclinación. |
| D-15 | Marcos y tiempo con pyerfa y datos de orientación terrestre (EOP) | Cerrada | Rotar solo con GMST no permite cumplir REQ-ORB-002. |
| D-16 | Nombre y repositorio: ODSS, público en GitHub | Cerrada | Decisión del autor. |
| D-17 | Fechas de inicio y del PDR | Pendiente | Aún no definidas. |
| D-18 | Escenarios en TOML, con kilómetros y grados | Cerrada | Python 3.11 lo lee sin dependencias. Cada campo lleva su unidad en el nombre. |
| D-19 | Resultados en HDF5 | Cerrada | Un solo archivo guarda series, configuración y versiones, y se abre desde otras herramientas. |
| D-20 | Efemérides del Sol y la Luna con ERFA, sin SPICE | Cerrada | Difieren de DE441 en menos de 10 km, lo que basta para la presión solar y el tercer cuerpo, y no requieren archivos externos. |
| D-21 | Objetivo de frenado: menos de 0,5 °/s en 2 órbitas, desde 10 °/s | Cerrada | En simulación basta con 1 órbita, y con 1,2 desde 30 °/s. Falta confirmarlo con el asesor. |

### 0.3 Cambios

**Versión 0.3**

- D-06: Basilisk es una referencia externa y no una parte del simulador. Se corrigen las secciones que aún hablaban de integrarlo: 1, 2.1, 3.8, T-3.6 y 9.
- T-9.1 a T-9.5: borradores del anteproyecto y de la tesis, en LaTeX. Se guardan fuera del repositorio.
- Sección 10: recomendaciones de la UNAM sobre el uso de inteligencia artificial, y límites que falta acordar con el asesor.
- Sección 11: la referencia de Basilisk es el artículo de 2020, en lugar de la ponencia de 2018.

**Versión 0.2.1**

- Sección 4.4: $P_\odot$ se deriva de la misma irradiancia que usa el subsistema de energía (1361 W/m²); antes correspondía a unos 1367 W/m².
- Sección 4.4: momento dipolar corregido con los coeficientes de IGRF-13 (antes $7.94 \times 10^{22}$), y $J_2$ con más cifras.
- T-1.3: módulo `quaternion.py` separado de `frames.py`.
- T-1.5: criterio corregido, porque la tolerancia no limita el error acumulado.
- T-1.6: los canales del bus se identifican por el tipo del mensaje, no por texto, y se elimina el campo `frame`.
- T-1.7: `reset` sustituye a `configure`, y se documentan las reglas del planificador.
- T-2.2: tolerancia de la precesión y comparación con Orekit.
- T-2.3: fórmulas de los ángulos orbitales y convenciones para órbitas circulares y ecuatoriales.
- T-1.8: escenarios en TOML (D-18), limitados a órbita baja, de 100 a 2000 km.
- T-1.9: resultados en HDF5 (D-19).
- T-7.5: reportes de los casos que solo tenían pruebas: [órbita frente a Orekit](validacion/orekit.md) (VAL-ORB-01) y [cálculos manuales](validacion/manuales.md) (VAL-ORB-03, VAL-EPS-01, VAL-THM-01 y VAL-COM-01). Se elimina el paquete `adapters`, que estaba vacío.
- T-7.6: velocidad medida de nuevo, con la portátil enchufada y también con los modelos opcionales.
- T-2.11: atmósfera NRLMSISE-00, opcional, con la actividad solar del escenario. Por defecto se usa la exponencial. El reporte de VAL-ORB-05 compara las dos.
- T-2.10: gravedad terrestre hasta grado 20 con coeficientes EGM96, opcional. Por defecto se usa solo J2. El reporte de VAL-ORB-05 la compara con J2.
- T-7.9: [comparación con 69 CubeSats reales](validacion/reales.md) de Spire y Planet (VAL-ORB-05). Los datos no están en el repositorio, por su licencia.
- T-7.8: [análisis de sensibilidad](validacion/sensibilidad.md) de la misión de 400 km a 20 datos, casi todos supuestos.
- T-7.7: [documento de verificación y validación](verificacion.md), con la estructura de NASA-STD-7009B. Falta la revisión del asesor (D-08).
- T-8.3: cuaderno `cuadernos/primeros_pasos.ipynb`, que se abre en Google Colab. La integración continua lo ejecuta de principio a fin. Se comprobó en Colab el 1 de enero de 2027, sin errores.
- T-7.3: sombra (VAL-ORB-04) y pases (VAL-COM-02) frente a GMAT R2026a, en `docs/validacion/eventos.md`. GMAT tampoco es una dependencia: la referencia se genera con una herramienta.
- T-7.2: precesión del nodo frente a SGP4 (VAL-ORB-02), con límite de 1 km entre los planos orbitales en 24 h, y conversión de TEME a GCRF. Como con Basilisk, la referencia se genera con una herramienta y SGP4 no es una dependencia.
- T-7.6: medición de velocidad (BM-01) con `tools/benchmark_orbit.py`, y menos trabajo repetido en cada intervalo.
- T-8.2: un escenario completo por órbita de referencia, `mision_400km.toml`, `mision_500km.toml` y `mision_600km.toml`, que la integración continua ejecuta junto con los demás ejemplos.
- T-8.1: comandos `odss run`, `odss validate` y `odss report`, con un resumen de cualquier simulación.
- T-6.2 y T-6.3: pérdida en espacio libre, balance del enlace de bajada y reporte por pase (sección 6.7).
- T-6.1 y T-6.4: estaciones terrenas y sus pases (sección 6.7). Las estaciones se definen en el escenario, no en un archivo aparte, para que los resultados guarden todo lo necesario para repetirlos.
- T-5.4: límites de temperatura por nodo y reporte de violaciones (sección 6.6). La detección se hace sobre los resultados guardados.
- T-5.2: red de nodos térmicos unidos por conductancias. Los mensajes admiten arreglos de tamaño variable.
- T-5.3, antes que T-5.2: albedo e infrarrojo terrestre con promedios globales. El albedo depende del ángulo del Sol sobre el punto subsatelital (sección 6.6); sin él, habría albedo de noche.
- T-5.1: modelo térmico de un nodo. La iluminación solar se calcula en un subsistema propio, que usan la energía y el modelo térmico.
- T-4.4: reporte de energía por órbita. Las órbitas se cuentan desde la posición inicial, por el ángulo recorrido.
- T-4.1 a T-4.3: la irradiancia depende de la distancia al Sol. Se añaden el modo de operación, los términos del balance y los límites del modelo de energía (secciones 4.2, 4.5 y 6.5).
- T-3.7: reporte de validación de actitud, con las métricas de T-7.4 y un generador que servirá para los demás casos (T-7.5). Se añade Matplotlib como dependencia.
- T-3.6: Basilisk se usa como referencia externa, con un generador en `tools/`, en lugar de un adaptador dentro del paquete. Se añade el paso recomendado de RK4 con rotación (sección 4.3).
- D-21: el tiempo objetivo de VAL-ACT-01 es de 2 órbitas.
- T-3.5: la sección 6.4 incluye el límite del intervalo de control y los tiempos de frenado medidos.
- T-3.3 y T-3.4: el dipolo está inclinado y gira con la Tierra. Usa IGRF-14, época 2025, en lugar de IGRF-13, época 2020, porque los datos de orientación terrestre incluidos son de 2024 y 2025.
- T-3.1 y T-3.2: el cuaternión se normaliza al publicarlo. Se rechazan las inercias físicamente imposibles.
- Rendimiento: con intervalos de control de 1 s se recomienda RK4 (sección 4.3).
- T-2.7 a T-2.9: la presión solar usa la fracción iluminada de cada intervalo, no un salto.
- T-2.6: efemérides con ERFA (D-20); ya no se prevé usar SPICE.
- T-2.4 y T-2.5: la densidad usa la altitud geodésica, no la esférica. El escenario incluye la masa y el área del satélite.
- T-1.11: ticket nuevo para cubrir REQ-ORB-005. Los ángulos se guardan en radianes.
- T-1.10: serie de EOP incluida y tolerancia frente a Orekit.

**Versión 0.2**

- REQ-SYS-001: masa máxima de 6 kg, según la revisión 14.1 del CDS.
- Sección 6.3: signo de la SRP, factor de distancia al Sol y definición del vector solar en la sombra.
- Sección 6.4: orientación del dipolo y sentido del cuaternión.
- Sección 6.5: balance de batería con potencia neta y prueba de conservación independiente.
- Sección 6.6: coseno duplicado en la insolación.
- Secciones 4.2 y 5: los modelos físicos ya no publican en el bus.
- Secciones 3 y 7: criterios de sombra y de marcos ajustados a lo que los modelos pueden cumplir.
- Tickets nuevos: T-1.10 (orientación terrestre). T-7.3 se adelanta en su parte de sombra al semestre 2.

---

## 1. Resumen ejecutivo

El proyecto desarrolla un simulador modular, de código abierto, para evaluar los subsistemas de un nanosatélite CubeSat 3U: dinámica orbital, dinámica de actitud, energía, térmico y comunicaciones. El núcleo se implementa en Python. El simulador se valida contra SGP4, Orekit, GMAT y Basilisk, con cálculos manuales y con las órbitas medidas de 69 CubeSats. El proceso de verificación y validación sigue la norma NASA-STD-7009.

El aporte de la tesis no es el cálculo de órbitas, que ya existe en varias herramientas. El aporte es una arquitectura modular para CubeSat que integra cinco subsistemas, con interfaces explícitas, pruebas automatizadas, validación cuantitativa documentada y reproducibilidad.

---

## 2. Alcance

### 2.1 Incluido

- Propagación orbital numérica en órbita baja (LEO), con gravedad terrestre (J2 y, si se pide, todos los términos hasta grado 20), arrastre atmosférico, presión de radiación solar y tercer cuerpo (Sol y Luna).
- Dinámica de actitud de cuerpo rígido, con torquers magnéticos y modelo de campo magnético.
- Subsistema de energía: generación solar, almacenamiento en batería y consumo.
- Subsistema térmico: modelo de nodos concentrados (lumped capacitance) con radiación e insolación.
- Subsistema de comunicaciones: balance de enlace hacia estaciones terrenas.
- Casos de referencia para varias órbitas de baja altitud.
- Comparación de la actitud con Basilisk, un simulador independiente, en casos equivalentes.

### 2.2 Excluido

- Interfaz gráfica completa (se contempla como trabajo futuro).
- Integración hardware-in-the-loop.
- Propulsión y transferencias interplanetarias.
- Diseño detallado de hardware, PCB o estructura.
- Optimización de trayectorias.

---

## 3. PDR: Revisión preliminar de diseño

### 3.1 Requisitos del sistema

El [documento de verificación y validación](verificacion.md) indica la evidencia de cada requisito y si se cumple. «Propuesto» significa que el requisito aún no está acordado con el asesor.

| ID | Requisito | Criterio de verificación | Estado |
|---|---|---|---|
| REQ-SYS-001 | El simulador modela un satélite 3U con masa de hasta 6 kg y dimensiones de 10 × 10 × 34,05 cm (CubeSat Design Specification, rev. 14.1, tabla 1). | Inspección de la configuración y prueba con casos de masa límite. | Propuesto |
| REQ-SYS-002 | El simulador se implementa principalmente en Python, versión mínima 3.11. | Revisión del repositorio. | Propuesto |
| REQ-SYS-003 | El código es de acceso abierto con licencia aprobada por la OSI. | Revisión de la licencia en el repositorio. | Apache-2.0 (D-09) |
| REQ-SYS-004 | Cada subsistema puede ejecutarse y probarse de forma independiente. | Pruebas unitarias por módulo. | Propuesto |
| REQ-SYS-005 | Los subsistemas intercambian información a través de un bus de mensajes tipado. | Prueba de integración con dos subsistemas. | Propuesto |
| REQ-SYS-006 | Una simulación es reproducible: misma configuración y semilla producen los mismos resultados. | Comparación de hashes de salida en dos ejecuciones. | Propuesto |
| REQ-SYS-007 | La configuración de cada simulación se guarda en un archivo versionado (TOML). | Inspección del archivo de salida. | Propuesto |

### 3.2 Requisitos de órbita

| ID | Requisito | Criterio de verificación | Estado |
|---|---|---|---|
| REQ-ORB-001 | El propagador integra las ecuaciones de movimiento con perturbaciones J2, arrastre, SRP y tercer cuerpo. | Comparación con Orekit con el mismo modelo de fuerzas. | Propuesto |
| REQ-ORB-002 | El error de posición frente a Orekit, con modelo de fuerzas equivalente, es menor a 1 m en 24 horas (meta). | Caso VAL-ORB-01. | Propuesto, por validar |
| REQ-ORB-003 | Las altitudes de referencia cubren de 400 a 600 km, y el usuario puede configurar su propia órbita (D-14). | Casos de referencia documentados. | Propuesto |
| REQ-ORB-004 | El modelo de sombra terrestre es cilíndrico (propuesto), y su efecto se compara con un modelo de sombra cónico como referencia. | Casos VAL-ORB-03 y VAL-ORB-04. | Propuesto |
| REQ-ORB-005 | Las salidas incluyen posición y velocidad en ECI y ECEF, y elementos orbitales clásicos. | Inspección de salida. | Propuesto |

### 3.3 Requisitos de actitud

| ID | Requisito | Criterio de verificación | Estado |
|---|---|---|---|
| REQ-ACT-001 | La actitud se representa con cuaterniones y se integra la ecuación de Euler. | Caso analítico de rotación libre. | Propuesto |
| REQ-ACT-002 | El control magnético (B-dot) reduce la velocidad angular inicial hasta un umbral definido. | Caso VAL-ACT-01. | Propuesto |
| REQ-ACT-003 | La diferencia de actitud frente a Basilisk en casos equivalentes es menor a 0,1 grados en una órbita (meta). | Caso VAL-ACT-02. | Propuesto, por validar |
| REQ-ACT-004 | El par magnético está limitado por el momento dipolar máximo del torquer. | Prueba unitaria de saturación. | Propuesto |

### 3.4 Requisitos de energía, térmico y comunicaciones

| ID | Requisito | Criterio de verificación | Estado |
|---|---|---|---|
| REQ-EPS-001 | La potencia generada depende del ángulo de incidencia solar y de la sombra. | Caso VAL-EPS-01 con cálculo manual. | Propuesto |
| REQ-EPS-002 | El balance de energía en batería conserva la energía dentro de una tolerancia de 0,1 % por órbita. | Prueba de conservación. | Propuesto |
| REQ-THM-001 | La temperatura de cada nodo se calcula con balance de calor por radiación e insolación. | Caso VAL-THM-01 con solución numérica de referencia. | Propuesto |
| REQ-THM-002 | La temperatura de los nodos permanece dentro de límites definidos por el usuario, y el simulador reporta las violaciones. | Prueba con límites conocidos. | Propuesto |
| REQ-COM-001 | El balance de enlace calcula la relación C/N0 y Eb/N0 para cada pase con una estación terrena. | Caso VAL-COM-01 con cálculo manual. | Propuesto |
| REQ-COM-002 | El simulador calcula los intervalos de visibilidad con un ángulo mínimo de elevación configurable. | Caso VAL-COM-02. | Propuesto |

### 3.5 Requisitos no funcionales

| ID | Requisito | Criterio de verificación | Estado |
|---|---|---|---|
| NFR-001 | Una órbita completa de 400 km se simula en menos de 10 s en una computadora de referencia (meta). | Benchmark BM-01. | Cumple con los modelos por defecto (T-7.6) |
| NFR-002 | Cobertura de pruebas unitarias mayor o igual al 80 % en el núcleo. | Reporte de cobertura en CI. | Propuesto |
| NFR-003 | La documentación de cada módulo público incluye su modelo, sus supuestos y sus referencias. | Revisión de documentación. | Propuesto |
| NFR-004 | El código pasa un análisis estático de estilo y tipos en cada cambio. | CI. | Propuesto |

### 3.6 Arquitectura de alto nivel

El simulador se organiza en cinco capas:

1. **Configuración:** lee y valida el archivo de escenario.
2. **Núcleo:** tiempo, marcos de referencia, constantes, integración numérica, bus de mensajes y planificador.
3. **Modelos físicos:** dinámica orbital, atmósfera, campo magnético, efemérides solares, sombra e interacción con el entorno.
4. **Subsistemas:** actitud y control, energía, térmico y comunicaciones.
5. **Salida y validación:** almacenamiento de resultados, gráficas, comparadores contra referencias y reportes.

Basilisk y Orekit se usan solo para validación, desde los generadores de referencias de `tools/`. No son dependencias del simulador.

### 3.7 Análisis de compromisos (trade study)

| Tema | Opción A | Opción B | Opción C | Decisión |
|---|---|---|---|---|
| Lenguaje del núcleo | Python puro | Python con núcleo en C/C++ | Python con Numba | **A en v1**, B en versiones futuras (D-05). |
| Integrador | RK4 de paso fijo | DOP853 de paso adaptativo | Verlet | **B** para simulación; **A** para pruebas, porque su comportamiento es predecible. |
| Representación de actitud | Ángulos de Euler | Matriz de cosenos directores | Cuaterniones | **C**: evita singularidades y es estándar en la literatura. |
| Campo magnético | Dipolo centrado | IGRF | Dipolo con correcciones | **A** en v1; **B** como mejora de validación. |
| Atmósfera | Exponencial simple | NRLMSISE-00 | Jacchia-Roberts | **A** por defecto, con parámetros de Vallado; **B** opcional, para tener en cuenta la actividad solar (T-2.11). |
| Validación de órbita | Solo SGP4 | Solo Orekit | SGP4, Orekit, GMAT | **C**, porque cada herramienta valida un aspecto distinto. |

### 3.8 Riesgos

| ID | Riesgo | Probabilidad | Impacto | Mitigación |
|---|---|---|---|---|
| R-01 | El alcance de cinco subsistemas excede el tiempo disponible. | Alta | Alto | Las interfaces de todos los subsistemas se definen desde el inicio. Si falta tiempo, térmico y comunicaciones se entregan en nivel básico. |
| R-02 | Las referencias usan modelos distintos y no son comparables. | Alta | Medio | Se documenta el modelo de cada referencia y se compara con modelos equivalentes siempre que sea posible. |
| R-03 | La licencia de Basilisk limita su uso. | Cerrado | Alto | Resuelto: licencia ISC, permisiva (D-10). |
| R-04 | Falta de asesor en los primeros meses. | Media | Medio | Definir el asesor en el primer semestre. |
| R-05 | Precisión insuficiente del arrastre atmosférico por falta de datos de actividad solar. | Media | Medio | NRLMSISE-00 con la actividad solar del escenario (T-2.11). Como no se puede conocer de antemano, hay que comparar casos con el Sol tranquilo y activo. |
| R-06 | El rendimiento de Python no alcanza la meta NFR-001. | Media | Bajo | Usar vectorización con NumPy y reservar la aceleración en C/C++ para versiones futuras. |

---

## 4. TDR: Revisión técnica de diseño

### 4.1 Estructura del paquete

```
src/odss/
├── config/            # Lectura y validación de escenarios (TOML)
├── core/
│   ├── time.py        # Conversión UTC, TT, JD, GMST
│   ├── frames.py      # ECI, ECEF, cuerpo (B), transformaciones
│   ├── quaternion.py  # Cuaterniones y matrices de cosenos directores
│   ├── elements.py    # Elementos orbitales clásicos
│   ├── eop.py         # Orientación terrestre: UT1 y movimiento polar
│   ├── constants.py   # Constantes físicas y geodésicas
│   ├── integrators.py # RK4, DOP853
│   ├── messages.py    # Mensajes inmutables
│   ├── bus.py         # Bus de mensajes tipado
│   └── scheduler.py   # Bucle de simulación y eventos
├── models/
│   ├── gravity.py     # Gravedad central y J2
│   ├── geopotential.py # Otros términos de la gravedad terrestre
│   ├── orbit.py       # Dinámica orbital para el planificador
│   ├── attitude.py    # Dinámica de actitud, junto con la órbita
│   ├── atmosphere.py  # Densidad atmosférica
│   ├── nrlmsise.py    # Densidad según la actividad solar (NRLMSISE-00)
│   ├── drag.py        # Arrastre atmosférico
│   ├── srp.py         # Presión de radiación solar y sombra
│   ├── third_body.py  # Sol y Luna
│   ├── illumination.py    # Luz solar sobre superficies planas
│   ├── power.py       # Paneles solares y batería
│   ├── thermal.py     # Balance térmico
│   ├── link.py        # Balance del enlace de radio
│   ├── visibility.py  # Estaciones terrenas y sus pases
│   ├── magnetic.py    # Campo magnético (dipolo, luego IGRF)
│   └── ephemeris.py   # Posición del Sol y la Luna
├── subsystems/
│   ├── orbit_products.py  # Órbita en ECEF y elementos orbitales
│   ├── adcs.py        # Campo magnético, actuador y control B-dot
│   ├── eps.py         # Energía
│   ├── solar.py       # Iluminación solar y sombra
│   ├── thermal.py     # Nodos térmicos
│   └── comms.py       # Balance de enlace y visibilidad
├── io/
│   ├── results.py     # Resultados en HDF5
│   ├── passes.py      # Pases sobre cada estación
│   ├── link_report.py     # Enlace de radio en cada pase
│   ├── reports.py     # Gráficas y reportes
│   ├── summary_report.py  # Resumen de cualquier simulación
│   ├── energy_report.py   # Energía por órbita
│   └── thermal_report.py  # Temperaturas y violaciones de sus límites
├── validation/
│   ├── orekit.py      # Órbita frente a Orekit
│   ├── orbit.py       # Precesión del nodo frente a SGP4
│   ├── events.py      # Sombra y pases frente a GMAT
│   ├── real_orbits.py     # Órbita frente a satélites reales
│   ├── attitude.py    # Casos de actitud frente a Basilisk
│   ├── manual.py      # Sombra, energía, temperatura y enlace frente a cálculos manuales
│   ├── circular.py    # Órbita circular para los cálculos manuales
│   ├── sensitivity.py # Sensibilidad a los datos supuestos
│   └── metrics.py     # RMS, máximo, percentiles
└── cli.py             # Interfaz de línea de comandos
```

### 4.2 Contratos de interfaz

Cada modelo o subsistema implementa una interfaz mínima:

```python
class Subsystem(Protocol):
    name: str
    def inputs(self) -> set[type[Message]]: ...   # mensajes que consume
    def outputs(self) -> set[type[Message]]: ...  # mensajes que publica
    def validate(self, t0: float, end: float) -> None: ...  # antes de simular
    def reset(self, bus: Bus, rng: Generator) -> None: ...  # estado inicial
    def step(self, t: float, bus: Bus) -> None: ...
```

La configuración se pasa al constructor, así que no existen subsistemas a medio configurar. La dinámica continua (órbita y actitud) tiene su propia interfaz, `Dynamics`: entrega la derivada de cada intervalo con los comandos ya fijos.

Los mensajes son dataclasses inmutables, con arreglos de solo lectura. El tipo del mensaje identifica el canal, y el marco de cada campo queda fijado por su nombre y su documentación. Cada mensaje se define al implementar su subsistema:

| Mensaje | Campos principales | Publicado por |
|---|---|---|
| `OrbitState` | `t`, `r_eci[3]`, `v_eci[3]` | Dinámica orbital |
| `EarthFixedState` | `t`, `r_ecef[3]`, `v_ecef[3]` | Productos orbitales |
| `OsculatingElements` | `t`, `a`, `e`, `i`, `raan`, `argp`, `nu` | Productos orbitales |
| `AttitudeState` | `t`, `q[4]`, `omega[3]`, con `q` de ECI a cuerpo | Actitud |
| `MagneticField` | `t`, `b_eci[3]`, `b_body[3]` | Campo magnético |
| `MomentCommand` | `t`, `m_body[3]`, momento solicitado | Control de actitud |
| `MagneticMoment` | `t`, `m_body[3]`, momento aplicado | Actuador magnético |
| `OperatingMode` | `t`, `index`, modo de operación | Eventos programados |
| `PowerState` | `t`, `p_gen`, `p_load`, `energy`, `soc` | Energía |
| `EnergyBalance` | `t`, `generated`, `consumed`, `lost`, `discarded`, `deficit`, acumulados | Energía |
| `SolarIllumination` | `t`, `to_sun_body[3]`, `lit`, `lit_fraction` | Iluminación solar |
| `ThermalState` | `t`, `temperature[n]`, `q_solar[n]`, `q_albedo[n]`, `q_infrared[n]`, `q_internal[n]`, `q_conducted[n]`, `q_radiated[n]` | Térmico |
| `StationView` | `t`, `elevation[n]`, `distance[n]` | Comunicaciones |
| `LinkBudget` | `t`, `c_n0[n]`, `eb_n0[n]`, por estación | Comunicaciones |

### 4.3 Convenciones numéricas

| Concepto | Convención |
|---|---|
| Tiempo interno | Segundos desde la época de referencia, en escala TT. |
| Época de referencia | J2000.0 (JD 2451545.0 TT). |
| Cuaterniones | Escalar al final, $q = [q_1, q_2, q_3, q_4]^T$, con $q_4$ escalar. Convención de Markley. |
| Matriz de cosenos directores | $[BN]$, de ECI a cuerpo. El cuaternión representa esta misma rotación. |
| ECI | GCRF. Las transformaciones a ITRF siguen los modelos IAU 2006/2000A mediante pyerfa. |
| Tolerancia relativa del integrador | Configurable; por defecto $10^{-10}$ en DOP853. Limita el error de cada paso, no el acumulado. Para órbitas excéntricas se recomienda $10^{-12}$. |
| Tolerancia absoluta | Configurable; por defecto $10^{-8}$ m para posición y $10^{-12}$ m/s para velocidad. |
| Paso de salida | Configurable; por defecto 10 s. |

**Elección del integrador.** DOP853 hace al menos 12 evaluaciones por intervalo de control y RK4 hace 4 por paso. Con todas las fuerzas, a 400 km, frente a Orekit:

| Integrador | Paso o intervalo | Diferencia máxima | Tiempo por órbita |
|---|---|---|---|
| DOP853 | 60 s | 1 cm en 24 h | menos de 0.6 s |
| DOP853 | 1 s | 0.1 mm en 6 h | 6.2 s |
| RK4 | 1 s | 0.1 mm en 6 h | 3.4 s |
| RK4 | 10 s | 0.5 m en 24 h | 0.4 s |

Los tiempos son de una computadora de desarrollo, no la medición formal de BM-01, que está en el [reporte de velocidad](validacion/velocidad.md). Se recomienda RK4 con intervalos de 1 s o menos, y DOP853 en los demás casos.

**Paso de RK4 con rotación.** La actitud exige pasos más cortos que la órbita. En la rotación libre de un 3U a 10 °/s, frente a Basilisk y durante una órbita:

| Paso de RK4 | Error máximo de actitud |
|---|---|
| 2 s | 2,5° |
| 1 s | 0,094° |
| 0,5 s | 0,004° |
| 0,25 s | 0,0002° |

Se recomienda que el satélite gire como máximo 5° por paso. DOP853 ajusta el paso solo.

### 4.4 Parámetros de referencia

| Parámetro | Valor | Fuente |
|---|---|---|
| $\mu_\oplus$ | $3.986004418 \times 10^{14}$ m³/s² | WGS84 |
| $R_\oplus$ (ecuatorial) | $6\,378\,137$ m | WGS84 |
| $J_2$ | $1.08262617385 \times 10^{-3}$ | EGM2008, sin marea |
| Otros términos de la gravedad | `egm96_20.txt`, hasta grado 20 | EGM96, sin marea |
| $\mu_\odot$ | $1.3271244004 \times 10^{20}$ m³/s² | JPL DE440 |
| $\mu_L$ (Luna) | $4.9028001185 \times 10^{12}$ m³/s² | JPL DE440 |
| $f$ (achatamiento) | $1/298.257223563$ | WGS84 |
| $\omega_\oplus$ | $7.2921150 \times 10^{-5}$ rad/s | IERS |
| $S$ (1 UA) | $1361$ W/m² | IAU 2015, resolución B3 |
| UA | $149\,597\,870\,700$ m | IAU 2012, resolución B2 |
| $P_\odot$ (1 UA) | $S/c \approx 4.54 \times 10^{-6}$ N/m² | Derivado de $S$ |
| $c$ | $2.99792458 \times 10^{8}$ m/s | SI |
| $a$ (albedo terrestre) | $0.29$ | Stephens et al. (2015) |
| $\sigma T_{IR}^4$ (infrarrojo terrestre) | $239.7$ W/m² | Stephens et al. (2012) |
| $k_B$ | $1.380649 \times 10^{-23}$ J/K | SI |
| $\sigma$ | $5.670374419 \times 10^{-8}$ W/m²K⁴ | SI |
| $\mu_0$ | $1.25663706127 \times 10^{-6}$ N/A² | CODATA 2022 |
| $(g_1^1, h_1^1, g_1^0)$ (dipolo) | $(-1410.3,\ 4545.5,\ -29350.0)$ nT, en ITRF | IGRF-14, época 2025 |
| $a$ (radio geomagnético) | $6\,371\,200$ m | IGRF |
| $m_{\oplus}$ (dipolo) | $7.690 \times 10^{22}$ A·m² | Derivado de los coeficientes |

### 4.5 Comportamiento de los modelos

**Órbita.** El estado se integra en ECI. La gravedad central se calcula con $\mu_\oplus$ y se añaden las perturbaciones seleccionadas en configuración. Cada perturbación puede activarse o desactivarse para pruebas aisladas.

**Área efectiva.** En v1, el arrastre y la SRP usan un área constante configurable (D-12).

**Actitud.** El estado se integra como cuaterniones y velocidad angular. El par total es la suma del par magnético y de los pares externos configurados. El cuaternión se normaliza al publicarlo. El actuador limita la magnitud del vector $\mathbf{m}$, no cada eje, y alcanza al instante el momento solicitado.

**Energía.** La potencia generada es la suma de las superficies solares iluminadas. La batería se integra con límites de carga y descarga. El consumo depende del modo de operación, que cambia con eventos programados en el escenario. El actuador magnético no descuenta su consumo: debe incluirse en los modos.

**Térmico.** Cada nodo es una masa concentrada con capacidad térmica, conductancias a otros nodos e intercambio radiativo con el entorno.

**Comunicaciones.** Cada pase se calcula con la elevación del satélite sobre el horizonte de la estación y con la distancia geométrica. No se incluye la refracción de la atmósfera.

### 4.6 Plan de verificación de módulos

| Módulo | Prueba unitaria | Prueba de integración |
|---|---|---|
| Tiempo y marcos | Conversiones contra tablas de referencia. | Posición ECI a ECEF en un instante conocido. |
| Integradores | Oscilador armónico con solución exacta. | Órbita circular con energía conservada. |
| Gravedad | Órbita circular sin perturbaciones. | Órbita con J2, periodo de precesión conocido. |
| Arrastre | Densidad conocida en altitudes de prueba. | Decaimiento de la órbita en un intervalo de referencia. |
| SRP y sombra | Entrada y salida de sombra en un caso geométrico simple. | Duración de sombra contra cálculo manual. |
| Actitud | Rotación libre con inercia diagonal. | Detumbling con B-dot contra Basilisk. |
| Energía | Balance con potencia constante. | Ciclos de carga y descarga por órbita. |
| Térmico | Nodo único con solución analítica. | Dos nodos con solución numérica de referencia. |
| Comunicaciones | Pérdida en espacio libre contra fórmula. | Visibilidad contra Orekit o GMAT. |

---

## 5. Diagrama del backend

### 5.1 Diagrama de componentes (Mermaid)

```mermaid
flowchart TB
    subgraph CFG[Configuración]
        A[Escenario TOML] --> B[Validador de configuración]
    end

    subgraph CORE[Núcleo]
        C[Planificador de simulación]
        D[Integradores<br/>RK4 / DOP853]
        E[Tiempo y marcos]
        F[Bus de mensajes]
        C --> D
        C --> E
        C --> F
    end

    subgraph MOD[Modelos físicos]
        G[Gravedad y J2]
        H[Arrastre]
        I[SRP y sombra]
        J[Tercer cuerpo]
        K[Campo magnético]
        L[Efemérides Sol y Luna]
    end

    subgraph SUB[Subsistemas]
        M[Actitud y ADCS B-dot]
        N[Energía EPS]
        O[Térmico]
        P[Comunicaciones]
    end

    subgraph REF[Referencias externas]
        Q[Orekit, GMAT, SGP4 y Basilisk]
        R[Satélites reales]
    end

    subgraph OUT[Salida y validación]
        S[Resultados HDF5]
        T[Gráficas y reportes]
        U[Comparadores]
        V[Casos de referencia]
    end

    B --> C
    G & H & I & J --> D
    K --> D
    L --> I & J
    F --> M & N & O & P
    M --> F
    N --> F
    O --> F
    P --> F
    F --> S
    S --> T
    S --> U
    V --> U
    Q & R --> V
```

### 5.2 Flujo de un paso de simulación

```mermaid
sequenceDiagram
    participant P as Planificador
    participant M as Modelos físicos
    participant I as Integrador
    participant B as Bus
    participant S as Subsistemas
    participant O as Salida

    P->>B: publicar estado dinámico y eventos en t
    P->>S: ejecutar en orden
    S->>B: leer entradas y publicar salidas y comandos
    P->>O: registrar si t cumple el paso de salida
    P->>I: integrar hasta t+Δt con comandos constantes
    I->>M: evaluar fuerzas y pares
    M-->>I: aceleración, par
    I-->>P: nuevo estado
```

### 5.3 Reglas del backend

- Los modelos físicos son funciones puras: no conocen a los subsistemas ni al bus. El integrador los llama en cada evaluación.
- Solo el planificador publica los estados orbital y de actitud, y únicamente cuando el paso fue aceptado.
- Órbita y actitud se integran juntas en un solo vector de estado.
- El control es discreto: el comando magnético se mantiene constante entre pasos de control.
- Los subsistemas se ejecutan en cada intervalo, en un orden calculado a partir de los mensajes que consumen y publican. Un ciclo, una entrada sin productor o un mensaje con dos productores dan un error antes de simular.
- Un subsistema solo puede leer y publicar los mensajes que declara, y debe publicar todas sus salidas en cada intervalo. Si no lo hace, la simulación se detiene.
- Los eventos son mensajes programados. Se publican en el primer intervalo que empieza en su tiempo o después.
- Cada subsistema recibe un generador aleatorio propio, derivado de la semilla y de su nombre.
- Los subsistemas no modifican el estado orbital directamente. Solo proponen comandos, como el momento magnético.
- La salida se escribe por lotes para evitar cuellos de botella.
- Los errores de configuración se detectan antes de iniciar la simulación.

---

## 6. Modelos matemáticos

### 6.1 Tiempo y marcos de referencia

Fecha juliana a partir de la fecha civil (UTC), y después conversión a TT:

$$
\mathrm{TT} = \mathrm{UTC} + \Delta AT + 32.184\ \mathrm{s}
$$

donde $\Delta AT$ son los segundos intercalares acumulados.

Tiempo sidéreo medio de Greenwich (GMST), en grados, con $T_{UT1}$ en siglos julianos desde J2000:

$$
\theta_{GMST} = 280.46061837 + 360.98564736629\,(JD_{UT1} - 2451545.0) + 0.000387933\,T^2 - \frac{T^3}{38710000}
$$

Transformación de ECI a ECEF:

$$
\mathbf{r}_{ECEF} = R_3(\theta_{GMST})\,\mathbf{r}_{ECI}
$$

donde $R_3(\theta)$ es la rotación alrededor del eje Z:

$$
R_3(\theta) =
\begin{pmatrix}
\cos\theta & \sin\theta & 0\\
-\sin\theta & \cos\theta & 0\\
0 & 0 & 1
\end{pmatrix}
$$

*Nota:* estas expresiones son didácticas y sirven para pruebas. La implementación usa la transformación completa de GCRF a ITRF (precesión, nutación, rotación terrestre y movimiento polar) con pyerfa y datos EOP:

$$
\mathbf{r}_{ITRF} = W(t)\,R(t)\,Q(t)\,\mathbf{r}_{GCRF}
$$

donde $Q$ es la matriz de precesión y nutación, $R$ la rotación terrestre con UT1 y $W$ el movimiento polar. J2 se evalúa respecto al polo terrestre de la fecha, no respecto al eje Z de GCRF. Ignorar los 0,15° de precesión acumulada desde J2000 produjo diferencias de 0,3 a 3,5 km en 24 horas en cálculos preliminares a 500 km.

### 6.2 Elementos orbitales y conversiones

A partir de la posición $\mathbf{r}$ y la velocidad $\mathbf{v}$ se calculan:

$$
\mathbf{h} = \mathbf{r}\times\mathbf{v}, \qquad
\mathbf{e} = \frac{\mathbf{v}\times\mathbf{h}}{\mu} - \frac{\mathbf{r}}{r}, \qquad
\varepsilon = \frac{v^2}{2} - \frac{\mu}{r}
$$

Semieje mayor, excentricidad, inclinación, ascensión recta del nodo ascendente y argumento del perigeo:

$$
a = -\frac{\mu}{2\varepsilon}, \qquad
e = \|\mathbf{e}\|, \qquad
i = \operatorname{atan2}\left(\sqrt{h_x^2 + h_y^2},\ h_z\right)
$$

$$
\Omega = \operatorname{atan2}(h_x, -h_y), \qquad
\nu = \operatorname{atan2}\left(\frac{h\,(\mathbf{r}\cdot\mathbf{v})}{\mu r},\ \frac{h^2}{\mu r} - 1\right), \qquad
\omega = u - \nu
$$

donde $u$ es el ángulo entre el nodo ascendente y la posición, medido en el plano orbital. Se usa atan2 porque el arcocoseno pierde precisión cerca de 0 y π. En una órbita circular $\omega = 0$ y $\nu = u$; en una ecuatorial $\Omega = 0$ y $\omega$ se mide desde el eje X.

Periodo orbital:

$$
T = 2\pi\sqrt{\frac{a^3}{\mu}}
$$

### 6.3 Dinámica orbital

Ecuación de movimiento general:

$$
\ddot{\mathbf{r}} = -\frac{\mu}{r^3}\mathbf{r} + \mathbf{a}_{J_2} + \mathbf{a}_{nm} + \mathbf{a}_{drag} + \mathbf{a}_{SRP} + \mathbf{a}_{3B}
$$

**Perturbación J2**, con componentes en ejes alineados con el polo terrestre de la fecha:

$$
\mathbf{a}_{J_2} = -\frac{3}{2}\frac{J_2 \mu R_\oplus^2}{r^5}
\begin{pmatrix}
x\left(1 - \dfrac{5z^2}{r^2}\right) \\[0.8em]
y\left(1 - \dfrac{5z^2}{r^2}\right) \\[0.8em]
z\left(3 - \dfrac{5z^2}{r^2}\right)
\end{pmatrix}
$$

**Otros términos de la gravedad terrestre** (opcionales), con $\mathbf{a}_{nm} = \nabla U$ en ITRF:

$$
U = \frac{\mu}{r}\sum_{n=2}^{N}\sum_{m=0}^{n}\left(\frac{R}{r}\right)^n \bar{P}_{nm}\left(\frac{z}{r}\right)\left(\bar{C}_{nm}\cos m\lambda + \bar{S}_{nm}\sin m\lambda\right)
$$

El término $n = 2$, $m = 0$ se omite porque es J2. $\lambda$ es la longitud, y $\bar{P}_{nm}$, $\bar{C}_{nm}$ y $\bar{S}_{nm}$ tienen normalización completa. $\mu$ y $R$ son los de EGM96. Dentro de cada intervalo, la Tierra gira alrededor del eje Z de ITRF. Se omiten las mareas.

**Arrastre atmosférico**, por defecto con densidad exponencial local:

$$
\rho(h) = \rho_0 \exp\left(-\frac{h - h_0}{H}\right)
$$

$$
\mathbf{a}_{drag} = -\frac{1}{2}\rho\frac{C_D A}{m}\|\mathbf{v}_{rel}\|\mathbf{v}_{rel}
$$

donde $\mathbf{v}_{rel} = \mathbf{v} - \boldsymbol{\omega}_\oplus\times\mathbf{r}$ y $h$ es la altitud geodésica sobre el elipsoide WGS84. Con $h = r - R_\oplus$, la altitud tendría un error de hasta 21 km cerca de los polos, es decir, cerca de 40 % en la densidad a 500 km. La simulación se detiene con un error si el satélite baja de 80 km sobre el radio ecuatorial.

Con `modelo = "nrlmsise00"`, $\rho$ sale del modelo empírico NRLMSISE-00 (Picone et al., 2002). Depende de la altitud y la latitud geodésicas, la longitud, la hora solar y UTC, el día del año, y de tres índices constantes durante la simulación: el flujo solar F10.7 del día anterior, su media de 81 días y el índice geomagnético Ap. La hora solar se calcula con la posición del Sol. Suma las masas de He, O, N₂, O₂, Ar, H y N, y el oxígeno anómalo. Solo se incluye la parte del modelo sobre 72,5 km, sin los índices Ap de cada 3 horas.

**Presión de radiación solar**, con función de sombra cilíndrica $\nu$:

$$
\mathbf{a}_{SRP} = \nu\,P_\odot\left(\frac{1\ \mathrm{UA}}{\|\mathbf{r}-\mathbf{r}_\odot\|}\right)^2 C_R\frac{A}{m}\frac{\mathbf{r}-\mathbf{r}_\odot}{\|\mathbf{r}-\mathbf{r}_\odot\|}
$$

Sombra cilíndrica: $\nu = 0$ si $\mathbf{r}\cdot\hat{\mathbf{s}} < 0$ y $\|\mathbf{r} - (\mathbf{r}\cdot\hat{\mathbf{s}})\hat{\mathbf{s}}\| < R_\oplus$; en otro caso $\nu = 1$, donde $\hat{\mathbf{s}}$ es el vector unitario de la Tierra al Sol. La aceleración apunta en sentido contrario al Sol.

Con un salto de $\nu$ dentro de un paso, el integrador comete errores de hasta 0.8 m en 24 horas. Por eso la aceleración se multiplica por la fracción iluminada de cada intervalo de control, que conserva el impulso total. Los cruces se calculan con una predicción kepleriana del intervalo.

**Tercer cuerpo** (Sol o Luna):

$$
\mathbf{a}_{3B} = \mu_3\left(\frac{\mathbf{r}_3 - \mathbf{r}}{\|\mathbf{r}_3 - \mathbf{r}\|^3} - \frac{\mathbf{r}_3}{\|\mathbf{r}_3\|^3}\right)
$$

Esta forma incluye el término indirecto, que es necesario en un marco geocéntrico.

### 6.4 Dinámica de actitud

Cinemática con cuaterniones (escalar al final, convención de Markley):

$$
\dot{\mathbf{q}} = \frac{1}{2}\,\Omega(\boldsymbol{\omega})\,\mathbf{q},
\qquad
\Omega(\boldsymbol{\omega}) =
\begin{pmatrix}
-[\boldsymbol{\omega}\times] & \boldsymbol{\omega} \\
-\boldsymbol{\omega}^T & 0
\end{pmatrix}
$$

donde $[\boldsymbol{\omega}\times]$ es la matriz antisimétrica de $\boldsymbol{\omega}$.

Normalización al publicar cada estado. No se modifica el estado integrado: la ecuación es lineal en $\mathbf{q}$, así que su norma no cambia la rotación que representa:

$$
\mathbf{q} \leftarrow \frac{\mathbf{q}}{\|\mathbf{q}\|}
$$

Dinámica de Euler para un cuerpo rígido:

$$
\mathbf{J}\dot{\boldsymbol{\omega}} = \boldsymbol{\tau}_{total} - \boldsymbol{\omega}\times(\mathbf{J}\boldsymbol{\omega})
$$

Par magnético:

$$
\boldsymbol{\tau}_{mag} = \mathbf{m}\times\mathbf{B}
$$

Campo de un dipolo centrado, en coordenadas ECI:

$$
\mathbf{B}(\mathbf{r}) = \frac{\mu_0}{4\pi}\frac{3(\mathbf{m}_\oplus\cdot\hat{\mathbf{r}})\hat{\mathbf{r}} - \mathbf{m}_\oplus}{r^3}
$$

donde $\mathbf{m}_\oplus$ apunta aproximadamente hacia el sur geográfico. Se obtiene de los coeficientes de grado 1 de IGRF, $\mathbf{m}_\oplus = \frac{4\pi a^3}{\mu_0}(g_1^1, h_1^1, g_1^0)$ en ITRF, así que está inclinado 9,2° y gira con la Tierra.

Frente al IGRF-14 completo, entre 300 y 1000 km de altitud, el dipolo difiere 25 % en promedio y hasta 67 % cerca de la anomalía del Atlántico Sur. La dirección difiere 9° en promedio y hasta 34°.

Control B-dot:

$$
\mathbf{m}_{cmd} = -k_{B}\,\dot{\mathbf{B}}_{body}
$$

con saturación:

$$
\mathbf{m}_{cmd} \leftarrow \mathbf{m}_{cmd}\cdot\min\left(1,\frac{m_{max}}{\|\mathbf{m}_{cmd}\|}\right)
$$

La derivada $\dot{\mathbf{B}}_{body}$ se aproxima con la diferencia entre los campos de dos pasos de control. Equivale al cambio del campo en ECI, rotado por $[BN]$, más el término de rotación $-\boldsymbol{\omega}\times\mathbf{B}_{body}$.

**Límite del intervalo de control.** La derivada va medio intervalo por detrás y el momento se mantiene otro intervalo, así que el control actúa con un retraso total de $\omega\,\Delta t$. Si pasa de 90°, el par acelera el satélite. En simulación, con $\Delta t = 10$ s, B-dot frena un giro de 8 °/s y acelera uno de 9 °/s. Los escenarios exigen que el giro inicial no pase de 45° por intervalo.

**Tiempo de frenado.** Resultados con un 3U ($\mathbf{J}$ = 0,041, 0,042 y 0,0067 kg·m²), a 400 km, con $m_{max}$ = 0,2 A·m², intervalos de 1 o 2 s, magnetómetro ideal y campo dipolar. El tiempo es el que tarda en quedar por debajo de 0,5 °/s:

| Inclinación | Giro inicial | $k_B$ [A·m²·s/T] | Órbitas |
|---|---|---|---|
| 0° | 10 °/s | $5 \times 10^4$ | 0,71 |
| 28,5° | 10 °/s | $5 \times 10^4$ | 0,98 |
| 51,6° | 10 °/s | $5 \times 10^4$ | 0,66 |
| 97,4° | 10 °/s | $5 \times 10^4$ | 0,30 |
| 51,6° | 30 °/s | $5 \times 10^4$ | 1,21 |
| 51,6° | 10 °/s | $3 \times 10^4$ | 1,09 |
| 51,6° | 10 °/s | $1 \times 10^4$ | más de 3 |

El giro no llega a cero: queda entre 0,03 y 0,2 °/s, porque el satélite sigue al campo a lo largo de la órbita.

### 6.5 Energía

Potencia generada por una superficie solar $i$:

$$
P_{gen,i} = \eta_i\,A_i\,G\,\max(0,\cos\theta_i)\,\nu
$$

donde $\eta_i$ es la eficiencia, $A_i$ el área, $G$ la irradiancia solar (1361 W/m² a 1 ua, con el inverso del cuadrado de la distancia), $\theta_i$ el ángulo entre la normal de la superficie y el Sol, y $\nu$ la función de sombra.

Potencia total generada:

$$
P_{gen} = \sum_i P_{gen,i}
$$

La energía de cada intervalo es el promedio de la potencia sin sombra en sus extremos, por la fracción iluminada. Si el satélite gira mucho por intervalo, ese promedio pierde precisión: con 15 grados, el error de un panel es menor a 1 %, y el escenario rechaza más de 45 grados. Los paneles no se dan sombra entre ellos.

Balance de batería, con eficiencia de carga y descarga:

$$
P_{net} = P_{gen} - P_{load}, \qquad
\frac{dE}{dt} =
\begin{cases}
\eta_c\,P_{net} & P_{net} \ge 0 \\
P_{net}/\eta_d & P_{net} < 0
\end{cases}
$$

La generación alimenta primero las cargas y solo el excedente pasa por la batería.

Los límites son $E_{min} \le E \le E_{max}$. Con la batería llena, el excedente se registra como energía descartada $E_{desc}$; en $E_{min}$, la demanda no cubierta se registra como déficit $E_{def}$. Estado de carga:

$$
SoC = \frac{E}{E_{max}}
$$

Conservación de energía por órbita, como prueba:

$$
\left|\,E_{gen} + E_{def} - E_{load} - E_{perd} - E_{desc} - \Delta E_{orbita}\,\right| < \varepsilon_E
$$

donde $E_{gen}$ y $E_{load}$ son las integrales de generación y demanda, y $E_{perd}$ las pérdidas de carga y descarga. Cada término se acumula por separado, y $\varepsilon_E$ es el 0,1 % de $E_{gen}$.

### 6.6 Térmico

Balance de calor en un nodo $j$ de capacidad térmica $C_j$:

$$
C_j\frac{dT_j}{dt} = Q_{sol,j} + Q_{alb,j} + Q_{IR,j} + Q_{int,j} + \sum_k G_{jk}(T_k - T_j) - \varepsilon_j\sigma A_j T_j^4
$$

Términos:

$$
Q_{sol,j} = \alpha_j\,S\,A_{sup,j}\max(0,\cos\theta_j)\,\nu
$$

$$
Q_{alb,j} = \alpha_j\,a\,S\,F_{j}\,A_{j}\,\max(0,\cos\xi)
$$

$$
Q_{IR,j} = \varepsilon_j\,\sigma\,T_{IR}^4\,F_j\,A_j
$$

donde $S$ es la constante solar, $A_{sup,j}$ el área real de la superficie expuesta al Sol, $a$ el albedo terrestre, $\xi$ el ángulo entre el Sol y la vertical del satélite, $F_j$ el factor de vista a la Tierra, $T_{IR}$ la temperatura infrarroja de la Tierra y $Q_{int,j}$ la potencia disipada internamente.

El calor solar de cada intervalo es el promedio del absorbido sin sombra en sus extremos, por la fracción iluminada. En una celda solar, $\alpha_j$ no incluye la luz que se convierte en electricidad. La temperatura se integra con RK4. El paso se ajusta solo a una fracción del tiempo de respuesta más corto de la red, $\min_j C_j / (4\,\varepsilon_j\sigma A_j T^3 + 2\sum_k G_{jk})$, así que es estable con cualquier intervalo de simulación. $Q_{int}$ es constante.

Un nodo puede no tener superficies exteriores, pero debe estar unido, directamente o por otros nodos, a uno que las tenga; si no, se calentaría sin límite, y el escenario se rechaza. $G_{jk}$ reúne la conducción y la radiación entre las partes internas.

Cada nodo puede tener una temperatura mínima y una máxima. No cambian la simulación: el reporte busca en los resultados los periodos fuera de esos límites, con su inicio, su duración y su exceso. Entre dos salidas, la temperatura se interpola linealmente, así que una violación más corta que el tiempo entre salidas puede no aparecer.

El factor de vista es el exacto entre una superficie pequeña y una esfera, también cuando la superficie solo ve una parte de la Tierra. La Tierra refleja y emite igual en toda su superficie, con $a = 0{,}29$ y $\sigma T_{IR}^4 = 239{,}7$ W/m² si el escenario no indica otros valores. El albedo real varía mucho con las nubes y el suelo. Usar un solo ángulo $\xi$ para toda la Tierra visible cambia el calor por albedo menos de 1 % a 400 km hasta 75 grados; cerca del terminador omite hasta 0,4 W en el 3U de ejemplo.

Límites de temperatura:

$$
T_{min,j} \le T_j \le T_{max,j}
$$

### 6.7 Comunicaciones

Distancia de la estación al satélite, con altitud $h$ y ángulo de elevación $\varepsilon$:

$$
d = \sqrt{(R_\oplus + h)^2 - R_\oplus^2\cos^2\varepsilon} - R_\oplus\sin\varepsilon
$$

Pérdida en espacio libre:

$$
L_{fs} = \left(\frac{4\pi d f}{c}\right)^2
$$

En decibelios:

$$
L_{fs}[\text{dB}] = 20\log_{10}(d) + 20\log_{10}(f) + 20\log_{10}\left(\frac{4\pi}{c}\right)
$$

Relación portadora a ruido por hertz:

$$
\frac{C}{N_0}[\text{dBHz}] = EIRP[\text{dBW}] - L_{fs}[\text{dB}] - L_{otros}[\text{dB}] + \frac{G}{T}[\text{dB/K}] + 228.6\ \text{dBW/(K·Hz)}
$$

donde $228.6\ \text{dBW/(K·Hz)} = -10\log_{10}(k_B)$, con $k_B$ la constante de Boltzmann.

Energía por bit:

$$
\frac{E_b}{N_0} = \frac{C}{N_0} - 10\log_{10}(R_b)
$$

donde $R_b$ es la tasa de bits. El margen es la diferencia entre $E_b/N_0$ y el valor que necesita el receptor. La EIRP es la potencia del transmisor más la ganancia de la antena menos la pérdida de línea.

La antena del satélite radia igual en todas las direcciones, así que el enlace no depende de la actitud. $L_{otros}$ reúne el apuntamiento, la polarización y la atmósfera, y es constante en todo el pase. El balance se calcula solo para el enlace de bajada.

Visibilidad: el pase es válido cuando $\varepsilon \ge \varepsilon_{min}$.

La expresión de $d$ supone una Tierra esférica y sirve para comprobar el cálculo. ODSS usa la posición de la estación sobre el elipsoide WGS84, $\mathbf{r}_e$, y su vertical, $\hat{\mathbf{u}}$:

$$
\mathbf{d} = \mathbf{r}_{ECEF} - \mathbf{r}_e, \qquad \sin\varepsilon = \frac{\mathbf{d}\cdot\hat{\mathbf{u}}}{\|\mathbf{d}\|}
$$

Los pases se buscan en los resultados guardados. Entre dos salidas, la órbita se interpola con un polinomio cúbico que respeta la posición y la velocidad de ambas, así que también se encuentran los pases que caen entre ellas. El tiempo entre salidas no puede superar 120 s: el error es entonces menor a 0,01 s en los pases de referencia, pero con 300 s llega a 0,5 s en un pase rasante.

### 6.8 Métricas de validación

Error de posición en el instante $k$:

$$
e_k = \|\mathbf{r}_k^{sim} - \mathbf{r}_k^{ref}\|
$$

Error RMS en un intervalo:

$$
e_{RMS} = \sqrt{\frac{1}{N}\sum_{k=1}^{N} e_k^2}
$$

Error de actitud, como ángulo de la rotación relativa entre dos cuaterniones:

$$
\theta_{err} = 2\arccos\left(\left|\mathbf{q}_{sim}^{T}\,\mathbf{q}_{ref}\right|\right)
$$

---

## 7. Plan de validación

| ID | Caso | Referencia | Métrica | Criterio (propuesto) |
|---|---|---|---|---|
| VAL-ORB-01 | Órbita circular LEO, 24 h, modelo completo | Orekit, mismo modelo | Error de posición máximo | < 1 m (meta) |
| VAL-ORB-02 | Órbita con J2 | SGP4 | Precesión del nodo | Planos orbitales a menos de 1 km en 24 h, la exactitud inicial de un TLE |
| VAL-ORB-03 | Sombra cilíndrica | Cálculo manual | Duración de sombra | < 1 s por pase |
| VAL-ORB-04 | Sombra cilíndrica frente a cónica | GMAT (umbra y penumbra) | Diferencia por cruce | Se reporta, sin límite. Estimado: 4 a 5 s para ángulos beta de 0 a 30°, y más de 10 s a 60° |
| VAL-ORB-05 | Órbitas medidas de CubeSats 3U, hasta 24 h | Spire y Planet | Separación de los planos orbitales | < 1 km. La posición se reporta, sin límite |
| VAL-ACT-01 | Detumbling con B-dot | Basilisk | Velocidad angular final | Menor a 0,5 °/s al cabo de 2 órbitas (D-21) |
| VAL-ACT-02 | Actitud en caso equivalente | Basilisk | Error de actitud | < 0,1° en una órbita (meta) |
| VAL-EPS-01 | Potencia generada en una órbita | Cálculo manual | Energía generada | Error menor a 1 % |
| VAL-THM-01 | Nodo térmico único | Solución analítica | Temperatura de equilibrio | Error menor a 1 K |
| VAL-COM-01 | Pérdida en espacio libre | Fórmula cerrada | Diferencia en dB | Menor a 0,01 dB |
| VAL-COM-02 | Visibilidad de una estación | Orekit o GMAT | Inicio y fin del pase | Menor a 1 s |
| BM-01 | Rendimiento: una órbita a 400 km | Medición propia | Tiempo de cómputo | < 10 s (meta) |

**Resultados.** El [reporte de actitud](validacion/actitud.md) compara ODSS con Basilisk. Se cumplen VAL-ACT-01 (0,12 °/s al cabo de 2 órbitas) y VAL-ACT-02 (0,017° en una órbita). Los reportes se regeneran con `tools/generate_validation_reports.py`. El [reporte de cálculos manuales](validacion/manuales.md) cubre VAL-ORB-03, VAL-EPS-01, VAL-THM-01 y VAL-COM-01. En VAL-EPS-01, la energía de una órbita difiere del cálculo manual en 0,05 % como máximo, con ángulos beta de 0, 40 y 80 grados. El [reporte de energía](validacion/energia.md) resume cada órbita del escenario de ejemplo y comprueba REQ-EPS-002. En VAL-THM-01, la temperatura de equilibrio difiere de la analítica en 0,05 K como máximo. El factor de vista coincide con su integral numérica. En una placa que apunta a la Tierra, el efecto del albedo coincide con una solución independiente a menos de 1 %. El transitorio de una red de tres nodos coincide con SciPy a 0,001 K. El [reporte de temperatura](validacion/temperatura.md) comprueba REQ-THM-002 en el escenario de ejemplo: con sus valores supuestos, la batería baja de 0 °C y el reporte lo señala. En VAL-COM-02, el inicio y el fin de 49 pases en 24 horas, sobre tres estaciones y con tres órbitas, difieren de los de Orekit en 0,001 s como máximo con salidas cada 60 s. Ambos programas usan solo J2. En VAL-COM-01, la pérdida en espacio libre coincide con la fórmula en decibelios a 0,00002 dB, y el balance completo, con un cálculo manual. El [reporte de enlace](validacion/enlace.md) muestra C/N0, Eb/N0 y margen en cada pase del escenario de ejemplo.

**Reporte de validación:** cada caso produce un reporte con modelo, supuestos, configuración, métricas, gráficas y resultado, con el número de ejecución y la semilla usada. El número de ejecución es una huella de la configuración y las versiones, así que dos ejecuciones iguales tienen el mismo.

---

## 8. Tickets de desarrollo

Los tickets están organizados por épica. Cada uno incluye dependencias y criterios de aceptación. La columna **Semestre** indica el plan preliminar.

### Épica E0. Infraestructura del proyecto (Semestre 1)

**T-0.1 Crear el repositorio y la estructura del paquete**

- Descripción: repositorio con la estructura de la sección 4.1, `pyproject.toml`, licencia y `README`.
- Criterios de aceptación: el paquete se instala con `pip install -e .`; el archivo de licencia es Apache-2.0 (D-09).
- Dependencias: ninguna.

**T-0.2 Configurar integración continua**

- Descripción: pruebas, análisis de estilo (ruff o flake8), verificación de tipos (mypy) y reporte de cobertura en cada cambio.
- Criterios de aceptación: el pipeline falla si alguna prueba o verificación falla; cobertura reportada.
- Dependencias: T-0.1.

**T-0.3 Definir el flujo de trabajo y las convenciones**

- Descripción: ramas, revisión de código, plantilla de pull request y plantilla de issue.
- Criterios de aceptación: documento `CONTRIBUTING.md` aprobado.
- Dependencias: T-0.1.

**T-0.4 Configurar la documentación**

- Descripción: Sphinx o MkDocs, con generación automática desde docstrings.
- Criterios de aceptación: la documentación se compila sin advertencias.
- Dependencias: T-0.1.

**T-0.5 Gestionar entornos reproducibles**

- Descripción: lockfile de dependencias y archivo de entorno.
- Criterios de aceptación: dos instalaciones limpias producen el mismo entorno.
- Dependencias: T-0.1.

### Épica E1. Núcleo (Semestre 1)

**T-1.1 Constantes físicas y geodésicas**

- Descripción: módulo `constants.py` con los valores de la sección 4.4 y su fuente en comentarios.
- Criterios de aceptación: pruebas que verifican cada valor contra su referencia.
- Dependencias: T-0.1.

**T-1.2 Conversión de tiempo**

- Descripción: UTC a TT, fecha juliana y GMST (sección 6.1), con pyerfa.
- Criterios de aceptación: error menor a 1 ms frente a una referencia de tiempo conocida en fechas de prueba.
- Dependencias: T-1.1.

**T-1.3 Marcos de referencia**

- Descripción: transformaciones ECI, ECEF y cuerpo, con cuaterniones y matrices de cosenos. La velocidad en ECEF es relativa a la Tierra en rotación.
- Criterios de aceptación: ida y vuelta de transformaciones con error menor a $10^{-12}$; ortogonalidad de matrices verificada.
- Dependencias: T-1.2, T-1.10.

**T-1.4 Integrador de paso fijo RK4**

- Descripción: integrador básico para pruebas.
- Criterios de aceptación: orden de convergencia de 4 medido en un oscilador armónico.
- Dependencias: T-1.1.

**T-1.5 Integrador DOP853**

- Descripción: integrador de paso adaptativo con control de error.
- Criterios de aceptación: en el oscilador armónico, error menor a 10 veces la tolerancia tras un periodo; en una órbita circular de 500 km, error de posición menor a 2 cm en 24 horas con la tolerancia por defecto.
- Dependencias: T-1.4.

**T-1.6 Bus de mensajes**

- Descripción: publicación y suscripción de mensajes tipados (sección 4.2).
- Criterios de aceptación: los mensajes son inmutables; una publicación sin suscriptores no falla; el orden de entrega es determinista.
- Dependencias: T-0.1.

**T-1.7 Planificador de simulación**

- Descripción: bucle principal, orden de ejecución de modelos y subsistemas, y eventos.
- Criterios de aceptación: dos ejecuciones con la misma semilla producen salidas idénticas (REQ-SYS-006).
- Dependencias: T-1.5, T-1.6.

**T-1.8 Configuración por archivo**

- Descripción: lectura y validación de escenarios TOML. El archivo `escenarios/heliosincrona_500km.toml` documenta todos los campos.
- Criterios de aceptación: un archivo con campos faltantes, desconocidos o fuera de rango produce un error, que indica el campo, antes de iniciar la simulación.
- Dependencias: T-1.7.

**T-1.9 Salida de resultados**

- Descripción: escritura por lotes en HDF5, con el escenario original, las versiones, la unidad de cada serie y la huella de los EOP. No se guarda la fecha de ejecución, para poder comparar archivos byte a byte.
- Criterios de aceptación: el archivo incluye la configuración usada y la versión del paquete (REQ-SYS-007); ejecutar el escenario guardado reproduce el mismo archivo (REQ-SYS-006); una simulación interrumpida no deja un archivo que parezca completo.
- Dependencias: T-1.7.

**T-1.10 Orientación terrestre (EOP)**

- Descripción: lectura de UT1-UTC y movimiento polar del IERS, con la serie EOP 20 C04 de 2024 y 2025 incluida en el paquete para que las simulaciones sean reproducibles. Se omiten las mareas subdiarias, de unos centímetros.
- Criterios de aceptación: matriz de GCRF a ITRF igual a la de Orekit con los mismos EOP, con tolerancia de $3 \times 10^{-10}$ rad (unos 2 mm en órbita baja); una fecha fuera del archivo produce un error claro.
- Dependencias: T-1.2.

**T-1.11 Salidas orbitales derivadas**
- Descripción: posición y velocidad en ECEF, y elementos osculadores, en cada intervalo y en el archivo de resultados.
- Criterios de aceptación: REQ-ORB-005; diferencia con Orekit menor a 5 mm en posición y $10^{-9}$ rad en los ángulos.
- Dependencias: T-1.3, T-1.9, T-2.3.

### Épica E2. Dinámica orbital (Semestre 1 y 2)

**T-2.1 Gravedad central**

- Descripción: término $-\mu\mathbf{r}/r^3$.
- Criterios de aceptación: órbita circular con radio constante y energía conservada.
- Dependencias: T-1.7.

**T-2.2 Perturbación J2**

- Descripción: sección 6.3.
- Criterios de aceptación: precesión del nodo ascendente a menos de 0.5 % de la fórmula analítica de primer orden; diferencia menor a 1 cm en 24 horas frente a Orekit con las mismas fuerzas, en las tres órbitas de referencia.
- Dependencias: T-2.1, T-1.3.

**T-2.3 Conversión de elementos orbitales**

- Descripción: sección 6.2.
- Criterios de aceptación: ida y vuelta entre estado y elementos con error menor a $10^{-9}$.
- Dependencias: T-2.1.

**T-2.4 Modelo de atmósfera exponencial**

- Descripción: densidad con $\rho_0$, $h_0$ y $H$ configurables; tabla de parámetros de Vallado.
- Criterios de aceptación: densidad correcta en las alturas de la tabla de referencia, y parámetros configurables desde el escenario.
- Dependencias: T-1.1.

**T-2.5 Arrastre atmosférico**

- Descripción: sección 6.3, con velocidad relativa a la atmósfera.
- Criterios de aceptación: decaimiento de una órbita circular a menos de 0.2 % de la fórmula analítica; diferencia con Orekit menor a 1 cm en 24 horas con la misma capa de densidad.
- Dependencias: T-2.4.

**T-2.6 Efemérides del Sol y la Luna**

- Descripción: posición y velocidad del Sol y la Luna con los modelos analíticos de ERFA (D-20).
- Criterios de aceptación: diferencia con JPL Horizons (DE441) menor a 10 km para el Sol y a 32 km para la Luna.
- Dependencias: T-1.2.

**T-2.7 Presión de radiación solar y sombra**

- Descripción: sección 6.3, con sombra cilíndrica.
- Criterios de aceptación: entrada y salida de sombra en el caso de prueba coinciden con el cálculo manual (VAL-ORB-03).
- Dependencias: T-2.6.

**T-2.8 Tercer cuerpo**

- Descripción: Sol y Luna, con el término indirecto.
- Criterios de aceptación: aceleración igual a la de Orekit con la misma efeméride, incluida en VAL-ORB-01.
- Dependencias: T-2.6.

**T-2.9 Propagador orbital completo**

- Descripción: integración de todas las perturbaciones con activación selectiva.
- Criterios de aceptación: VAL-ORB-01 con una diferencia menor a 5 cm en 24 horas, usando la misma efeméride y la misma capa de densidad que Orekit.
- Dependencias: T-2.2, T-2.5, T-2.7, T-2.8, T-1.5.

**T-2.10 Gravedad terrestre de grado superior**

- Descripción: términos hasta grado y orden 20, con `grado_gravedad` en el escenario. Por defecto, solo J2.
- Criterios de aceptación: diferencia menor a 5 cm en 24 horas frente a Orekit con los mismos coeficientes, y aceleración igual al gradiente numérico del potencial.
- Dependencias: T-2.2, T-1.3.

**T-2.11 Atmósfera con actividad solar**

- Descripción: modelo NRLMSISE-00, con `modelo`, `f107_sfu`, `f107_medio_sfu` y `ap` en la sección `[atmosfera]` del escenario. Por defecto, la atmósfera exponencial.
- Criterios de aceptación: diferencia menor a 0,001 % con los resultados de prueba publicados con la versión en C; menor a 0,003 % en la densidad y a 5 cm en 24 horas frente a Orekit, con la misma actividad solar.
- Resultado: con la actividad solar de la fecha, el retraso medio de los satélites de Planet en el [reporte de VAL-ORB-05](validacion/reales.md) baja de 2,5 a 1,2 km.
- Dependencias: T-2.4, T-2.5, T-2.6.

### Épica E3. Actitud y control (Semestre 2)

**T-3.1 Cinemática de cuaterniones**

- Descripción: sección 6.4, con normalización.
- Criterios de aceptación: la norma del cuaternión se mantiene en 1 ± $10^{-12}$ durante una simulación larga.
- Dependencias: T-1.3.

**T-3.2 Dinámica de Euler**

- Descripción: ecuación de Euler con inercia configurable.
- Criterios de aceptación: la rotación libre reproduce las soluciones exactas de un cuerpo simétrico y de uno con tres momentos distintos (REQ-ACT-001), con un error de actitud menor a $10^{-4}$ grados en una órbita.
- Dependencias: T-3.1, T-1.5.

**T-3.3 Campo magnético dipolar**

- Descripción: sección 6.4, en coordenadas ECI y en cuerpo.
- Criterios de aceptación: magnitud en el ecuador y en los polos consistente con el dipolo, y coincidencia con los términos de grado 1 de IGRF calculados por Orekit.
- Dependencias: T-2.3, T-1.3.

**T-3.4 Torquer magnético**

- Descripción: par $\mathbf{m}\times\mathbf{B}$ con saturación.
- Criterios de aceptación: REQ-ACT-004 verificado con pruebas de saturación.
- Dependencias: T-3.3.

**T-3.5 Control B-dot**

- Descripción: sección 6.4, con estimación de la derivada del campo.
- Criterios de aceptación: VAL-ACT-01 con velocidad angular final bajo el criterio propuesto, y convergencia a la ley continua al reducir el intervalo.
- Dependencias: T-3.4.

**T-3.6 Comparación con Basilisk**

- Descripción: `tools/generate_basilisk_attitude.py` simula en Basilisk un escenario equivalente y guarda la referencia que usan las pruebas, igual que se hace con Orekit. Basilisk no es una dependencia de ODSS.
- Criterios de aceptación: mismo escenario en ambos simuladores; diferencia de actitud calculada con la fórmula de la sección 6.8.
- Dependencias: T-3.5.

**T-3.7 Validación de actitud**

- Descripción: VAL-ACT-02 con métricas y reporte.
- Criterios de aceptación: reporte generado con todas las métricas; resultado frente al criterio de REQ-ACT-003.
- Dependencias: T-3.6.

### Épica E4. Energía (Semestre 3)

**T-4.1 Generación solar por superficie**

- Descripción: sección 6.5, con ángulo de incidencia y sombra.
- Criterios de aceptación: VAL-EPS-01 con error menor a 1 %.
- Dependencias: T-2.7, T-3.1.

**T-4.2 Batería**

- Descripción: balance de energía con límites y eficiencias.
- Criterios de aceptación: REQ-EPS-002 verificado en pruebas de conservación.
- Dependencias: T-4.1, T-1.7.

**T-4.3 Consumo de cargas**

- Descripción: perfiles de consumo por modo de operación.
- Criterios de aceptación: los modos se configuran por archivo y se pueden cambiar durante la simulación.
- Dependencias: T-4.2, T-1.8.

**T-4.4 Reporte de energía por órbita**

- Descripción: resumen de energía generada, consumida y estado de carga.
- Criterios de aceptación: el reporte coincide con la suma de los resultados de la simulación.
- Dependencias: T-4.3, T-1.9.

### Épica E5. Térmico (Semestre 3)

**T-5.1 Modelo de nodo único**

- Descripción: sección 6.6 con un solo nodo.
- Criterios de aceptación: VAL-THM-01 con error menor a 1 K frente a la solución analítica.
- Dependencias: T-1.4, T-2.7.

**T-5.2 Modelo de nodos múltiples**

- Descripción: conductancias entre nodos y factores de vista.
- Criterios de aceptación: solución estable con paso de tiempo configurado; balance de energía cerrado.
- Dependencias: T-5.1.

**T-5.3 Insolación, albedo e infrarrojo terrestre**

- Descripción: términos externos de la sección 6.6.
- Criterios de aceptación: efecto del albedo verificado con un caso de sensibilidad.
- Dependencias: T-5.2, T-2.6.

**T-5.4 Límites y reporte de violaciones**

- Descripción: detección de temperaturas fuera de límites y registro de eventos.
- Criterios de aceptación: REQ-THM-002 verificado con límites conocidos.
- Dependencias: T-5.3.

### Épica E6. Comunicaciones (Semestre 3)

**T-6.1 Geometría de visibilidad**

- Descripción: sección 6.7, distancia y elevación desde una estación ECEF.
- Criterios de aceptación: VAL-COM-02 con inicio y fin de pase dentro de 1 s.
- Dependencias: T-1.3, T-2.9.

**T-6.2 Pérdida en espacio libre**

- Descripción: fórmula en lineal y en decibelios.
- Criterios de aceptación: VAL-COM-01 dentro de 0,01 dB.
- Dependencias: T-6.1.

**T-6.3 Balance de enlace**

- Descripción: C/N0 y Eb/N0 con parámetros de la estación y del transmisor.
- Criterios de aceptación: REQ-COM-001 verificado con cálculo manual.
- Dependencias: T-6.2.

**T-6.4 Catálogo de estaciones terrenas**

- Descripción: archivo de estaciones con latitud, longitud, altura y ángulo mínimo de elevación.
- Criterios de aceptación: carga y validación de estaciones desde configuración.
- Dependencias: T-1.8.

### Épica E7. Validación y benchmarks (Semestres 2 a 4)

**T-7.1 Adaptador de Orekit**

- Descripción: `tools/generate_orekit_orbits.py` propaga en Orekit las tres órbitas de referencia con cinco combinaciones de fuerzas y guarda la referencia que usan las pruebas.
- Criterios de aceptación: mismo escenario en ambos simuladores; formato de comparación común.
- Resultado: el [reporte](validacion/orekit.md) cumple VAL-ORB-01 en las 15 comparaciones, con 1,4 cm de diferencia como máximo en 24 h.
- Dependencias: T-2.9.

**T-7.2 Adaptador de SGP4**

- Descripción: `tools/generate_sgp4_orbits.py` genera posiciones con SGP4 a partir de elementos equivalentes a los de un TLE y guarda la referencia que usan las pruebas.
- Criterios de aceptación: comparación con tolerancia documentada por la incertidumbre de SGP4.
- Resultado: el [reporte de precesión](validacion/precesion.md) cumple VAL-ORB-02 en las tres órbitas de referencia. La diferencia viene de J3 y J4, que ODSS no incluye: sin ellos y con las mismas constantes, baja a unos metros.
- Dependencias: T-2.9.

**T-7.3 Adaptador de GMAT**

- Descripción: ejecución de escenarios equivalentes en GMAT para visibilidad y sombra. `tools/generate_gmat_events.py` los ejecuta y guarda la referencia que usan las pruebas.
- Criterios de aceptación: VAL-ORB-04 (semestre 2) y VAL-COM-02 (semestre 3) con resultados de GMAT.
- Resultado: en el [reporte de sombra y pases](validacion/eventos.md), los 49 pases difieren menos de 0,001 s. Con una Tierra esférica, la sombra cilíndrica queda a media penumbra: de 4 a 5 s por cruce hasta 30° de ángulo beta y 12 s a 60°, como se estimó. Con el elipsoide, la sombra de ODSS dura hasta 21 s de más por órbita, porque no tiene en cuenta el achatamiento.
- Dependencias: T-2.7 para la sombra; T-6.1 para la visibilidad.

**T-7.4 Módulo de métricas**

- Descripción: RMS, máximo, percentiles y ángulo de error de actitud (sección 6.8).
- Criterios de aceptación: pruebas con valores conocidos.
- Dependencias: T-1.9.

**T-7.5 Generador de reportes**

- Descripción: reporte por caso con modelo, supuestos, configuración, métricas y gráficas.
- Criterios de aceptación: reporte generado de forma automática para cada caso de validación.
- Resultado: `tools/generate_validation_reports.py` genera todos los reportes salvo dos, que tienen su propio programa: el de satélites reales (`tools/compare_real_orbits.py`), porque hay que descargar los datos, y el de velocidad (`tools/benchmark_orbit.py`), porque depende de la computadora.
- Dependencias: T-7.4.

**T-7.6 Benchmark BM-01**

- Descripción: medición del tiempo de una órbita a 400 km en una computadora de referencia.
- Criterios de aceptación: resultado documentado con especificaciones de la computadora (NFR-001).
- Resultado: el [reporte de velocidad](validacion/velocidad.md) mide desde la órbita sola hasta todos los subsistemas con B-dot cada segundo. Ese último caso tarda 6,3 s con la portátil enchufada. Con batería tardó 8,2 s, y en algunas ejecuciones pasó de 10 s. Si además se usan la gravedad de grado 20 y la atmósfera NRLMSISE-00, que son opcionales, tarda 14 s y no cumple la meta.
- Dependencias: T-2.9.

**T-7.7 Documento de verificación y validación**

- Descripción: [documento](verificacion.md) que sigue la estructura de NASA-STD-7009B con el plan, los casos y los resultados.
- Criterios de aceptación: revisado por el asesor.
- Resultado: documento completo. Falta la revisión del asesor (D-08).
- Dependencias: T-7.5, todos los casos VAL.

**T-7.8 Análisis de sensibilidad**

- Descripción: efecto de cada dato supuesto del satélite en la energía, la temperatura, la órbita y el enlace, uno cada vez.
- Criterios de aceptación: [reporte](validacion/sensibilidad.md) con el intervalo de cada dato, su origen y su efecto.
- Dependencias: T-8.2.

**T-7.9 Comparación con satélites reales**

- Descripción: predicción de la órbita de CubeSats 3U a partir de un estado medido, comparada con los estados medidos del día siguiente.
- Criterios de aceptación: VAL-ORB-05, con el límite fijado antes de descargar los datos, y [reporte](validacion/reales.md).
- Dependencias: T-2.9.

### Épica E8. Interfaz y uso (Semestre 4)

**T-8.1 Interfaz de línea de comandos**

- Descripción: comandos `run`, `validate` y `report` para ejecutar, validar y reportar escenarios. Un criterio que no se cumple se muestra, pero no es un error del comando.
- Criterios de aceptación: `odss run escenario.toml` produce resultados y reporte.
- Dependencias: T-1.8, T-1.9.

**T-8.2 Escenarios de ejemplo**

- Descripción: un escenario por órbita de referencia, documentado, con todos los subsistemas y el mismo satélite. El [reporte de órbitas](validacion/orbitas.md) los compara.
- Criterios de aceptación: cada escenario se ejecuta sin errores en la integración continua.
- Dependencias: T-8.1.

**T-8.3 Cuaderno de uso en Python**

- Descripción: ejemplos en cuadernos para usuarios que no quieran usar la línea de comandos.
- Criterios de aceptación: se ejecuta de principio a fin en Google Colab.
- Dependencias: T-8.2.

### Épica E9. Documentación de tesis (Semestres 1 a 4)

**T-9.1 Anteproyecto**

- Descripción: documento en LaTeX (`anteproyecto.tex`).
- Criterios de aceptación: aprobado por el asesor.
- Resultado: borrador completo, fuera del repositorio. Falta la aprobación del asesor (D-08).
- Dependencias: D-08.

**T-9.2 Capítulo de marco teórico**

- Descripción: desarrollo de las secciones 6.1 a 6.8 con referencias.
- Criterios de aceptación: cada ecuación tiene referencia y supuestos.
- Resultado: borrador con 59 ecuaciones y 39 supuestos. Una tabla indica la fuente, los supuestos y el módulo de cada ecuación. Falta la revisión del autor.
- Dependencias: T-9.1.

**T-9.3 Capítulo de diseño**

- Descripción: arquitectura, contratos, decisiones y riesgos del PDR y TDR.
- Criterios de aceptación: coincide con el código en la versión final.
- Resultado: borrador comparado con el código: mensajes, interfaces, carpetas y constantes. Falta la revisión del autor.
- Dependencias: T-1.7.

**T-9.4 Capítulo de validación**

- Descripción: resultados de VAL y BM, con tablas y gráficas.
- Criterios de aceptación: cada resultado se puede reproducir con su configuración.
- Resultado: borrador con los archivos, las huellas y el identificador de cada comparación. Falta la revisión del autor.
- Dependencias: T-7.7.

**T-9.5 Conclusiones y trabajo futuro**

- Descripción: resumen de resultados, limitaciones y mejoras, incluida la aceleración en C/C++.
- Criterios de aceptación: aprobado por el asesor.
- Resultado: borrador. Faltan la revisión del autor y la aprobación del asesor (D-08).
- Dependencias: T-9.4.

---

## 9. Cronograma por semestre

| Semestre | Épicas | Hitos |
|---|---|---|
| 1 | E0, E1, E2 (hasta T-2.5) | Núcleo funcional, órbita con J2 y arrastre, pruebas automatizadas. |
| 2 | E2 (T-2.6 a T-2.9), E3, E7 (T-7.1, T-7.2, T-7.3 sombra, T-7.4) | Propagador completo, actitud con B-dot, comparación con Basilisk, primera validación. |
| 3 | E4, E5, E6, E7 (T-7.3 visibilidad) | Subsistemas de energía, térmico y comunicaciones en versión básica. |
| 4 | E7 (completo), E8, E9 | Validación completa, interfaz, documento final y defensa. |

Si el tiempo no alcanza, el orden de recorte es: térmico de nodos múltiples (T-5.2), tercer cuerpo de la Luna (parte de T-2.8), y la interfaz de línea de comandos (T-8.1) se reemplaza por un cuaderno.

---

## 10. Preguntas abiertas

1. Asesor de tesis (D-08).
2. Fechas de inicio y del PDR (D-17).
3. Reglas del programa de posgrado sobre el uso de inteligencia artificial en la tesis. La UNAM recomienda indicar los contenidos generados y especificar su uso en la metodología ([recomendaciones de 2025](https://iagen.unam.mx/recursos/Recomendaciones_IAGEN_UNAM_2025.pdf)).
4. Límites de VAL-ORB-01 y VAL-ACT-02. Se cumplen, con 1,4 cm y 0,017°, pero falta acordarlos con el asesor.

---

## 11. Referencias

Estas referencias deben verificarse (editorial, edición, año y DOI) antes de citarse en la tesis.

- Vallado, D. A. (2013). *Fundamentals of Astrodynamics and Applications* (4.ª ed.). Microcosm Press.
- Montenbruck, O., & Gill, E. (2000). *Satellite Orbits: Models, Methods and Applications*. Springer.
- Markley, F. L., & Crassidis, J. L. (2014). *Fundamentals of Spacecraft Attitude Determination and Control*. Springer.
- Sidi, M. J. (1997). *Spacecraft Dynamics and Control*. Cambridge University Press.
- Wertz, J. R., & Larson, W. J. (Eds.) (1999). *Space Mission Analysis and Design* (3.ª ed.). Microcosm / Kluwer.
- Gilmore, D. G. (Ed.) (2002). *Spacecraft Thermal Control Handbook*. AIAA.
- Patel, M. R. (2004). *Spacecraft Power Systems*. CRC Press.
- Kenneally, P. W., Piggott, S., & Schaub, H. (2020). Basilisk: A flexible, scalable and modular astrodynamics simulation framework. *Journal of Aerospace Information Systems*, 17(9), 496-507. https://doi.org/10.2514/1.I010762.
- Vallado, D. A., Crawford, P., Hujsak, R., & Kelso, T. S. (2006). Revisiting Spacetrack Report #3. *AIAA 2006-6753*.
- Pavlis, N. K., et al. (2012). The development and evaluation of the Earth Gravitational Model 2008 (EGM2008). *Journal of Geophysical Research*.
- Lemoine, F. G., et al. (1998). *The Development of the Joint NASA GSFC and the National Imagery and Mapping Agency (NIMA) Geopotential Model EGM96*. NASA/TP-1998-206861. Coeficientes tomados de GMAT.
- Picone, J. M., Hedin, A. E., Drob, D. P., & Aikin, A. C. (2002). NRLMSISE-00 empirical model of the atmosphere: Statistical comparisons and scientific issues. *Journal of Geophysical Research*, 107(A12). https://doi.org/10.1029/2002JA009430. Traducido de la [versión en C de Dominik Brodowski](https://git.linta.de/~brodo/nrlmsise-00.git/), de dominio público.
- IAGA (2024). *International Geomagnetic Reference Field: 14th generation*. Coeficientes publicados por NOAA NCEI.
- Alken, P., et al. (2021). International Geomagnetic Reference Field: the thirteenth generation. *Earth, Planets and Space*.
- Stephens, G. L., et al. (2012). An update on Earth's energy balance in light of the latest global observations. *Nature Geoscience*, 5.
- Stephens, G. L., et al. (2015). The albedo of Earth. *Reviews of Geophysics*, 53.
- NASA Goddard Space Flight Center (1995). [GD-AP-2301, *Earth Orbit Environmental Heating*](https://extapps.ksc.nasa.gov/Reliability/Documents/Preferred_Practices/2301.pdf). Intervalos del albedo y del infrarrojo terrestre.
- NASA (2024). NASA-STD-7009B, *Standard for Models and Simulations*.
- Heidt, H., et al. (2000). CubeSat: A new generation of picosatellite for education and industry low-cost space experimentation. *SmallSat Conference*.
- Cal Poly. *CubeSat Design Specification*. Revisión vigente.
- Planet Labs PBC. [*Planet Public Orbital Ephemerides*](https://ephemerides.planet-labs.com/). Licencia CC BY-NC 4.0.
- UCAR COSMIC Program. [Datos de Spire contratados por NOAA](https://data.cosmic.ucar.edu/gnss-ro/spire/noaa/nrt/), órbitas `leoOrb`.
- Foster, C., Hallam, H., & Mason, J. (2015). [Orbit determination and differential-drag control of Planet Labs CubeSat constellations](https://arxiv.org/abs/1509.03270). Exactitud de las órbitas de Planet.
- Orekit (CS GROUP). Biblioteca abierta de astrodinámica. https://www.orekit.org
- GMAT (NASA). Herramienta abierta de diseño de misiones. https://github.com/nasa/GMAT
- AVSLab. *Basilisk*. https://github.com/AVSLab/basilisk
