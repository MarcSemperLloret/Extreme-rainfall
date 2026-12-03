# Desviaciones del protocolo v2 (`protocolo_escalado_v2.json`, sha256 5090675f…)

El protocolo fijado no se edita. Cada desviación se anota aquí, con su fecha, **antes** de leer los valores afectados.

## D1 · 17 de octubre de 2026 · Ampliar todas las fuentes hasta la fecha más reciente disponible

**Petición del autor:** "de todas las fuentes que lo permitan deberíamos tener datos hasta hoy; cuanto más podamos comprobar, mejor".

**Texto fijado:** XEMA 2009–2025; AVAMET 2019 – 9 de diciembre de 2025; LI del 4 de julio de 2024 al 9 de diciembre de 2025 (réplica); OPERA 2013–2023; ERA5 y OISST sin fecha final explícita.

**Desviación:** la **réplica independiente** (clasificación por rayos) se amplía hasta la última fecha disponible de cada fuente, y la temperatura de rocío de ERA5 y la temperatura del mar de OISST cubren el mismo periodo. El análisis principal (radar, 2013–2023) **no cambia**.

| Fuente | Periodo fijado | Periodo ampliado | Estado (17 de octubre de 2026) |
| --- | --- | --- | --- |
| XEMA (35, 72, 32, 33) | 2009–2025 | 2009 – octubre de 2026 (octubre parcial, hasta el día de la descarga) | 2026 en descarga (`xema_2026.json`) |
| MTG-LI | 4 jul 2024 – 9 dic 2025 | 4 jul 2024 – 15 oct 2026 | 2026 en descarga (`li_2026.json`, configuración `li_integral_v2_2026.json`) |
| AVAMET | 2019 – 9 dic 2025 | sin cambio por ahora | **No hay datos de 2026**: la exportación de origen termina el 9 de diciembre de 2025. Hace falta una exportación nueva de AVAMET |
| ERA5 (superficie y niveles, incluida la temperatura de rocío a 2 m) | — | hasta 6 días antes de la descarga | 2026 en cola (`era5_2026.json`) |
| OISST | — | hasta el 16 de octubre de 2026 | **Descargado**: 289 días (275 definitivos y 14 provisionales de NOAA). El servidor PSL daba 503, así que se usó NCEI |
| AEMET diario | (fuera del protocolo; comparación) | 1 enero – 12 octubre 2026 | **Descargado** (`aemet_2026.json`) |
| OPERA | 2013–2023 (principal) | sin cambio | 2026 **no descargado**: el formato ODIM de 2026 no pasa la validación del descargador ("ODIM reflectivity/quality structure needs review"). No hace falta para el protocolo, porque el radar posterior a 2023 no se usa |

**Actualización de AVAMET (17 de octubre de 2026, noche):**
- El autor autorizó la **descarga masiva** desde AVAMET.
- Se usa el cliente del artículo 1 con un lector propio, porque AVAMET añadió la columna `vent vel_raf` (racha de viento).
- La descarga va en dos tramos: primero del 11 de diciembre de 2025 al 16 de octubre de 2026, y después **2019 – 9 de diciembre de 2025 de nuevo**, para tener un conjunto homogéneo de una sola fuente.
- La exportación antigua, `avamet_all_2019_2025_0930`, queda como control de calidad.
- **AVAMET entra en la réplica hasta el 16 de octubre de 2026**, y el conjunto final de AVAMET para todo el análisis será la descarga nueva.

**Consecuencias declaradas:**
1. La réplica por rayos pasa a usar **XEMA del 4 de julio de 2024 al 15 de octubre de 2026** (unos 27 meses) y **AVAMET del 4 de julio de 2024 al 9 de diciembre de 2025**. Si llega una exportación de AVAMET de 2026, se añade **antes** de ejecutar la réplica, con una nota aquí.
2. Los días con OISST provisional se marcan y se excluyen en una sensibilidad.
3. Octubre de 2026 en XEMA está incompleto: se usa solo hasta el último día completo descargado.

**AVAMET, conjunto final (18 de octubre de 2026):** `../manuscrito8/conveccion/data/processed/avamet_2019_2026-10-16.parquet` (sha256 092872c2…). Abarca del 1 de enero de 2019 al 16 de octubre de 2026, con 778 estaciones. Los 17 días sin datos del origen están en el manifiesto. **Sustituye** a `avamet_2019_2025` como fuente de AVAMET en todo el protocolo v2. El control de calidad está en `../manuscrito8/conveccion/results/control_avamet_diario/INFORME.md`.

## D2 · 18 de octubre de 2026 · Estado de validación de XEMA (`codi_estat`)

**Hallazgo al preparar los datos (paso A), antes de calcular ninguna estadística de escalado:** Meteocat publica tres marcas: `V` (validado), `T` (provisional) y **vacío** (sin validar todavía). El vacío crece desde 2022 y en **2024 es casi el 100 %**: 3,19 millones de lecturas de precipitación vacías frente a 22.720 `V`. No aparece ningún código de "no válido". La primera versión del paso A aceptaba solo `V` y perdía casi todo 2024 (861 intervalos húmedos) y media 2025.

**Regla (el protocolo no la fijaba):** se aceptan `V`, `T` y vacío. Cualquier otro código se descarta; solo aparece `00:00` en temperatura, que es un error de formato. Los filtros físicos y de vecinos del protocolo se aplican igual. Se añade una **sensibilidad solo con intervalos `V`** (columna `val` en las tablas del paso A).

## D3 · 18 de octubre de 2026 · Detalles de implementación que el protocolo dejaba abiertos (fijados antes de calcular ninguna tasa)

1. **Número de clases de temperatura de rocío:** el protocolo pide clases de igual tamaño con ≥ 300 intervalos y un mínimo de 5, pero no fija un máximo. Se usa **n = min(20, ⌊N/300⌋)**, que es lo habitual en la literatura (unas 20 clases) y evita clases demasiado pequeñas para estimar el P99. Si n < 5, la celda es "no concluyente".
2. **Ruptura (gancho):** se busca la de mínimo error cuadrático entre las clases 3 a n−2. Se elige entre uno y dos tramos por BIC. La tasa principal es la del tramo inferior.
3. **Bootstrap:** 1000 réplicas por días en las celdas principales: P99, 30 min, todas las estaciones, por región × {conjunta, convectiva, estratiforme}, para radar y rayos, más las diferencias de H1. En las celdas secundarias, 200 réplicas.
4. **Controles negativos:** 200 permutaciones, cada una con un intervalo bootstrap de 100 réplicas. Criterio: el intervalo incluye 0 en ≥ 95 % de las permutaciones (el protocolo no fijaba las réplicas por permutación).
5. **H2:** regresión logística (convectiva frente a estratiforme) sobre la temperatura de rocío, con intervalo bootstrap por días (1000).
6. **Q2:** el P99 conjunto se reconstruye en cada clase como mezcla ponderada de las dos distribuciones por tipo, con la fracción convectiva fija en su media global (pesos f̄/f_clase y (1−f̄)/(1−f_clase)). La parte explicada es (tasa observada − tasa con fracción fija) / (tasa observada − media de las tasas por tipo).
7. **Q3, estación "costera":** el centro del píxel OISST de mar más cercano está a ≤ 32,5 km, es decir, unos 20 km hasta la costa más medio píxel de 0,25°. Se usa la temperatura del mar del día anterior en ese píxel.
8. **Escala de rocío alternativa (1 h y 6 h):** requiere volver a ejecutar el paso A con esas ventanas. Se añaden las columnas `td_prev1h` y `td_prev6h`, sin cambiar nada más.

## D4 · 18 de octubre de 2026 · Control negativo de la temperatura de rocío mal especificado (antes de ver ninguna tasa real)

**Texto fijado:** temperatura de rocío barajada dentro de región × estación × mes; la tasa debe anularse (el intervalo incluye 0) en ≥ 95 % de las 200 permutaciones.

**Lo que mostró la primera prueba**, con solo tasas sobre datos permutados y ninguna tasa real calculada:

| Región | Permutación completa dentro de la región (10 réplicas) | Permutación dentro del mes (10 réplicas) |
| --- | --- | --- |
| ES51 (XEMA) | −0,15 a +0,14 %/°C | +2,1 a +2,5 %/°C |
| ES52 (AVAMET) | −0,23 a +0,17 %/°C | +0,5 a +2,2 %/°C |

**Diagnóstico:** al barajar dentro del mes, cada intervalo conserva una temperatura de rocío propia de su mes. La covariación **entre meses** de humedad e intensidad (el ciclo estacional) sobrevive, y la tasa no puede anularse. El control mezclaba dos cosas: un error del código y el componente estacional real. **La permutación completa sí se anula**, así que el código no fabrica escalado.

**Desviación:**
1. El control que **habilita los resultados** pasa a ser la **permutación completa dentro de la región** (200 permutaciones × 100 réplicas, mismo criterio del 95 %).
2. La **permutación dentro del mes** se calcula y se publica como **diagnóstico del componente estacional**: tasa media e intervalo sobre las 200 permutaciones. No es una condición de paso.
3. El control de tipos barajados (H1) no cambia.
4. **Interpretación declarada de antemano:** la tasa con todas las estaciones juntas incluye un componente estacional de unos 1–2 %/°C. El artículo dará siempre, junto a ella, las **tasas por estación** (que ya estaban previstas como secundarias) y no atribuirá a la termodinámica la parte que explica el ciclo estacional.

## D5 · 18 de octubre de 2026 · Los controles negativos fallan con el estimador fijado; se revisa el estimador (antes de ver ninguna tasa real)

**Resultado de los controles con el estimador original** (una o dos rectas elegidas por BIC, pendiente del tramo inferior, clases de igual tamaño propias de cada grupo; fichero `controles_estimador_v1_FALLIDO.json`):

| Control | Intervalos que incluyen 0 | ¿Pasa? |
| --- | --- | --- |
| ES51, rocío barajado (completo) | 92 % | No |
| ES51, tipos barajados (H1) | 99,5 % | Sí |
| ES52, rocío barajado (completo) | 95,5 % | Sí |
| ES52, tipos barajados (H1) | 77 % | No |
| Diagnóstico estacional (rocío barajado dentro del mes) | ES51 +2,25 %/°C (2,01–2,48); ES52 +1,60 %/°C (0,66–2,47) | — |

**Diagnóstico:** buscar la ruptura de mínimo error y elegir el modelo por BIC **sobreajusta**:
- sobre datos sin relación real produce a veces pendientes distintas de cero (ES51, 92 %);
- la elección depende del tamaño de muestra, así que el conjunto y la subclase convectiva acaban con especificaciones distintas y el contraste H1 queda sesgado (ES52, 77 %).

El protocolo prevé revisar el estimador y repetir los controles si fallan.

**Estimador revisado:**
1. **Tasa = pendiente de una sola recta** de log(percentil) frente a la mediana de la temperatura de rocío por clase, sobre todas las clases. Sin elección de ruptura.
2. **Clases comunes en H1, H3 y Q2:** dentro de cada región × periodo, los cortes de temperatura de rocío son los cuantiles de igual tamaño **del conjunto** (n = min(20, ⌊N/300⌋)). Los tipos usan esos mismos cortes, se descartan las clases con menos de 300 intervalos del tipo, y hacen falta al menos 5 clases.
3. La **ruptura (gancho)** se estima solo como **descripción** (dos rectas por BIC, sobre el conjunto) y no entra en ningún contraste.
4. En las celdas de un solo grupo (secundarias), clases de igual tamaño propias y una sola recta.
5. Los controles se repiten completos con este estimador (200 permutaciones × 100 réplicas). **Si vuelven a fallar, no se calculan los resultados** y se vuelve a revisar.

**Adenda a D5 (18 de octubre de 2026, antes de lanzar los controles repetidos): criterio de paso.** Si el intervalo bootstrap está bien calibrado, incluye 0 en el 95 % de las permutaciones *en esperanza*. Con 200 permutaciones, la proporción observada fluctúa (desviación típica ≈ 1,5 puntos) y "≥ 95 %" fallaría casi la mitad de las veces aunque todo fuera correcto. El criterio pasa a ser **no estar significativamente por debajo del 95 %**: proporción ≥ 0,95 − 1,96·√(0,95·0,05/200) = **0,92**. Con este criterio, el estimador original seguiría fallando en ES52-H1 (0,77), así que la revisión del estimador se mantiene. Se aplica a los controles repetidos y a cualquier repetición posterior.

## D6 · 18 de octubre de 2026 · Calibración de los intervalos con la distribución nula (antes de ver ninguna tasa real)

**Controles repetidos con el estimador D5** (`controles_estimador_v2.json`): ES51-rocío 0,885 (falla), ES51-H1 0,97, ES52-rocío 0,94 y ES52-H1 0,98. El diagnóstico estacional (rocío barajado dentro del mes) da **+3,97 %/°C en ES51 y +6,95 %/°C en ES52**: el ciclo estacional por sí solo produce una pendiente del orden de Clausius–Clapeyron, lo que refuerza D4.4 (las tasas por estación son imprescindibles).

**Diagnóstico del fallo de ES51** con solo datos permutados: la pendiente nula no está sesgada (media 0,020, DT 0,078 en 40 permutaciones; desplazamiento del bootstrap 0,007). Pero el error típico del bootstrap por días (unos 0,070) es algo menor que la dispersión nula real. Los bloques de 3 días o de una semana no lo cambian (0,067–0,070). Además, el control usaba solo 100 réplicas por permutación.

**Desviación:**
1. Los intervalos de todas las tasas de escalado de una región se **calibran con la distribución nula**: semianchura × k, con k = max(1, DT de las estimaciones con permutación completa / error típico medio del bootstrap). k se estima con **100 permutaciones independientes** (y error típico bootstrap de 100 réplicas en 20 de ellas), y nunca es menor que 1.
2. El control que habilita los resultados se repite con **200 permutaciones nuevas**, distintas de las usadas para estimar k, aplicando ya los intervalos calibrados. Criterio: cobertura ≥ 0,92.
3. El control de tipos (H1) ya pasaba con el estimador D5 en ambas regiones, y se mantiene ese resultado.
4. **Si este control vuelve a fallar, se para el análisis** y se informa al autor antes de seguir.

## D7 · 18 de octubre de 2026 · Ejecución de las dos sensibilidades pendientes (después de ver las tasas principales)

**Contexto:** el protocolo v2 declara dos sensibilidades que no se calcularon junto a los resultados principales: la **regresión cuantílica (τ = 0,99)** y la **temperatura de rocío a 2 m de ERA5** en lugar de la de estación. Se calculan **después de ver las tasas principales**, así que se presentan como sensibilidades y no pueden cambiar la conclusión principal ni el contraste de hipótesis.

**Detalles de implementación (fijados antes de calcularlas):**
1. **Regresión cuantílica:** log(p30) frente a la temperatura de rocío de las 3 h previas, τ = 0,99 (statsmodels `QuantReg`). Tasa = 100·(e^b − 1). Intervalos con 200 réplicas de bootstrap por días y el factor k de D6. Se calcula para las celdas principales (región × clasificador × conjunta/convectiva/estratiforme) y para la conjunta de todos los años.
2. **ERA5:** se toma el punto de rejilla de 0,25° más cercano a cada estación, sin máscara de tierra. El valor de cada intervalo es la media de las 3 horas ERA5 h con inicio − 3 h ≤ h < inicio, y se exigen las tres. Con el estimador por intervalos de D5, se calcula para la conjunta de todos los años, para cada estación del año y para las celdas principales.
3. **Comparación justa:** para cada celda se recalcula también la tasa con la temperatura de rocío **de estación** sobre **los mismos intervalos** que tienen ERA5.
4. **Cobertura parcial:** la cola de descarga de ERA5 no está completa a esta fecha. Faltan, entre otros, de diciembre de 2010 a 2013 y de 2023 a 2025 (`era5_cobertura.json`). La sensibilidad se calcula con los meses disponibles y **se repetirá con la serie completa** cuando termine la descarga. Hasta entonces se informa como parcial.

**Actualización de D7 · 24 de octubre de 2026:** repetida la comparación con los 214 meses disponibles, del 1 de enero de 2009 al 11 de octubre de 2026 a las 23:00 UTC: 155.832 horas consecutivas, sin huecos ni valores de rocío ausentes en la extracción. Todos los meses de 2009–2025 están completos; los días de estaciones posteriores al límite de ERA5 se excluyen de las dos fuentes. Se conservan el estimador, las 200 réplicas por día, las semillas 5000–5021 y el factor D6. Como en D7 original, los intervalos de rocío se estiman por separado para cada subconjunto y fuente: no se repiten los contrastes H1–H3 con intervalos comunes. Se recalculan 22 celdas, con 200 réplicas finitas por fuente y celda; la regresión cuantílica y los resultados principales no cambian. Se guardan réplicas, comparación anterior/nueva y hashes en `resultados/comprobacion_era5_20261024/`. El bloque pendiente de niveles de abril de 2009 no interviene: D7 utiliza exclusivamente rocío de superficie. Informe: `INFORME_COMPROBACION_ERA5_20261024.md`.

## D8 · 18 de octubre de 2026 · Corrección de un error: XEMA 2026 quedaba fuera de la tabla de análisis

**Detección:** al calcular la sensibilidad de ERA5 (D7), la celda de Cataluña con rayos salía vacía para 2026. **Causa:** en `c_tabla.py`, la completitud anual de XEMA dividía los intervalos válidos entre los del año entero (17 520). Para 2026, con datos solo hasta el 17 de octubre, ninguna estación llegaba al 80 % (máximo 0,79) y se descartaba todo el año. AVAMET calcula la completitud por meses y no se ve afectada.

**Consecuencia en los resultados ya calculados (18 de octubre, commit 0556381):** la réplica con rayos en ES51 solo cubría de julio de 2024 a diciembre de 2025 (18 meses, no 27), y la conjunta de ES51 de todos los años terminaba en 2025. Lo demás (radar 2013–2023 y toda ES52) no cambia.

**Corrección:** el denominador del último año pasa a ser el número de intervalos hasta la última lectura descargada (17 de octubre de 2026, 17:00). Esto es lo que dice la regla del protocolo: "≥ 80 % de **sus** intervalos". Se rehace toda la cadena: tabla → controles negativos → calibración D6 → resultados → Q3 → sensibilidades D7 → figuras. **Los controles vuelven a ser la condición para calcular resultados.** Los resultados anteriores se archivan en `c_escalado/previo_D8_sin_xema2026/` y la diferencia se documenta.

## D9 · 19 de octubre de 2026 · Análisis de robustez pedidos en la revisión interna (después de ver los resultados)

**Contexto:** al revisar el manuscrito como lo haría un revisor externo salieron cuatro objeciones previsibles. Los análisis para responderlas se deciden **después de ver los resultados**, así que se presentan como **robustez y diagnóstico, no como contrastes**: no cambian H1–H3 ni los p-valores.

**Especificación, fijada antes de calcular:**
1. **Confusión espacial.**
   - (a) **Escalado normalizado por estación:** la intensidad de cada intervalo se divide por el P99 de la propia estación (todas sus estaciones del año y años). Después se aplica el estimador D5 (conjunta, todos los años, por región y por estación del año).
   - (b) **Diagnóstico de permutación dentro de la estación meteorológica:** la temperatura de rocío se baraja entre intervalos de la misma estación y del mismo mes del año (análogo al diagnóstico dentro del mes de D4). Se usan 100 permutaciones y se informa la media y el intervalo 2,5–97,5 %.
2. **Descomposición Q2 dentro de cada estación del año:** el mismo método Q2 aplicado por separado a MAM, JJA, SON y DJF, con los dos clasificadores. Las celdas con menos de 5 clases de 300 intervalos son no concluyentes.
3. **Sensibilidad del clasificador por rayos:** los intervalos se reclasifican con todas las combinaciones de estas opciones, y se recalculan las tasas por tipo y Q2:
   - radio convectivo de 5 o 20 km (principal: 10 km);
   - al menos 2 destellos (principal: 1);
   - ambiguos tratados como convectivos o como estratiformes.
4. **Prueba sintética de la circularidad del radar:**
   - **Datos simulados:** una mezcla de dos tipos de lluvia que escalan exactamente a CC (7 %/°C). La fracción convectiva sigue la curva logística observada con rayos y las intensidades se generan con distribuciones lognormales ajustadas a los datos con rayos.
   - **Clasificación por radar:** se aplica un clasificador "radar" que usa la reflectividad Z = 200 R^1,6, con R igual a la intensidad máxima del intervalo, más un error lognormal y los umbrales 35/45 dBZ.
   - **Clasificación por rayos:** se aplica un clasificador "rayos" que acierta el tipo real con una tasa de error del 15 %.
   - **Qué se compara:** las tasas por tipo que recupera cada clasificador.
5. **Mapa de la zona de estudio** (figura nueva).

Todo se calcula sobre la tabla posterior a D8 y con los controles ya superados.

**Adenda a D9.4 (antes de ejecutar la simulación completa).** Una prueba con una sola simulación mostró dos defectos de la especificación:
- **El recorte en 0,2 mm cambia la tasa verdadera.** El recorte elimina una parte de la distribución que depende de la temperatura de rocío, y la tasa recuperada con las etiquetas verdaderas quedaba en 5–6 %/°C en lugar de 7. Se quita el recorte, para que la referencia sea exactamente CC.
- **Un error simétrico del 15 % no es realista para los rayos.** Convierte en "convectiva" el 15 % de la lluvia estratiforme, que es mayoritaria. Los rayos fallan sobre todo por defecto: convección sin rayos detectados.
- **Corrección:** el error principal pasa a ser asimétrico (15 % de convectivas no detectadas y 2 % de falsas convectivas). El simétrico del 15 % se mantiene como peor caso.

**Corrección de implementación en D9.1a (19 de octubre de 2026):** en las tasas normalizadas por tipo, la estimación puntual usaba las clases de la muestra conjunta, pero el bootstrap re-agrupaba la submuestra de cada tipo. Por eso algunas estimaciones caían fuera de su propio intervalo. Se corrigió para que el bootstrap use las clases de la muestra conjunta remuestreada, como en `c_escalado.primary`, y se repitieron las 12 celdas. Las estimaciones puntuales no cambian.

**Comprobación de calidad de MTG-LI (19 de octubre de 2026):**
- **El cambio en la confianza.** Hasta marzo de 2025 el producto L2 LFL es preoperacional (`disposition_mode` T) y `flash_filter_confidence` está vacía. Desde abril de 2025 es operacional (O), y el 76–99 % de los destellos tienen confianza 0.
- **Esos destellos no se comportan como ruido.** El número mensual de destellos no salta en abril de 2025 (enero de 2025: 17 210; enero de 2026: 15 379). Además, la proporción de destellos aislados (ningún otro a menos de 20 km y ±10 min) es la misma: 1–4,5 % con confianza 0 frente a 0,7–3,8 % en la fase preoperacional.
- **Decisión:** se mantiene la regla del protocolo (todos los destellos). Filtrar por confianza solo sería posible desde abril de 2025 y rompería la homogeneidad del periodo.

**Nota de datos sobre OPERA (19 de octubre de 2026, sin efecto apreciable).** Al corregir el descargador de OPERA para 2026 se vio que la vía ODIM ponía el origen de la rejilla medio píxel desplazado: las esquinas ODIM son centros de píxel. En el periodo de radar del artículo 9 afecta a **32 mapas de un solo día (17 de mayo de 2013)**, desplazados 1 km, frente a un radio de búsqueda de 6 km. No se rehace la clasificación. También se comprobó que todos los píxeles con eco tienen calidad válida, así que la regla `0 ≤ q ≤ 1` del lector no descarta eco real.

**Nota sobre el paralaje de MTG-LI (19 de octubre de 2026, detectado en el artículo 11).** Las posiciones L2 de MTG-LI no están corregidas de paralaje. Sobre la zona de estudio, los destellos aparecen de media unos 8–9 km al norte y algo al este de los núcleos de radar, lo que equivale a una altura de emisión de unos 8 km. La regla de rayos del artículo 9 (10 km, ±10 min) clasifica, por tanto, con un desplazamiento sistemático. Lo esperable es que pase intervalos convectivos a ambiguos (y algunos ambiguos a convectivos), más que a estratiformes, porque la regla estratiforme exige que no haya ningún destello a 30 km. No se sabe en qué sentido afecta a las tasas por tipo. **Pendiente:** sensibilidad con destellos corregidos de paralaje (altura de 8 km) para la réplica con rayos.

## D10 · 20 de octubre de 2026 · Clasificadores comparados sobre el mismo periodo (después de ver los resultados)

**Motivo:** la principal limitación del artículo es que radar (2013–2023) y rayos (julio de 2024 – octubre de 2026) cubren años distintos. Además, el artículo 11 muestra que un 9–11 % de la lluvia intensa no tiene rayos a 30 km, sobre todo de noche y en otoño, y el clasificador por rayos la etiqueta como estratiforme. Ahora se dispone del radar OPERA CIRRUS para el periodo de los rayos (lector `manuscrito11/codigo/opera_cirrus.py`; reflectividad máxima a 6 km por intervalo en `results/art11_rayos/b_radar/radar.parquet`).

**Especificación, fijada antes de calcular.** Se usan los intervalos con lluvia de la tabla del artículo 9 entre el 4 de julio de 2024 y el 15 de octubre de 2026. Se exige radar observado (3 mapas medidos y zmax6 finita) y se excluyen las estaciones con ecos falsos según la regla D1 del artículo 11, que solo usa el radar. Sobre **el mismo conjunto de intervalos** se aplican cuatro clasificadores:
1. **Rayos:** la regla del protocolo con posiciones L2.
2. **Rayos corregidos de paralaje:** altura de 8 km.
3. **Radar CIRRUS:** convectivo si zmax6 ≥ 45 dBZ, estratiforme si < 35 dBZ, ambiguo en medio.
4. **Combinado:** convectivo si hay destello (10 km, ±10 min) **o** zmax6 ≥ 45 dBZ; estratiforme si no hay destello (30 km, ±30 min) **y** zmax6 < 35 dBZ; ambiguo en el resto.

**Métricas** para cada región y clasificador:
- tasas conjunta, convectiva y estratiforme del P99 a 30 minutos, con clases comunes;
- diferencia conjunta − convectiva (H1);
- proporción del exceso explicada por el cambio de tipo (Q2);
- intervalos con 200 réplicas de bootstrap por días.

**Cómo se presenta:** son análisis de robustez, no contrastes.

**Lectura prevista:**
- Si el radar del mismo periodo reproduce el patrón del radar de 2013–2023 (convectiva por encima de CC y estratiforme casi plana), la diferencia entre clasificadores se debe al método y no a los años.
- Si el clasificador combinado mantiene una proporción explicada alta, el mecanismo resiste la presencia de lluvia convectiva sin rayos.

## D11 · 20 de octubre de 2026 · Escalado a escala de episodio (revisión simulada; después de ver los resultados)

**Motivo:** la interpretación de que el escalado regional "refleja la climatología" se apoya en los nulos dentro de la estación y el mes y en la normalización por estación, que se añadieron en D9. Un revisor puede objetar que la covariación de humedad e intensidad entre lugares y estaciones del año también es física de tipo CC.

**Especificación, fijada antes de calcular:**
1. **Clave:** para cada intervalo con lluvia, la estación meteorológica × el mes del año (los 12 meses, juntando todos los años).
2. **Anomalía de rocío:** td_prev3h menos la media de td_prev3h de los intervalos con lluvia de esa clave.
3. **Intensidad normalizada:** p30 dividido por el P99 de p30 de los intervalos con lluvia de esa clave. Las claves con menos de 100 intervalos se excluyen.
4. **Estimador:** el de D5 aplicado a (anomalía de rocío, intensidad normalizada), es decir, la pendiente del log P99 frente a la anomalía.
5. **Celdas:** conjunta de todos los años por región, más conjunta, convectiva y estratiforme con rayos (julio de 2024 – octubre de 2026). Bootstrap por días con 200 réplicas.
6. **Proporción Q2** en la versión con anomalías, con los rayos.

**Qué se informa:** es la mejor aproximación al **escalado a escala de episodio**, la que eliminan los nulos climatológicos. Se presenta como análisis de robustez, no como contraste.

## D12 · 20 de octubre de 2026 · Corrección de un error: la normalización por estación de D9.1a estaba sesgada

**Detección** (revisión simulada y D11): en D9.1a se dividía la intensidad por el P99 de cada estación, pero la temperatura de rocío **se dejaba sin centrar**. Las diferencias de rocío entre estaciones (y entre meses) quedan así sin la diferencia de intensidad que las acompañaba, y la pendiente se aplana de forma artificial.

**Comprobación:**

| Variante | ES51 | ES52 |
| --- | --- | --- |
| Normalizada por estación, rocío sin centrar (D9) | 5,0 | 9,2 |
| Normalizada y centrada por estación | 10,8 | 10,7 |
| Normalizada y centrada por estación × mes | 8,1 | 6,7–7,1 |

Si se normaliza por estación × mes sin centrar el rocío, la pendiente cae a 1,3.

**Consecuencias:**
- Son **erróneas**: las tasas "station-normalised" de D9 (tabla 1 del manuscrito y figura de atribución); las tasas normalizadas por tipo; y la frase "en Cataluña dominan las diferencias entre estaciones".
- **Siguen siendo válidos:** el nulo dentro del mes (que estaba declarado), el nulo dentro de la estación y el mes, las tasas por estación del año, la descomposición Q2 sin normalizar, las variantes del clasificador, la prueba sintética y D10.

**Corrección:** la normalización de D9.1a se sustituye por el **centrado conjunto**: anomalía de rocío e intensidad normalizada con la misma clave. Se dan dos niveles:
- por estación, que quita la geografía;
- por estación × mes del año (D11), que quita la geografía y el ciclo estacional y es la escala de episodio.

Para cada nivel: la conjunta de todos los años por región y, con rayos, conjunta, convectiva y estratiforme. Bootstrap por días con 200 réplicas.

**Nueva lectura:**
- La geografía **no** infla la tasa regional (centrar por estación la deja en 10,7–10,8).
- **Lo que la infla es el ciclo estacional:** a escala de episodio queda en 8,1 (ES51) y 7,1 (ES52).
- A escala de episodio, la lluvia de cada tipo según los rayos escala de forma compatible con CC (convectiva 8,6 y 8,3; estratiforme 6,8 y 6,1, con intervalos que incluyen 7). La conjunta de ES51 sigue algo por encima, y el cambio de tipo explica ese exceso (Q2 = 0,91).

## D13 · 20 de octubre de 2026 · Influencia temporal de la réplica LI y alcance de la interpretación

Análisis exploratorio solicitado tras la revisión del manuscrito, después de ver los resultados principales. La especificación previa al cálculo está en `PLAN_D13_ROBUSTEZ_TEMPORAL_20261020.md`: exclusión sucesiva de cada año, retirada del episodio de octubre de 2024, periodo operacional y ventana estacional común; bootstrap por días de pendientes y descomposición Q2. No modifica los contrastes H1–H3 ni utiliza ERA5. También se revisa la redacción para distinguir clases observacionales de tipos físicos, limitar la inferencia de la simulación y evitar presentar el centrado como una cota física demostrada.


## D14 · 24 de octubre de 2026 · Disponibilidad LI y dependencia entre días

Revisión exploratoria posterior a los resultados principales y D13. Plan fijado antes de cruzar disponibilidad y lluvia: `PLAN_D14_DISPONIBILIDAD_LI_20261024.md`. Se verifican SHA-256 y metadatos BODY/TRAIL de 834 TAR diarios y 122.172 ZIP originales, sin usar el número de destellos ni la lluvia para decidir disponibilidad. Se usan tiempos reales y sus uniones, incluidos desplazamientos de segundos respecto a horas redondas.

Tres selecciones con etiquetas originales: muestra completa, ventana amplia cubierta por BODY corroborados por TRAIL, y ventana con esa cobertura y además avisos L1b conocidos a cero y auxiliares conocidos OK. La ventana es [inicio − 30 min, inicio + 60 min). Paquetes sin BODY, sin corroboración o con tiempos invertidos no prueban ausencia de rayos. Se conservan D5 y Q2, con 1.000 réplicas emparejadas por día; la última selección también usa bloques móviles de 3 y 7 días de calendario, manteniendo días secos. Se retienen factores D6 para pendientes y diferencias, sin nueva calibración nula de cada selección/bloque; el cociente Q2 tiene intervalo descriptivo sin truncar.

Las diez celdas conservan 1.000 réplicas finitas. Con bloques de 7 días las reducciones son 3,0 (2,4–5,4) puntos porcentuales/°C en Cataluña y 6,5 (4,7–9,1) en Valencia. La selección filtrada por cobertura y metadatos retiene 196.816 y 369.544 intervalos. Se publican exclusiones por clase y mes y todos los escenarios fijados. Los resultados confirmatorios originales y D7 se conservan.

LI fue declarado operativo el 31 de octubre de 2024, no en abril de 2025 (Enno et al., 2026, DOI 10.5194/amt-19-6681-2026; metadatos locales y WMO OSCAR concordantes). D13 conserva su variante desde abril de 2025, interpretada como restricción temporal. La referencia nueva se verifica en editorial y Crossref. El protocolo con hash se describe como fijado internamente, sin afirmar un registro público demostrado.

Informe: `INFORME_DISPONIBILIDAD_LI_20261024.md`. Tablas: `manuscrito/latex/supp_disponibilidad_D14.tex`. Datos y réplicas: `resultados/disponibilidad_LI_D14_20261024/`. La auditoría comprueba soporte temporal y metadatos, no eficiencia de detección u homogeneidad instrumental.

## D15 · 24 de octubre de 2026 · Contraste emparejado entre clasificadores

Análisis exploratorio posterior a los resultados principales, D10 y D14. Plan fijado antes de calcular ninguna diferencia emparejada: `PLAN_D15_CONTRASTE_CLASIFICADORES_20261024.md`. Se conocían las estimaciones puntuales e intervalos marginales de D10. Misma muestra, etiquetas y estimador que D10; cada réplica evalúa los cuatro clasificadores sobre los mismos días. Familia principal de cuatro contrastes radar − LI (convectiva y estratiforme, por región) con Holm; 1.000 réplicas por día y 1.000 con bloques de 7 días; intervalos de percentiles sin factor D6, como D10.

Las estimaciones puntuales reproducen D10. Las cuatro diferencias son significativas tras Holm (p = 0,032; 0,018; 0,032; 0,004). Con bloques de 7 días, la diferencia convectiva de Cataluña incluye cero (−0,2 a 2,8); las otras tres no. El criterio fijado se cumple en las dos regiones (en Cataluña, por la clase estratiforme). La diferencia radar − LI en la reducción por mezcla no es detectable: 0,3 (−2,5 a 0,7) y −0,3 (−2,3 a 1,6).

Observación técnica: D10 sembraba el bootstrap con `hash((reg,cls))`, que cambia entre sesiones de Python, de modo que sus intervalos no son reproducibles bit a bit. D15 usa semillas fijas y sus intervalos sustituyen a los de D10 en la tabla 2. En algunas reducciones la estimación puntual queda cerca del extremo del intervalo de percentiles (distribución asimétrica del estimador por intervalos); se publican tal cual.

Resultados: `resultados/contraste_clasificadores_D15/` (results.json y réplicas). Código: `codigo/m_contraste_clasificadores.py`. El manuscrito cambia de título y de resumen para centrarse en este resultado.

## D16 · 24 de octubre de 2026 · Contraste entre clasificadores con control estacional

Exploratorio, posterior a D15, en respuesta a la objeción principal de la revisión simulada v3. Plan fijado antes de calcular: `PLAN_D16_CONTROL_ESTACIONAL_20261024.md`. Mismo estimador y remuestreo que D15 (1.000 réplicas por día) con dos variantes: centrado por estación × mes con estadísticos del registro completo, como D11 (se pierden 484 intervalos en Cataluña y 38.995 en Valencia por claves con menos de 100), y solo otoño sin transformar.

Resultados: la diferencia convectiva radar − LI desaparece con las dos variantes en ambas regiones (centrado −0,7 y 0,5; otoño 1,9 y −0,8, todos con intervalos que incluyen cero). La convectiva de radar contiene más invierno (10–11 % frente a 4–6 %). La diferencia estratiforme se mantiene en otoño (−3,6 y −7,5) y en Valencia con el centrado (−4,5, de −6,5 a −2,9); en Cataluña con el centrado es −1,1 (−3,4 a 0,2). **Criterio fijado: se cumple en Valencia y no en Cataluña.** La reducción por mezcla es positiva con los cuatro clasificadores en las dos variantes; con el centrado, en Valencia el radar da 2,0 (0,1 a 3,8) puntos más que LI.

El manuscrito cambia: el resumen, los resultados, la discusión y las conclusiones dejan de atribuir al radar un aumento de la pendiente convectiva y afirman solo el aplanamiento estratiforme y la persistencia de la mezcla. Tabla S17 generada por `codigo/p_suplemento_D16.py`; resultados en `resultados/control_estacional_D16/`.

## D17 · 24 de octubre de 2026 · Clasificadores de tipo publicado y estimador estandarizado por estación del año

Exploratorio. Plan fijado antes de calcular: `PLAN_D17_CLASIFICADORES_PUBLICADOS_20261024.md`. Sobre la muestra común de D10 se aplican emulaciones con LI de la regla de Da Silva y Haerter (5 km y ±10 min; estratiforme sin destellos a 300 km o, como variante, a 100 km en 180 min centrados) y de la regla por episodios de Molnar et al. (episodios separados por más de 2 h secas; convectivo si hay algún destello a ≤30 km durante el episodio o en los 30 min previos), junto con la regla LI del artículo y el radar. Conteos lejanos con `codigo/q_rayos_lejanos.py`; el dominio de destellos almacenado (34–43°N, 5°W–4°E) recorta el círculo de 300 km. Análisis en `codigo/r_clasificadores_publicados.py`, 1.000 réplicas emparejadas por día.

Criterios fijados: (1) rango convectivo > 3,5 %/°C: **se cumple en Valencia (5,2; 3,2–7,4) y no en Cataluña (2,6; 1,2–5,4)**; (2) el estimador estandarizado reduce el rango: **no se cumple** (1,9, de −0,5 a 4,0; 0,4, de −1,2 a 1,4); (3) reducción por mezcla positiva con los cinco clasificadores: **se cumple** en ambas regiones, pero su tamaño varía de 2,2 a 5,6 y de 2,5 a 8,7 puntos por grado.

Descriptivo, calculado después de ver los rangos: convectiva tipo Da Silva 6,1 y 3,4 frente a tipo Molnar 8,7 y 8,6, con diferencia emparejada 2,5 (0,7 a 5,1) y 5,2 (2,5 a 6,5). La afirmación anterior de que la contribución de la mezcla se puede comparar entre sistemas de observación se retira: solo su presencia es robusta. El manuscrito cambia de título y se reorganiza en torno a este resultado; tabla S18 por `codigo/s_suplemento_D17.py`.

## D18 · 24–25 de octubre de 2026 · Lluvia intensa sin rayos

Exploratorio. Plan fijado antes de calcular: `PLAN_D18_LLUVIA_SIN_RAYOS_20261024.md` (tras un piloto descriptivo del mismo día). Recuento de destellos en [inicio − 30, fin + 30 min] a 10, 30 y 50 km (`codigo/t_rayos_ventana30.py`; n30 coincide con b_rayos en los 849.715 intervalos). ERA5 en niveles solo tiene 850, 500 y 250 hPa: la isoterma de 0 °C se interpola linealmente en altura entre 850 y 500 hPa (desviación respecto al plan, que no especificaba el método). GridSat solo cubre 2024–2025. Código: `codigo/v_lluvia_sin_rayos.py`; 1.000 réplicas por episodios (P1–P3) y por días (P4).

Resultados (p30 ≥ 10 mm, 30 km): sin rayos el 8,8 % (5,7–13,0) en Cataluña y el 22,9 % (13,5–36,0) en Valencia; con el filtro de disponibilidad LI, 6,6 % y 15,7 %. De ellos, con eco ≥45 dBZ, 46 % y 52 %. La falta de rayos es mayor de noche (día − noche −0,06 y −0,14), lo contrario de un fallo de detección.

Rasgos (eco convectivo sin rayos frente a con rayo a 10 km): Valencia, cimas 26,7 K más cálidas (17,6–39,6) y CAPE 475 J/kg menor (182–766); en Cataluña la diferencia de cimas no se resuelve (−8,9 a 39,0). Descriptivo solo otoño: cimas +34 y +30 K, CAPE −313 y −463 J/kg en ambas regiones. La isoterma de 0 °C es algo más baja, no más alta.

Efecto en el escalado: quitar de la clase sin rayos los intervalos con eco convectivo baja su pendiente 1,2 y 2,6 puntos, pero quitar controles emparejados por p30 la baja 0,9 y 0,8; la diferencia, 0,25 (−0,9 a 1,4) y 1,8 (−1,1 a 3,3), no se resuelve. La descomposición en tres componentes añade 0,3 (0,05–0,7) y 0,8 (0,3–1,4) puntos a la reducción por mezcla.

**Criterios fijados:** efecto en el escalado, NO se cumple en ninguna región; rasgos de lluvia cálida, SÍ en Valencia y NO en Cataluña; fallo de detección, no se puede sostener (la falta de rayos es mayor de noche).

## D19 · 25 de octubre de 2026 · Reducción por mezcla sobre una población común

Exploratorio, en respuesta a la revisión externa simulada. Plan fijado antes de calcular: `PLAN_D19_MEZCLA_POBLACION_COMUN_20261025.md`. Código: `codigo/w_mezcla_comun.py`. Sobre los intervalos no ambiguos bajo las cinco reglas de D17 (63.243 en Cataluña y 94.200 en Valencia; ahí las tres reglas de rayos coinciden por construcción), las reducciones por mezcla varían entre reglas 4,3 (2,2–5,2) y 5,0 (2,4–7,3) puntos por grado, la menor siempre con la regla por episodios. **Criterio fijado (rango con intervalo por encima de 1): se cumple en ambas regiones.** El tamaño de la contribución de la mezcla depende de la asignación, no solo de la población.

## Reposicionamiento del 25 de octubre de 2026

La revisión externa simulada señaló, y se verificó en el texto original, que Da Silva y Haerter (2025, figura 3b) ya emulan sobre sus datos las reglas de Molnar et al. y de Berg et al. y atribuyen a las definiciones gruesas el super-CC de esos estudios. El manuscrito deja de presentar esa reproducción como novedad: D17 pasa a ser una confirmación con otro sensor y otro clima. Título nuevo: "Rain-type scaling of extreme rainfall depends on the observing system". Contribuciones propias: radar frente a LI sobre los mismos intervalos (aplanamiento estratiforme que sobrevive al otoño), dependencia del tamaño de la mezcla respecto de la regla (también en población común, D19) y cuantificación de la lluvia intensa sin rayos (D18). Se modera el lenguaje sobre la estacionalidad de la diferencia convectiva, el criterio de 3,5 puntos se describe como descriptivo y la comparación con Molnar et al. queda como contexto. Tablas S19–S20 nuevas.

## D20 · 25 de octubre de 2026 · Soporte de los P99 y filtro espacial

Exploratorio, en respuesta a la segunda revisión externa simulada. Plan fijado antes de calcular: `PLAN_D20_SOPORTE_Y_FILTRO_20261025.md`. Código: `codigo/y_soporte_filtro.py`; tablas S21–S22 por `codigo/z_suplemento_D20.py`.

Soporte: las clases estratiformes tienen en cada tramo de rocío al menos 1.423 intervalos y 9 días distintos por encima del P99 (mediana 23–32 días); las convectivas bajan a 4 excedentes de 1–4 días en algún tramo (mediana 7–14 días). Las pendientes convectivas son por tanto frágiles, y el manuscrito lo dice.

Filtro de ≥20 mm sin vecino: se reconstruyen y reincorporan los intervalos eliminados (217 y 465 con punto de rocío en todo el registro; 32 y 82 en la muestra común). Ningún resultado cambia más de 0,26 puntos por grado y la diferencia estratiforme radar − LI conserva signo e intervalo. **Criterio fijado: se cumple en ambas regiones.**

## Reestructuración para ERL, 25 de octubre de 2026

Cuerpo reducido a unas 2.500 palabras. Figura resumen nueva (fig_resumen: diferencia estratiforme radar − LI bruta, en otoño y centrada; reducción por mezcla en la población común; lluvia intensa sin rayos). La figura de curvas 2013–2023 frente a 2024–2026 y la de descomposición pasan al suplemento (S5, S6); la tabla 1 se retira (sus cifras están en S15). Las hipótesis declaradas se resumen en un párrafo con referencia a S6. Se corrigen, según la revisión, las afirmaciones de "menos de un punto" (ahora "modesto en estimación puntual, sin excluir efectos mayores"), la interpretación de GridSat (resolución y emparejamiento explícitos; "compatible con convección poco electrificada"), la tercera componente (formulación en métodos; partición estadística basada en reflectividad, no en la lluvia) y la frase sobre fallos de detección (evidencia, no prueba). Párrafo de implicaciones: con las pendientes estratiformes valencianas, 3,2 frente a 7,8 %/°C, un aumento de 2 K de rocío implicaría alrededor de un 7 % o un 16 % más.
