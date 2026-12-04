# D14: disponibilidad temporal de LI y dependencia entre días

Fijado el 24 de octubre de 2026 tras conocer los resultados principales y D13/D7, y antes de cruzar la auditoría de disponibilidad con las tasas de lluvia. Se han inspeccionado únicamente ejemplos de metadatos y recibos de adquisición. Es una revisión exploratoria; se conservarán todos sus resultados, favorables o adversos.

## Pregunta y fuentes

¿Se mantiene la reducción de la pendiente conjunta al fijar la composición de clases LI cuando se exige disponibilidad del producto durante toda la ventana de clasificación? ¿Depende de remuestrear días aislados en lugar de bloques de varios días?

Se auditarán los 834 archivos TAR diarios locales de productos LI-L2-LFL, del 4 de julio de 2024 al 15 de octubre de 2026. La disponibilidad se reconstruirá a partir de los tiempos UTC de cobertura de los BODY NetCDF y de sus TRAIL, no a partir de la presencia de destellos ni del número de intervalos húmedos. Los productos pueden empezar unos segundos después de los múltiplos de diez minutos: no se declarará una falta por comparación exclusiva con esas horas redondas. Las uniones temporales tratarán los intervalos como [inicio, fin).

Se guardarán los estados y avisos de entradas L1b ausentes, geolocalización, radiometría, auxiliares, modo de disposición, número de BODY y correspondencia con el TRAIL. Un BODY existente con cero destellos seguirá contando como producto disponible. No se aceptará un paquete sin BODY como prueba de ausencia de rayos. La auditoría de archivos y metadatos no mide eficiencia de detección ni garantiza homogeneidad espacial o temporal del instrumento.

## Selecciones fijadas antes del cálculo de tasas

Se conservarán la tabla, las etiquetas originales, los umbrales y el estimador D5 de D13. Todas las clases se someterán a la misma selección temporal. Para un intervalo de 30 minutos iniciado en t, se exigirá cobertura de toda la ventana amplia del clasificador: [t − 30 min, t + 60 min), incluidos los márgenes entre fechas.

1. `full`: muestra LI original, para verificar la reproducción de D13.
2. `available`: ventana amplia completamente contenida en la unión de productos BODY legibles y corroborados por TRAIL, sin cambiar etiquetas por intensidad, tipo o número de destellos.
3. `quality`: además de lo anterior, la ventana completa debe tener productos con los tres avisos L1b conocidos e iguales a cero y auxiliares conocidos en estado OK. Los campos ausentes o enmascarados no se interpretarán como OK.

Se calcularán y publicarán las exclusiones por mes, región y clase original, junto a las tasas y a la descomposición Q2. Se documentarán los límites inicial y final del archivo: sus ventanas incompletas no se etiquetarán como ausencia de rayos. Si un modo es demasiado restrictivo para estimar una celda, se informará como no calculable; no se relajará para mejorar resultados.

## Estimación e incertidumbre

- Estimador D5 con límites comunes de rocío para las pendientes comparadas y Q2 original sobre las dos clases no ambiguas, como D13.
- Bootstrap emparejado por día en las tres selecciones: 1.000 réplicas por región y selección, manteniendo juntas todas las estaciones e intervalos del mismo día y recalculando los límites en cada réplica.
- Para `quality`, también 1.000 réplicas de bloques móviles de 3 y 7 días de calendario. Los bloques conservan días secos o sin intervalos clasificados; no se convierten tres días húmedos separados en tres días consecutivos. Se muestrearán bloques dentro del periodo y se truncará la secuencia al número original de días.
- Semillas explícitas y factores D6 existentes para intervalos de pendientes y diferencias; intervalos de Q2 descriptivos, sin truncar el cociente. Se guardarán todas las réplicas y el diagnóstico del denominador.
- No se añaden p-valores ni se modifica la familia confirmatoria H1–H3.

## Criterio de interpretación

Se informará si la diferencia emparejada entre la tasa observada de C+S y la tasa con composición fija sigue siendo positiva en estimación e intervalo bajo cada selección y longitud de bloque. Una falta de estabilidad limitará la afirmación del manuscrito; no se buscarán exclusiones alternativas. La comparación con el valor CC no se tratará como demostración de equivalencia de tipos físicos.

También se corregirá la cronología de LI: la declaración operativa del servicio y los cambios observados en sus campos de metadatos son fechas distintas. El escenario D13 desde abril de 2025 se conservará con su fecha original y se describirá como restricción temporal, no como fecha de inicio operativo demostrada.
