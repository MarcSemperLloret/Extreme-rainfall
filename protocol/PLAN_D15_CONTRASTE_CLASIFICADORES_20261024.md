# D15: contraste emparejado entre clasificadores

Fijado el 24 de octubre de 2026, antes de calcular ninguna diferencia emparejada. Ya se conocen las estimaciones puntuales e intervalos marginales de D10 (tabla 2 del manuscrito). Es un análisis exploratorio posterior a los resultados principales; se publicarán todos sus resultados, favorables o adversos.

## Pregunta

En los mismos intervalos húmedos de D10 (julio de 2024 a octubre de 2026, 211.844 en Cataluña y 356.682 en Valencia), ¿son distintas de cero las diferencias entre las pendientes por clase obtenidas con radar y con rayos cuando la incertidumbre se estima de forma emparejada? D10 solo dio intervalos marginales, que no contrastan diferencias.

## Muestra, etiquetas y estimador

Se reconstruye la muestra con `f_clasificadores.build()` sin cambios: mismas etiquetas (LI, LI con paralaje, radar, LI o radar), mismas exclusiones por *clutter* y mismo estimador D5. Las pendientes por clase usan los límites de rocío de la muestra conjunta de cada réplica, como D10. La descomposición usa `c_escalado.q2` sin cambios.

## Contrastes

Familia principal, cuatro contrastes con corrección de Holm conjunta:

1. Cataluña, convectiva: radar − LI.
2. Cataluña, estratiforme: radar − LI.
3. Valencia, convectiva: radar − LI.
4. Valencia, estratiforme: radar − LI.

p bilateral de bootstrap = 2 × min(fracción de réplicas ≤ 0, fracción > 0), con un mínimo de 1/(B+1).

Descriptivos, sin p ajustados: las mismas diferencias para LI con paralaje − LI y LI o radar − LI; la diferencia de separación entre clases (convectiva − estratiforme) entre radar y LI; la reducción al fijar la mezcla (observada C+S − fija) para cada clasificador y sus diferencias frente a LI.

## Remuestreo

- 1.000 réplicas emparejadas por día (columna `day`). Cada réplica usa los mismos días para los cuatro clasificadores. Semilla 20261024 + 100 × región.
- 1.000 réplicas de bloques de 7 días de calendario, como en D14 (los días secos se conservan y la secuencia se trunca al número de días del periodo). Semilla 20261124 + 100 × región.
- Intervalos de percentiles del 2,5 y 97,5 %, sin factor D6, como en D10. Se guardan todas las réplicas.

## Criterio de interpretación, fijado ahora

La dependencia de las pendientes por clase respecto del clasificador se considera respaldada en una región si al menos uno de sus dos contrastes principales tiene p Holm < 0,05 en el remuestreo por días y su intervalo con bloques de 7 días excluye cero. En caso contrario, el manuscrito presentará las diferencias como no resueltas en esa región y rebajará la afirmación. No se probarán otros umbrales, ventanas ni muestras para cambiar este resultado.
