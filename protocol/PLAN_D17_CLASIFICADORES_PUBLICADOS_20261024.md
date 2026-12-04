# D17: clasificadores publicados y estimador estandarizado por estación del año

Fijado el 24 de octubre de 2026, antes de calcular ninguna tasa con estos clasificadores ni con el estimador nuevo. Se conocen D10, D15 y D16. Análisis exploratorio; se publicarán todos sus resultados.

## Preguntas

1. Aplicados a los mismos intervalos, ¿cuánto se dispersan las pendientes por tipo obtenidas con versiones de los clasificadores publicados, y llega esa dispersión a la que hay entre estudios (de cerca de CC a 2CC)?
2. ¿Reduce esa dispersión un estimador que iguala la composición estacional de cada clase, y sigue positiva la reducción por mezcla?

## Clasificadores (muestra común de D10, 568.526 intervalos)

- **LI (este artículo):** destello a ≤10 km en [inicio − 10, fin + 10 min] → convectivo; ninguno a ≤30 km en [inicio − 30, fin + 30 min] → estratiforme; resto ambiguo.
- **Tipo Da Silva y Haerter (2025):** destello a ≤5 km en [inicio − 10, fin + 10 min] → convectivo; ninguno a ≤300 km en una ventana de 180 min centrada en el intervalo, es decir [inicio − 75, fin + 75 min] → estratiforme; resto ambiguo. Ellos usan rayos nube-tierra (EUCLID) e intervalos de 10 min; aquí son destellos totales de LI e intervalos de 30 min. **Limitación declarada:** el archivo local de destellos cubre solo 34–43°N y 5°W–4°E, de modo que el círculo de 300 km queda recortado y pueden clasificarse como estratiformes intervalos que su regla dejaría ambiguos. Variante declarada con 100 km en lugar de 300, que el dominio contiene casi entero.
- **Tipo Molnar et al. (2015), por episodios:** episodios por estación separados por más de 2 h sin lluvia (≥ 4 intervalos de 30 min sin registro húmedo). Episodio convectivo si algún intervalo suyo tiene un destello a ≤30 km en [inicio − 30, fin + 30 min], lo que incluye los 30 min previos al comienzo; si no, estratiforme. Clasificación binaria, sin ambiguos, aplicada a cada intervalo del episodio. Ellos usan antenas en la estación y solo la estación cálida; aquí se aplica a todos los meses para aislar el clasificador.
- **Radar:** ≥45 dBZ → convectivo; <35 dBZ → estratiforme (D10).

## Estimadores

- **Bruto:** el de D15 (límites de rocío de la muestra conjunta, P99, una pendiente).
- **Estandarizado por estación del año (nuevo):** dentro de cada intervalo de rocío común, los intervalos de una clase se reponderan para que sus proporciones de DJF, MAM, JJA y SON igualen las de la muestra conjunta en ese intervalo; se calcula el P99 ponderado y la pendiente con las mismas reglas (intervalos de rocío con ≥300 intervalos de la clase). Las estaciones ausentes de la clase en un intervalo de rocío se omiten y los pesos se renormalizan.
- **Reducción por mezcla:** `c_escalado.q2`, como D15.

## Remuestreo y resultados

1.000 réplicas emparejadas por día; todos los clasificadores y estimadores sobre los mismos días. Semilla 20261424 + 100 × región. Intervalos de percentiles sin factor D6.

Se informan para cada región: pendientes convectiva y estratiforme brutas y estandarizadas de cada clasificador; el rango (máximo − mínimo) de las pendientes convectivas entre los cinco clasificadores, bruto y estandarizado, con intervalo emparejado de la diferencia entre ambos rangos; y la reducción por mezcla de cada clasificador.

## Criterios de lectura, fijados ahora

- Se dirá que el clasificador reproduce una parte sustancial de la dispersión publicada si el rango bruto de pendientes convectivas supera 3,5 %/°C (la mitad de la distancia entre CC y 2CC) en alguna región.
- Se dirá que el estimador estandarizado reduce la dependencia del clasificador si el rango estandarizado es menor que el bruto con intervalo emparejado de la diferencia por encima de cero en alguna región.
- La reducción por mezcla se considera persistente si es positiva, con intervalo por encima de cero, para los cinco clasificadores.

No se probarán otros radios, ventanas ni separaciones de episodios fuera de la variante de 100 km declarada.
