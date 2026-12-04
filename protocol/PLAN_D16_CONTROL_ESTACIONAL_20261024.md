# D16: contraste entre clasificadores con control estacional

Fijado el 24 de octubre de 2026, antes de calcular ninguna tasa con control estacional sobre la muestra común. Ya se conocen D10, D15 y el centrado D11 de los registros completos. Es un análisis exploratorio; se publicarán todos sus resultados.

## Pregunta

¿Se mantienen las diferencias radar − LI de D15 en las pendientes por clase cuando se controla la estación del año? La objeción que responde es que las clases de cada clasificador pueden tener una composición estacional distinta, y que el ciclo anual por sí solo mueve la pendiente unos 3 puntos por grado (D11).

## Variantes

1. **Centrado por estación y mes (principal).** Misma transformación que D11: anomalía de rocío respecto a la media de los intervalos húmedos de cada estación × mes del calendario, e intensidad dividida por el P99 de esa misma clave. Las medias y los P99 se calculan sobre la tabla completa de todos los años (claves con ≥ 100 intervalos), igual que D11, y después se restringe a los intervalos de la muestra común de D10. Los intervalos cuya clave no llega a 100 se excluyen y se informa cuántos son.
2. **Solo otoño (SON), sin transformar (secundaria).** Muestra común restringida a septiembre–noviembre.
3. **Descriptivo:** proporción de cada estación en las clases convectiva y estratiforme de cada clasificador.

## Estimador y remuestreo

Todo idéntico a D15 (`m_contraste_clasificadores.stats`): límites de rocío de la muestra conjunta de cada réplica, `c_escalado.q2` para la reducción por mezcla, 1.000 réplicas emparejadas por día, intervalos de percentiles sin factor D6. Semillas: 20261224 + 100 × región (centrado) y 20261324 + 100 × región (otoño).

## Criterio, fijado ahora

Para cada región se toman los contrastes radar − LI que cumplieron el criterio de D15 con bloques de 7 días: estratiforme en Cataluña; convectiva y estratiforme en Valencia. La dependencia del clasificador **sobrevive al control estacional** en una región si, con la variante principal, al menos uno de esos contrastes conserva el signo de D15 y su intervalo del 95 % excluye cero. Si no sobrevive, el manuscrito dirá que la dependencia del clasificador actúa, al menos en parte, a través de la composición estacional de las clases. La variante de otoño se informa como apoyo y no cambia el criterio. No se probarán otras transformaciones ni otros umbrales.
