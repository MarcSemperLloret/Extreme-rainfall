# D19: reducción por mezcla sobre una población común

Fijado el 25 de octubre de 2026, antes de calcular. Responde al comentario mayor 2 de la revisión externa simulada: en D17 la reducción por mezcla de cada regla se calcula sobre su propio subconjunto no ambiguo, de modo que su diferencia mezcla dos efectos (cómo se asigna cada intervalo y qué intervalos entran). Exploratorio.

## Diseño

Muestra común de D10 y las cinco reglas de D17 (tipo Da Silva 300 y 100 km, LI de este artículo, radar, tipo Molnar). **Población común:** intervalos no ambiguos bajo las cinco reglas a la vez. Sobre ella se calcula la reducción por mezcla de cada regla con `c_escalado.q2` (ninguna regla tiene ambiguos en esta población, así que todas usan los mismos intervalos). 1.000 réplicas emparejadas por día, semilla 20261724 + 100 × región.

Se informa: tamaño de la población común; reducción de cada regla en ella; rango entre reglas con su intervalo; y para cada regla, la diferencia entre su reducción en D17 (población propia) y en la común.

## Criterio, fijado ahora

Se dirá que el tamaño de la reducción depende de la regla **también en una población común** si el rango entre reglas en esa población tiene intervalo por encima de 1 punto por grado en alguna región. Si no, el manuscrito dirá que la diferencia de tamaño entre reglas procede sobre todo de qué intervalos deja cada una como ambiguos. Si la población común tiene menos de 30.000 intervalos en una región, se informa como no concluyente para esa región.
