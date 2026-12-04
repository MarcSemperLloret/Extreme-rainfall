# D20: soporte de los P99 por clase y sensibilidad al filtro espacial

Fijado el 25 de octubre de 2026, antes de calcular. Responde a la segunda revisión externa simulada (puntos 3 y filtro de calidad). Exploratorio.

## A. Soporte de los P99

Para la muestra común de D10 y las reglas LI y radar (y LI-o-radar y LI con paralaje), por región, clase y tramo de rocío común usado en las pendientes: número de intervalos de la clase, número de intervalos por encima de su P99 y número de días distintos entre esos excedentes. Se informan el mínimo y la mediana entre tramos. Es descriptivo; no hay criterio.

## B. Filtro espacial de ≥20 mm

`c_tabla.py` elimina los intervalos de ≥20 mm/30 min sin otro pluviómetro de la misma red a ≤25 km con ≥1 mm a la vez (217 en XEMA y 488 en AVAMET en todo el registro). Se reconstruyen exactamente esos intervalos con la misma lógica y se añaden a la tabla. Se recalculan, con 1.000 réplicas emparejadas por día (los mismos días para la tabla con y sin filtro):

- la pendiente conjunta de todo el registro por región;
- en la muestra común, las pendientes convectiva y estratiforme de LI y radar, la diferencia radar − LI y la reducción por mezcla de ambas reglas.

**Criterio, fijado ahora:** el filtro no condiciona los resultados si ninguna de esas cantidades cambia en más de 1 punto por grado y ninguna diferencia radar − LI estratiforme cambia de signo ni pierde un intervalo que excluía cero. Si no se cumple, se informará y el manuscrito lo dirá.
