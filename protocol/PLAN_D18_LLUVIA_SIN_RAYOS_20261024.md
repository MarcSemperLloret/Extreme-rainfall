# D18: lluvia intensa sin rayos y su efecto en el escalado por tipos

Fijado el 24 de octubre de 2026, antes de calcular nada de lo que sigue. Se conocen D10–D17 y un piloto descriptivo (porcentaje de intervalos de ≥5, 10 y 20 mm/30 min sin destellos a 30 y 300 km y su reflectividad radar) hecho el mismo día. Análisis exploratorio; se publicarán todos sus resultados.

Antecedentes que delimitan la novedad: Figuerola et al. (2026, Atmosphere) documentan lluvia cálida intensa con pocos rayos en Cataluña; Da Silva y Haerter (2025) reconocen que su regla con rayos nube-tierra puede dejar convección sin rayos en la clase estratiforme y que eso afectaría "somewhat" a su escalado. Lo que no está medido es cuánto cambia esa lluvia las pendientes por tipo y la descomposición de la mezcla.

## Preguntas

1. ¿Qué fracción de la lluvia intensa cae sin destellos cercanos, por región, estación del año y día/noche?
2. ¿Tiene esa lluvia rasgos independientes de convección poco electrificada (lluvia cálida) y no de fallo de detección o de lluvia estratiforme intensa?
3. ¿Cuánto cambia la pendiente de la clase sin rayos, y la descomposición de la mezcla, por esa lluvia, distinguiendo el efecto de la convección mal clasificada del simple efecto de quitar intervalos intensos?

## Muestra y definiciones

Muestra común de D10 (568.526 intervalos, julio de 2024 a octubre de 2026). Lluvia intensa: p30 ≥ 10 mm (principal) y ≥ 5 y ≥ 20 mm (sensibilidad). **Sin rayos:** ningún destello en [inicio − 30, fin + 30 min] dentro de 10, 30 y 50 km (los tres radios caben en el dominio almacenado; no se usa 300 km en este análisis). Necesita un recuento nuevo a 50 km. **Eco convectivo:** zmax6 ≥ 45 dBZ (D10). Día: 08–19 UTC.

**Episodios:** días consecutivos con algún intervalo ≥ 5 mm en la región. Todos los intervalos de confianza de fracciones se calculan por remuestreo de episodios (1.000 réplicas), no de intervalos.

## Pruebas

**P1. Frecuencia.** Fracción de intervalos intensos sin rayos (tres radios) y, dentro de ellos, fracción con eco convectivo; por región, estación, día/noche, y con el filtro de disponibilidad LI de D14.

**P2. Detección.** Si la falta de rayos fuese sobre todo un fallo de LI, debería ser mayor de día, cuando LI detecta peor (≈70 % frente a ≈95 % de noche; Viticchié et al., 2026). Se compara día y noche.

**P3. Rasgos físicos independientes.** Para los intervalos intensos con eco convectivo, se comparan los que no tienen rayos a 30 km con los que tienen destello a 10 km: CAPE, agua precipitable, altura de la isoterma de 0 °C (ERA5, punto de rejilla más próximo, hora anterior) y temperatura de brillo infrarroja de cima de nube (GridSat-B1, imagen de 3 h más próxima, solo 2024–2025, pues 2026 no está descargado). Hipótesis de lluvia cálida, fijada ahora: sin rayos implica cimas más cálidas (mediana mayor) y CAPE menor, con agua precipitable igual o mayor. Diferencias de medianas con intervalos por episodios.

**P4. Efecto en el escalado (no circular).** Con la regla LI del artículo:
- (a) pendiente de la clase sin rayos tal cual;
- (b) quitando de ella los intervalos con eco convectivo;
- (c) control: quitando el mismo número de intervalos de la clase sin rayos **sin** eco convectivo, emparejados por p30 (vecino más próximo en p30 dentro del mismo intervalo de rocío).

Si (a) − (b) supera claramente a (a) − (c), el efecto no es solo retirar lluvia intensa. Además, una descomposición en tres componentes (convectiva con rayos, convectiva sin rayos con eco convectivo, resto sin rayos) para ver cuánto del exceso conjunto se lleva cada parte. 1.000 réplicas emparejadas por día.

## Criterios, fijados ahora

- **El fenómeno es importante para el escalado** si, en alguna región, (a) − (b) excede a (a) − (c) con intervalo emparejado por encima de cero.
- **Interpretación física** solo si P3 cumple la dirección esperada en cimas y CAPE con intervalos que excluyen cero; si no, se describirá como lluvia intensa sin rayos y con eco convectivo, sin atribuir mecanismo.
- **Fallo de detección:** si la fracción sin rayos es mayor de día que de noche con intervalo que excluye cero, se declarará que no se puede descartar.

No se probarán otros umbrales ni radios. No se cambia ningún resultado anterior.
