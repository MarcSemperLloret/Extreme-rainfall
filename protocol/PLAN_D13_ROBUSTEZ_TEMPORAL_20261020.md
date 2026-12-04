# D13 · Robustez temporal de la réplica LI

Especificación fijada el 20 de octubre de 2026 **después** de conocer los resultados principales y **antes** de calcular estas sensibilidades. Es un diagnóstico exploratorio de influencia; no modifica H1–H3 ni sus contrastes. ERA5 queda fuera de esta ejecución.

## Pregunta y alcance

¿Cuánto dependen las pendientes y la descomposición estadística de los pocos años disponibles de MTG-LI, del episodio de octubre de 2024 y de la selección del periodo? La unidad sigue siendo el intervalo húmedo de 30 minutos; se mantienen las etiquetas existentes, sin reinterpretar ausencia de rayos como prueba de lluvia estratiforme.

## Datos y escenarios

Se usa la tabla posterior a D8, el umbral húmedo de 0,2 mm, el periodo LI del 4 de julio de 2024 al 15 de octubre de 2026 inclusive y el estimador D5. Por separado en ES51 y ES52:

1. Periodo LI completo (referencia y comprobación de reproducción).
2. Excluir 2024.
3. Excluir 2025.
4. Excluir 2026.
5. Excluir del 28 de octubre al 1 de noviembre de 2024 inclusive, como en la sensibilidad anterior, ahora también por clase y para Q2.
6. Restringir al 1 de abril de 2025 en adelante (periodo operacional; cambia también la composición estacional).
7. Restringir todos los años al intervalo de calendario común 4 de julio–15 de octubre (control descriptivo de soporte estacional común; no representa el año completo).

Excluir un año también cambia la mezcla de estaciones del año, porque 2024 y 2026 son incompletos. Ningún contraste entre estas variantes identifica por sí solo un cambio instrumental o una tendencia temporal. Se informan fechas, estaciones, días húmedos e intervalos por clase y mes.

## Estimación e incertidumbre

- Pendientes conjunta, clase con rayos y clase sin rayos, con clases de rocío comunes tomadas de la muestra conjunta y recalculadas en cada réplica.
- Diferencias pareadas conjunta menos cada clase.
- Q2 original: pendiente observada y con fracción fija sobre **solo las dos clases no ambiguas**; diferencia entre ambas; media de pendientes por clase; denominador y proporción original. Esta proporción no es una fracción causal del cambio climático ni de toda la lluvia.
- 200 réplicas de bootstrap por día, conservando juntos todos los intervalos y estaciones de un día, y usando las mismas réplicas para las métricas comparadas. Semillas explícitas y factor de calibración D6 existente para pendientes y diferencias; los intervalos de Q2 son percentiles descriptivos sin calibración adicional.
- Informar número de réplicas finitas, intervalo del denominador y fracción de denominadores no positivos. Si el intervalo del denominador incluye cero, marcar la proporción como inestable; no truncar proporciones fuera de [0,1]. Con 200 réplicas los extremos de los intervalos son aproximados; no se añaden p-valores.
- El remuestreo por días no representa toda la incertidumbre entre años ni toda la dependencia de episodios de varios días.

## Trazabilidad y decisiones

El script nuevo reutiliza el estimador existente, comprueba que las estimaciones puntuales de referencia reproducen los resultados guardados y conserva los originales. Guarda configuración, hashes de tabla y código, resultados por escenario y réplicas en un directorio nuevo. Dos procesos de cálculo como máximo; no toca descargas ni datos brutos.

Se publicarán todas las variantes, incluidas las que contradigan la lectura actual. Si alguna retirada cambia el orden de las pendientes o deja de apoyar una contribución dominante de la mezcla, se limita expresamente la conclusión a la muestra completa. No se exige equivalencia con CC a estos diagnósticos y no se interpretará una falta de significación como equivalencia.
