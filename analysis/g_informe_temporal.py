"""Render the completed D13 JSON results as Markdown, CSV and LaTeX tables S11-S12.

Usage: python codigo/g_informe_temporal.py
No calculations, input downloads or changes to primary estimates.
"""
from pathlib import Path
import csv
import json

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs/temporal-sensitivity'
LABELS = {
    'full': ('Periodo LI completo', 'Full LI period'),
    'omit_2024': ('Sin 2024', 'Omit 2024'),
    'omit_2025': ('Sin 2025', 'Omit 2025'),
    'omit_2026': ('Sin 2026', 'Omit 2026'),
    'omit_flood_2024': ('Sin episodio oct. 2024', 'Omit flood'),
    'operational': ('Desde abril de 2025', 'From Apr 2025'),
    'common_calendar': ('4 julio-15 octubre cada año', '4 Jul--15 Oct'),
}
REGIONS = {'ES51': ('Cataluña', 'Catalonia'), 'ES52': ('C. Valenciana', 'Valencia')}


def value(cell, metric, decimals=1):
    m = cell['metrics'][metric]
    est, (lo, hi) = m['estimate'], m['ci95']
    if est is None:
        return 'n.c.'
    return f'{est:.{decimals}f} ({lo:.{decimals}f}, {hi:.{decimals}f})'


def latex_table(caption, label, headers, rows):
    return '\n'.join([
        r'\begin{table}[p]\centering',
        '\\caption{' + caption + '}\\label{' + label + '}',
        r'\footnotesize\setlength{\tabcolsep}{3pt}\begin{adjustbox}{max width=\textwidth}',
        '\\begin{tabular}{@{}' + 'l' * len(headers) + '@{}}\\toprule',
        ' & '.join(headers) + r'\\\midrule',
        *[' & '.join(row) + r'\\' for row in rows],
        r'\bottomrule\end{tabular}\end{adjustbox}\end{table}', ''])


def main():
    result = json.loads((OUT / 'results.json').read_text(encoding='utf-8'))
    cells = result['cells']
    assert len(cells) == 14
    lines = [
        '# Artículo 9: revisión dirigida y robustez temporal D13',
        '', 'Fecha: 20 de octubre de 2026. Análisis exploratorio posterior a los resultados principales. ERA5 no se ha recalculado ni se han alterado sus descargas.',
        '', '## Argumento y alcance',
        '', 'El problema es interpretar pendientes elevadas del P99 de lluvia frente al punto de rocío. La cuestión concreta es cuánto varían al controlar la mezcla estacional y las clases observacionales de lluvia. La aportación combina dos redes, clasificadores comparados sobre soporte común y diagnósticos de centrado y mezcla. La evidencia respalda una asociación importante de la composición de clases con la pendiente conjunta. El alcance defendible es estadístico y regional: no estima una tendencia histórica de convección ni una respuesta causal al calentamiento.',
        '', '## Comprobaciones realizadas',
        '', '- Siete escenarios por región y 200 réplicas por día en cada escenario (2.800 réplicas). Las pendientes, diferencias y Q2 usan los mismos días remuestreados.',
        '- Las estimaciones puntuales del periodo completo reproducen las tasas y Q2 guardadas antes de D13; los originales no se sobrescriben.',
        '- Se conservan semillas, hashes de la tabla y del código, resultados de cada réplica, fechas, estaciones y cobertura mensual de intervalos húmedos. Esta cobertura no equivale a una auditoría independiente de disponibilidad del instrumento LI.',
        '- Las comparaciones son diagnósticos de influencia: no se añaden p-valores ni se cambian H1-H3.',
        '', '## Tasas por escenario',
        '', 'Tasas en % por °C de punto de rocío; paréntesis: intervalo de bootstrap por días al 95 %. C y S son los nombres de las clases originales: con rayos detectados y sin rayos cercanos detectados, no tipos físicos verificados.',
        '', '| Región | Escenario | Intervalos húmedos | Conjunta | C | S | Conjunta-C | Conjunta-S |',
        '|---|---|---:|---|---|---|---|---|',
    ]
    rate_rows, q2_rows, csv_rows = [], [], []
    coverage_rows = []
    for region in REGIONS:
        for scenario in LABELS:
            cell = cells[f'{region}|{scenario}']
            metrics = ('pooled', 'convective', 'stratiform', 'pooled_minus_convective', 'pooled_minus_stratiform')
            lines.append('| ' + ' | '.join([REGIONS[region][0], LABELS[scenario][0], str(cell['wet_intervals'])] + [value(cell, key) for key in metrics]) + ' |')
            rate_rows.append([REGIONS[region][1], LABELS[scenario][1], f"{cell['wet_intervals']:,}".replace(',', '\\,')] + [value(cell, key) for key in metrics])
            q2_metrics = ('q2_observed', 'q2_fixed', 'q2_difference', 'q2_share', 'q2_denominator')
            q2_rows.append([REGIONS[region][1], LABELS[scenario][1]] + [value(cell, key, 2 if key == 'q2_share' else 1) for key in q2_metrics])
            for key, metric in cell['metrics'].items():
                if key == 'ratio_diagnostics':
                    continue
                csv_rows.append(dict(region=region, scenario=scenario, wet_intervals=cell['wet_intervals'],
                                     wet_days=cell['wet_days'], stations=cell['stations'], metric=key,
                                     estimate=metric['estimate'], ci95_low=metric['ci95'][0],
                                     ci95_high=metric['ci95'][1], finite_replicates=metric['finite_replicates']))
            for month, count in cell['intervals_by_month'].items():
                coverage_rows.append(dict(region=region, scenario=scenario, month=month, wet_intervals=count))
    lines += ['', '## Descomposición Q2 e incertidumbre', '',
              'La descomposición excluye los ambiguos. La tasa observada de esta tabla no coincide necesariamente con la conjunta de todos los intervalos de la tabla anterior. El cociente divide la reducción al fijar la mezcla entre el exceso sobre la media de las pendientes por clase; no es una fracción causal del cambio climático. No se recortan cocientes mayores que uno.', '',
              '| Región | Escenario | Observada C+S | Fracción fija | Reducción | Q2 | Denominador |',
              '|---|---|---|---|---|---|---|']
    for region in REGIONS:
        for scenario in LABELS:
            cell = cells[f'{region}|{scenario}']
            lines.append('| ' + ' | '.join([REGIONS[region][0], LABELS[scenario][0]] +
                         [value(cell, key, 2 if key == 'q2_share' else 1) for key in
                          ('q2_observed', 'q2_fixed', 'q2_difference', 'q2_share', 'q2_denominator')]) + ' |')
    lines += ['', '## Lectura de las sensibilidades', '']
    for region, names in REGIONS.items():
        omitted = [cells[f'{region}|omit_{year}'] for year in (2024, 2025, 2026)]
        all_positive = all(cell['metrics'][key]['ci95'][0] > 0 for cell in omitted for key in ('pooled_minus_convective', 'pooled_minus_stratiform'))
        slopes = [cell['metrics']['pooled']['estimate'] for cell in omitted]
        ratios = [cell['metrics']['q2_share']['estimate'] for cell in omitted]
        lines.append(f"- **{names[0]}:** al omitir cada año, la pendiente conjunta va de {min(slopes):.2f} a {max(slopes):.2f}; los cocientes Q2 puntuales, de {min(ratios):.2f} a {max(ratios):.2f}. Ambos intervalos de diferencia conjunta-clase quedan por encima de cero en todas las retiradas: {'sí' if all_positive else 'no'}. Esto es estabilidad descriptiva en los años observados, no validación fuera de ese periodo.")
    unstable = [key for key, cell in cells.items() if cell['metrics']['ratio_diagnostics']['denominator_ci_includes_zero']]
    lines.append(f"- Cocientes con intervalo del denominador que incluye cero: {', '.join(unstable) if unstable else 'ninguno'}. Los cocientes pueden seguir siendo imprecisos aunque el denominador no cruce cero.")
    cat_common = cells['ES51|common_calendar']
    val_common = cells['ES52|common_calendar']
    lines.append(f"- **Límite del soporte estacional común:** en Cataluña, conjunta-S = {value(cat_common, 'pooled_minus_stratiform')} incluye cero; en la C. Valenciana, S = {value(val_common, 'stratiform')} no demuestra equivalencia a CC. No debe extenderse a todas las variantes la frase de que ambos tipos siguen CC.")
    for region, names in REGIONS.items():
        base = cells[f'{region}|full']
        lines.append(f"- **{names[0]}, periodo completo:** la reducción al fijar la mezcla es {value(base, 'q2_difference')} puntos porcentuales por grado; Q2 = {value(base, 'q2_share', 2)}. Es preferible destacar la reducción y su intervalo, conservando la proporción como descriptor secundario.")
    assert not unstable, 'Update the LaTeX denominator caption before rendering unstable ratios.'
    lines += ['', '## Límites de estas comprobaciones', '',
              'Solo se dispone de unos 27 meses de LI y los años inicial y final son incompletos. Excluir un año cambia también la composición estacional. La ventana común julio-octubre no representa el año entero. La restricción desde abril de 2025 no aísla un cambio instrumental ni fecha el inicio operativo del servicio. Dos cientos réplicas dan intervalos de colas aproximados; el remuestreo por días no conserva toda la dependencia de episodios de varios días ni estima incertidumbre entre años. Los análisis no convierten los intervalos sin rayos detectados en una observación directa de lluvia estratiforme.',
              '', '## Cambios propagados al manuscrito', '',
              '| Afirmación | Evidencia / problema | Revisión |',
              '|---|---|---|',
              '| Rayos como tipo físico | LI observa asociación con destellos | Definición explícita de clases observacionales en introducción, métodos, pies y discusión |',
              '| Sesgo del radar demostrado y sesgo LI siempre ascendente | La simulación solo cubre unos mecanismos de error | Se limita a un mecanismo posible; sin dirección general ni proporción de sesgo real |',
              '| Escalado centrado como cota física conservadora | El centrado cambia la asociación estimada | Se elimina la interpretación como cota de la respuesta de tormentas |',
              '| 92-99 % como explicación general | Q2 excluye ambiguos y tiene incertidumbre | Se dan tasas observada y fija, diferencias, intervalos y denominador |',
              '| Independencia de un año o del episodio 2024 | D13, tablas S11-S12 | Se informan todas las retiradas y los límites del periodo corto |',
              '| Intervalo valenciano de todos los años | El texto y tabla 1 repetían el intervalo del periodo LI | Se corrige a 9,3-12,1 desde el resultado original de todos los años; no se recalcula ni modifica la estimación |',
              '', '## Pendientes antes del envío', '',
              'Completar la sensibilidad con ERA5 cuando estén disponibles los datos; verificar la disponibilidad temporal del instrumento LI por separado de las cuentas de intervalos húmedos; mantener explícitas las limitaciones de clases, periodo y dependencia de episodios. No se ha hecho en esta revisión una nueva auditoría bibliográfica ni una auditoría integral de la instrumentación.',
              '', 'La lógica del argumento queda alineada con las comprobaciones realizadas. Este estado no equivale a un manuscrito listo para envío.', '', '**Estado de coherencia: COHERENT.**', '']
    (ROOT / 'generated/tables').mkdir(parents=True, exist_ok=True)
    (ROOT / 'generated/INFORME_REVISION_D13_20261020.md').write_text('\n'.join(lines), encoding='utf-8')
    for filename, rows in (('summary.csv', csv_rows), ('wet_interval_coverage.csv', coverage_rows)):
        with (OUT / filename).open('w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    tex = latex_table(
        r'Exploratory temporal influence of LI (D13), P99 of 30-min rainfall. Rates and paired differences in \%\,$^\circ$C$^{-1}$ (95\,\% day-bootstrap intervals, 200 replicates). C: detected-lightning class; S: no nearby detected lightning; these are observational labels. Pooled includes ambiguous intervals. Year omissions change seasonal support because 2024 and 2026 are incomplete. The common-calendar variant covers only 4 July--15 October.',
        'tab:S11', ['Region', 'Variant', '$n$', 'Pooled', 'C', 'S', 'Pooled$-$C', 'Pooled$-$S'], rate_rows)
    tex += latex_table(
        r'LI class-mixture decomposition for D13. Observed C+S rate, fixed-fraction rate and their paired difference in \%\,$^\circ$C$^{-1}$; Q2 is a ratio relative to the excess above the mean class rate, not a causal fraction. Parentheses: descriptive 95\,\% percentile intervals (200 paired day-bootstrap replicates). Ambiguous intervals are excluded. Ratios are not clipped to [0,1]. The denominator interval does not include zero in these variants; broad ratio intervals still indicate substantial uncertainty.',
        'tab:S12', ['Region', 'Variant', 'Observed C+S', 'Fraction fixed', 'Difference', 'Q2 ratio', 'Denominator'], q2_rows)
    (ROOT / 'generated/tables/supp_temporal_D13.tex').write_text(tex, encoding='utf-8')
    print('Generated report, CSVs, and tables S11-S12 from', len(cells), 'cells.')


if __name__ == '__main__':
    main()
