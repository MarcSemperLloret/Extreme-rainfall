"""Render D14 coverage, slopes and paired uncertainty without changing primary results."""
from pathlib import Path
import json
import math
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'outputs/lightning-availability'
REG = {'ES51': 'Catalonia', 'ES52': 'Valencia'}
SEL = {'full': 'All', 'available': 'Available', 'quality': 'Screened'}
ORDER = [('full', 1), ('available', 1), ('quality', 1), ('quality', 3), ('quality', 7)]


def rate(v, name, decimals=1):
    m = v['metrics'][name]
    if m['estimate'] is None:
        return 'n.c.'
    return (f"{m['estimate']:.{decimals}f} "
            f"({m['ci95'][0]:.{decimals}f}, {m['ci95'][1]:.{decimals}f})")


def tabular(cols, rows):
    return '\n'.join([r'\begin{tabular}{@{}' + 'l' * len(cols) + r'@{}}\toprule',
                      ' & '.join(cols) + r'\\\midrule',
                      *[' & '.join(row) + r'\\' for row in rows],
                      r'\bottomrule\end{tabular}'])


def table(caption, label, panels):
    return '\n'.join([r'\begin{table}[p]\centering',
                      '\\caption{' + caption + '}\\label{' + label + '}',
                      r'\footnotesize\setlength{\tabcolsep}{4pt}',
                      r'\par\medskip'.join(panels), r'\end{table}', ''])


def main():
    result = json.loads((D / 'results.json').read_text(encoding='utf-8'))
    cells = result['cells']
    assert len(cells) == 10
    for cell in cells.values():
        for key, metric in cell['metrics'].items():
            if key != 'ratio_diagnostics':
                assert metric['finite_replicates'] == 1000, (key, cell['region'])
        assert len(json.loads((D / f"{cell['region']}_{cell['selection']}_{cell['block_days']}.json").read_text())['draws']) == 1000
    coverage = pd.read_json(D / 'cobertura_por_clase.json')
    cov_rows = []
    for reg in REG:
        S = coverage[coverage.region == reg]
        sums = S[['n', 'available', 'quality']].sum()
        rows = [('Pooled', sums)] + [(label, S[S.type == key].iloc[0]) for key, label in
                                    [('convective', 'C'), ('ambiguous', 'Ambiguous'), ('stratiform', 'S')]]
        for label, row in rows:
            cov_rows.append([REG[reg], label, *[f"{int(row[k]):,}".replace(',', r'\,') for k in ('n', 'available', 'quality')],
                             f"{100*(1-row['quality']/row['n']):.1f}"])
    s13 = table(
        r'D14 archive-availability selection of wet intervals. Available: the complete LI classification window, from 30\,min before to 60\,min after the interval start, is covered by BODY products corroborated by their TRAIL. Screened: additionally all three L1b warning flags are known and zero and auxiliary statuses are known and OK. Pooled includes ambiguous intervals. C/S retain the original detected-lightning/no-nearby-lightning labels; all classes use the same temporal gate. Excluded: percentage removed from the original sample by the Screened gate. These are archive and metadata checks, not validation of detection efficiency.',
        'tab:S13', [tabular(['Region','Class','Original','Available','Screened','Excluded (\\%)'], cov_rows)])
    slope_rows, q_rows, ratio_rows = [], [], []
    md_rows = []
    positive = []
    for reg in REG:
        for selection, length in ORDER:
            v = cells[f'{reg}|{selection}|{length}']
            prefix = [REG[reg], SEL[selection], str(length)]
            slope_rows.append(prefix + [rate(v, x) for x in ('pooled', 'convective', 'stratiform')])
            q_rows.append(prefix + [rate(v, x) for x in ('q2_observed', 'q2_fixed', 'q2_difference')])
            ratio_rows.append(prefix + [rate(v, 'q2_share', 2), rate(v, 'q2_denominator'),
                                       'yes' if v['metrics']['ratio_diagnostics']['denominator_ci_includes_zero'] else 'no'])
            md_rows.append('| ' + ' | '.join(prefix + [str(v['wet_intervals'])] +
                            [rate(v, x) for x in ('pooled', 'q2_observed', 'q2_fixed', 'q2_difference')] + [rate(v,'q2_share',2)]) + ' |')
            positive.append(v['metrics']['q2_difference']['ci95'][0] > 0)
    s14 = table(
        r'D14 scaling rates and class-mixture decomposition (\%\,$^\circ$C$^{-1}$, 95\,\% bootstrap intervals, 1000 paired replicates per row). All: original LI sample; Available/Screened: Table~S13. Block: one wet day, or moving blocks of 3 or 7 calendar days, retaining dry days. Pooled includes ambiguous intervals; the Q2 decomposition uses only C+S with common bins. Reduction: observed C+S minus fixed-fraction rate. Slopes and differences retain the D6 interval multiplier; the Q2 ratio uses uncalibrated percentile intervals. The multiplier was not independently recalibrated for these selections or block lengths. Ratios are descriptive, are not clipped to [0,1], and do not measure causal attribution.',
        'tab:S14', [r'\textbf{(a) Pooled and within-class slopes}\par\smallskip' +
                   tabular(['Region','Sample','Block','Pooled','C','S'],slope_rows),
                   r'\textbf{(b) Paired class-mixture reduction}\par\smallskip' +
                   tabular(['Region','Sample','Block','Observed C+S','Fraction fixed','Reduction'],q_rows),
                   r'\textbf{(c) Q2 ratio and denominator}\par\smallskip' +
                   tabular(['Region','Sample','Block','Q2 ratio','Denominator','CI crosses zero?'],ratio_rows)])
    (ROOT / 'generated/tables').mkdir(parents=True, exist_ok=True)
    (ROOT / 'generated/tables/supp_disponibilidad_D14.tex').write_text(s13 + s14, encoding='utf-8')
    audit = json.loads((D / 'auditoria.json').read_text())
    meta = json.loads((D / 'resumen_metadatos.json').read_text())
    lines = [
        '# Artículo 9: auditoría de disponibilidad LI y robustez D14',
        '', 'Fecha: 24 de octubre de 2026. Análisis exploratorio añadido después de los resultados principales; plan fijado antes del cruce de cobertura con las tasas.',
        '', '## Resultado y alcance',
        '', ('La reducción de la tasa al fijar la mezcla C+S permanece positiva y su intervalo del 95 % queda por encima de cero en las diez comparaciones, incluidas las selecciones de disponibilidad y los bloques de 3 y 7 días.' if all(positive) else 'La reducción no conserva un intervalo completamente positivo en todas las comparaciones: deben limitarse las conclusiones a los escenarios que lo apoyan.'),
        '', 'Se comprueba sensibilidad a disponibilidad del archivo y dependencia de varios días. No se estima eficiencia de detección, no se demuestra homogeneidad de LI y las clases siguen siendo etiquetas observacionales.',
        '', '## Auditoría independiente de la lluvia y de los destellos',
        '', f"- {audit['days']} archivos TAR diarios, con SHA-256 verificados contra sus recibos de adquisición, y {meta['unique_packages']:,} paquetes ZIP originales.",
        f"- {audit['counts']['available']:,} registros BODY corroborados por TRAIL; {audit['counts']['quality']:,} satisfacen también los avisos y auxiliares exigidos.",
        f"- {audit['reasons'].get('no_body',0)} paquetes sin BODY, {audit['reasons'].get('unverified_trailer',0)} registros no corroborados y {len(audit['errors'])} errores de metadatos quedan documentados y no aportan cobertura. Entre los errores hay tiempos de inicio posteriores al final; no se invierten ni se inventa cobertura.",
        '- Se usan intervalos UTC reales y su unión, incluidos márgenes entre fechas. No se exige que comiencen exactamente en horas redondas de diez minutos.',
        '- La falta de destellos regionales no decide la disponibilidad. Un BODY con cero destellos puede aportar cobertura; un paquete sin BODY no demuestra ausencia de rayos.',
        '- Los filtros temporales son idénticos para todas las clases, conservando sus etiquetas originales. No se han buscado umbrales que mejoren los resultados.',
        '', '## Cobertura de los intervalos húmedos',
        '', '| Región | Clase | Original | Disponible | Filtrado por metadatos | Excluido (%) |',
        '|---|---|---:|---:|---:|---:|',
        *['| ' + ' | '.join(row).replace(r'\,', '') + ' |' for row in cov_rows],
        '', '## Tasas y descomposición emparejada',
        '', 'Tasas en %/°C. Paréntesis: intervalos del 95 %. Los bloques de 3 y 7 días son de calendario, no de días húmedos consecutivos en una lista.',
        '', '| Región | Selección | Días por bloque | n | Conjunta | Observada C+S | Mezcla fija | Reducción | Q2 |',
        '|---|---|---:|---:|---|---|---|---|---|', *md_rows,
        '', 'Los diez cálculos conservan 1000 réplicas finitas para todas las métricas. Las estimaciones puntuales del escenario All reproducen D13. Las ventanas temporales, exclusiones, código y semillas se conservan en los archivos de resultados. La amplitud de los cocientes Q2 impide convertirlos en porcentajes precisos de explicación causal.',
        '', '## Corrección de la cronología de LI',
        '', 'La fecha operativa del servicio es el 31 de octubre de 2024, no abril de 2025. Se verificó con la fuente primaria de [Enno et al. (2026)](https://doi.org/10.5194/amt-19-6681-2026) y [WMO OSCAR](https://space.oscar.wmo.int/satellites/view/meteosat_12). La referencia nueva se contrastó entre el BibTeX de la editorial y Crossref.',
        '', f"El primer producto local con modo O comienza en {meta['first_O']} UTC, coherente con esa fecha. El escenario D13 desde abril de 2025 conserva sus datos, pero se interpreta como una restricción temporal y no como comienzo del servicio operativo. Los cambios de campos de metadatos no fechan por sí solos la declaración del servicio.",
        '', '## Trazabilidad y reproducción',
        '', '**REPRODUCIBLE** para esta auditoría y sus sensibilidades con el archivo local documentado. Los productos originales requieren acceso a EUMETSAT y no se redistribuyen aquí.',
        '', '| Afirmación | Artefacto | Código |',
        '|---|---|---|',
        '| Cobertura independiente de destellos y lluvia | productos.parquet, cobertura_union.json, archivos_verificados.json | j_auditoria_li.py |',
        '| Exclusiones por mes y clase | cobertura_mensual.json, cobertura_por_clase.json | k_robustez_disponibilidad_li.py |',
        '| Reducción de la mezcla y dependencia entre días | results.json y 10 archivos con las réplicas | k_robustez_disponibilidad_li.py |',
        '| Tablas S13–S14 | supp_disponibilidad_D14.tex | l_informe_disponibilidad_li.py |',
        '', 'Los archivos de resultados están en `outputs/lightning-availability/`. El manifiesto conserva hashes de la tabla original, controles, protocolo de esta revisión y código. Se mantienen el método D5, los controles negativos como puerta de entrada y los multiplicadores D6 originales; estos últimos no se recalibran para los nuevos subconjuntos o bloques. No se añaden p-valores ni se sustituyen los resultados confirmatorios.',
        '', '```powershell', 'python codigo/j_auditoria_li.py --workers 6',
        'python codigo/k_robustez_disponibilidad_li.py --workers 6 --replicates 1000',
        'python codigo/l_informe_disponibilidad_li.py', '```',
        '', '## Revisión de integridad',
        '', 'La pregunta es si la contribución estadística de la composición de clases resiste la exclusión de ventanas sin observación completa y una dependencia de varios días. La evidencia directa son las reducciones emparejadas y sus intervalos, no una validación física de las etiquetas. Su alcance es regional y limitado al corto periodo LI. Los resultados se publican para todas las selecciones fijadas, sin escoger la más favorable.',
        '', 'Estado de integridad de esta comprobación: **COHERENT** si las afirmaciones se limitan a estabilidad frente a estos filtros y remuestreos. La auditoría de disponibilidad queda completada; permanece como limitación científica la eficiencia de detección desconocida para cada lugar y momento y la incertidumbre entre años de un registro corto.',
    ]
    (ROOT / 'generated/INFORME_DISPONIBILIDAD_LI_20261024.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print('D14 report and tables generated; all paired-reduction intervals positive:', all(positive))


if __name__ == '__main__':
    main()
