"""D20: supplementary tables S21 (support of the class P99s) and S22 (sensitivity to the >= 20 mm neighbour filter).

usage: python z_suplemento_D20.py
"""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
R = json.loads((ROOT / 'outputs/sample-support/results.json').read_text(encoding='utf-8'))
OUT = ROOT / 'generated/tables/supp_soporte_filtro_D20.tex'
REG = {'ES51': 'Catalonia', 'ES52': 'Valencia region'}
NAME = {'lightning': 'LI', 'lightning_px': 'LI, parallax', 'radar': 'Radar', 'combined': 'LI or radar'}


def num(v):
    t = f'{v:.1f}'
    return t.replace('-', '$-$') if float(t) != 0 else '0.0'


rows = []
for reg in ('ES51', 'ES52'):
    rows.append(r'\multicolumn{6}{@{}l}{\textit{' + REG[reg] + r'}}\\')
    for k, l in NAME.items():
        for t in ('convective', 'stratiform'):
            s = R['support'][f'{reg}|{k}|{t}']
            rows.append(f"{l} & {t} & {s['bins']} & {s['n_min']} / {s['n_median']:.0f} & {s['exceed_min']} & {s['days_min']} / {s['days_median']:.0f}\\\\")
    rows.append(r'\midrule')
rows = rows[:-1]
cap = (r'Support of the class P99s on the common 2024--2026 intervals, per region, classifier and class: number of common dewpoint bins with at least 300 class intervals, '
       r'minimum and median class intervals per bin, minimum number of intervals at or above the class P99 in a bin, and minimum and median number of distinct days among those intervals.')
t21 = '\n'.join([r'\begin{table}[t]', r'\centering', r'\caption{' + cap + '}', r'\label{tab:S21}', r'\small',
                 r'\begin{tabular}{@{}llrrrr@{}}', r'\toprule', r'Classifier & Class & Bins & Intervals (min / median) & Exceedances (min) & Days (min / median)\\', r'\midrule',
                 *rows, r'\bottomrule', r'\end{tabular}', r'\end{table}', ''])
QTY = [('full_pooled', 'Pooled, full record'), ('pooled', 'Pooled, common intervals'), ('lightning|convective', 'LI convective'), ('lightning|stratiform', 'LI stratiform'),
       ('radar|convective', 'Radar convective'), ('radar|stratiform', 'Radar stratiform'), ('radar-lightning|stratiform', 'Radar $-$ LI stratiform'),
       ('radar-lightning|convective', 'Radar $-$ LI convective'), ('lightning|reduction', 'LI mixture reduction'), ('radar|reduction', 'Radar mixture reduction')]
rows = []
for reg in ('ES51', 'ES52'):
    o = R['filter'][reg]; s = o['summary']
    rows.append(r'\multicolumn{4}{@{}l}{\textit{' + REG[reg] + f" (added intervals: {o['n_full']['unfiltered'] - o['n_full']['filtered']} full record, {o['n_common']['unfiltered'] - o['n_common']['filtered']} common)" + r'}}\\')
    for k, l in QTY:
        if k == 'full_pooled':
            f, u, c = s['full_pooled_filtered'], s['full_pooled_unfiltered'], s['full_pooled|change']
        else:
            f, u, c = s[f'{k}|filtered'], s[f'{k}|unfiltered'], s[f'{k}|change']
        rows.append(f"{l} & {num(f['estimate'])} & {num(u['estimate'])} & {num(c['estimate'])} ({num(c['ci95'][0])} to {num(c['ci95'][1])})\\\\")
    rows.append(r'\midrule')
rows = rows[:-1]
cap = (r'Sensitivity to the quality filter that removes 30-min totals of at least 20\,mm without a gauge within 25\,km recording at least 1\,mm. '
       r'The removed intervals were rebuilt with the same code and added back. Rates and differences in \%\,$^\circ$C$^{-1}$ or percentage points per degree; '
       r'change with 95\,\% interval from 1000 paired day-bootstrap replicates.')
t22 = '\n'.join([r'\begin{table}[t]', r'\centering', r'\caption{' + cap + '}', r'\label{tab:S22}', r'\small',
                 r'\begin{tabular}{@{}llll@{}}', r'\toprule', r'Quantity & With filter & Without filter & Change\\', r'\midrule',
                 *rows, r'\bottomrule', r'\end{tabular}', r'\end{table}', ''])
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(t21 + '\n' + t22, encoding='utf-8')
print(OUT)
