"""D16: supplementary table S17 (classifier contrasts under seasonal control) from outputs/seasonal-standardisation/results.json.

usage: python p_suplemento_D16.py
"""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
R = json.loads((ROOT / 'outputs/seasonal-standardisation/results.json').read_text(encoding='utf-8'))
OUT = ROOT / 'generated/tables/supp_estacional_D16.tex'
REG = {'ES51': 'Catalonia', 'ES52': 'Valencia region'}
VAR = {'centred': 'centred on station and month', 'son': 'autumn only'}
ROWS = [('lightning|convective', 'LI convective'), ('radar|convective', 'Radar convective'),
        ('lightning|stratiform', 'LI stratiform'), ('radar|stratiform', 'Radar stratiform'),
        ('radar-lightning|convective', 'Radar $-$ LI, convective'), ('radar-lightning|stratiform', 'Radar $-$ LI, stratiform'),
        ('lightning|reduction', 'LI mixture reduction'), ('radar|reduction', 'Radar mixture reduction'),
        ('radar-lightning|reduction', 'Radar $-$ LI, mixture reduction')]


def num(v):
    return f'{v:.1f}'.replace('-', '$-$') if round(v, 1) != 0 else '0.0'


def cell(d):
    lo, hi = d['ci95']
    return f"{num(d['estimate'])} ({num(lo)} to {num(hi)})"


body = []
for reg in ('ES51', 'ES52'):
    body.append(r'\multicolumn{3}{@{}l}{\textit{' + REG[reg] + r'}}\\')
    for k, lab in ROWS:
        body.append(f'{lab} & ' + ' & '.join(cell(R['cells'][f'{reg}|{v}']['summary'][k]) for v in VAR) + r'\\')
    n = [R['cells'][f'{reg}|{v}']['n'] for v in VAR]
    body.append(r'$n$ & ' + ' & '.join(f'{x:,}'.replace(',', r'\,') for x in n) + r'\\')
    body.append(r'\midrule')
body = body[:-1]
cap = (r'Classifier comparison of table~2 under seasonal control. Centred: dewpoint as an anomaly from, and intensity divided by '
       r'the P99 of, the station and calendar-month wet intervals of the full record (keys with at least 100 intervals). '
       r'Autumn: September--November intervals of the common sample, untransformed. Class rates in \%\,$^\circ$C$^{-1}$ (centred: '
       r'per degree of anomaly), differences and reductions in percentage points per degree; 95\,\% percentile intervals from 1000 paired '
       r'day-bootstrap replicates. Radar and LI or radar rules give mixture reductions of 2.9--3.4 (Catalonia) and 5.3--5.5 (Valencia) when centred. '
       r'The criterion fixed before computation (a contrast that passed with 7-day blocks keeps its sign with an interval excluding zero after centring) '
       r'is met in Valencia and not in Catalonia.')
tex = '\n'.join([r'\begin{table}[t]', r'\centering', r'\caption{' + cap + '}', r'\label{tab:S17}', r'\small', r'\vspace{6pt}',
                 r'\begin{adjustbox}{max width=\textwidth}', r'\begin{tabular}{@{}lll@{}}', r'\toprule',
                 r'Quantity & Centred on station and month & Autumn only\\', r'\midrule', *body, r'\bottomrule',
                 r'\end{tabular}', r'\end{adjustbox}', r'\end{table}', ''])
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(tex, encoding='utf-8')
print(OUT)
