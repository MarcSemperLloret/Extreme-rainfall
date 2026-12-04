"""D17: supplementary table S18 (published-type classifiers, raw and season-standardised rates) and the descriptive
paired differences quoted in the text, from outputs/published-rule-sensitivities/.

usage: python s_suplemento_D17.py [--output path/to/supp_publicados_D17.tex]
"""
import argparse
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / 'outputs/published-rule-sensitivities'
R = json.loads((D / 'results.json').read_text(encoding='utf-8'))
D15 = json.loads((ROOT / 'outputs/classifier-comparison/results.json').read_text(encoding='utf-8'))
REG = {'ES51': 'Catalonia', 'ES52': 'Valencia region'}
CLS = [('dasilva300', 'Storm-scale lightning, 300 km'), ('dasilva100', 'Storm-scale lightning, 100 km'),
       ('lightning', 'LI, this study'), ('radar', 'Radar'), ('molnar', 'Event-level lightning')]
PAIRS = [('molnar', 'dasilva300', 'convective'), ('molnar', 'dasilva300', 'reduction'), ('molnar', 'radar', 'reduction')]


def num(v):
    return f'{v:.1f}'.replace('-', '$-$') if round(v, 1) != 0 else '0.0'


def cell(d):
    lo, hi = d['ci95']
    return f"{num(d['estimate'])} ({num(lo)} to {num(hi)})"


def paired(reg, a, b, q):
    rep = json.loads((D / f'replicas_{reg}.json').read_text(encoding='utf-8'))
    s = R['cells'][reg]['summary']
    d = np.array([r[f'{a}|{q}'] - r[f'{b}|{q}'] for r in rep], float)
    d = d[np.isfinite(d)]
    lo, hi = np.percentile(d, [2.5, 97.5])
    return dict(estimate=s[f'{a}|{q}']['estimate'] - s[f'{b}|{q}']['estimate'], ci95=[float(lo), float(hi)])


body = []
for reg in ('ES51', 'ES52'):
    s = R['cells'][reg]['summary']; sh = R['cells'][reg]['shares']
    common = D15['cells'][f'{reg}|block1']['summary']
    body.append(r'\multicolumn{7}{@{}l}{\textit{' + REG[reg] + r'}}\\')
    for k, lab in CLS:
        share = '/'.join(f"{round(100 * sh[k][t])}" for t in ('convective', 'ambiguous', 'stratiform'))
        base = common if k in ('lightning', 'radar') else s
        values = [base[f'{k}|convective'], s[f'{k}|convective|std'], base[f'{k}|stratiform'],
                  s[f'{k}|stratiform|std'], base[f'{k}|reduction']]
        body.append(f'{lab} & {share} & ' + ' & '.join(cell(item) for item in values) + r'\\')
    ranges = ('range|convective|raw', 'range|convective|std', 'range|stratiform|raw', 'range|stratiform|std')
    body.append(r'Range across rules & & ' + ' & '.join(cell(s[x]) for x in ranges) + r' & \\')
    for a, b, q in PAIRS:
        d = paired(reg, a, b, q)
        lab = {'molnar': 'Event-level', 'dasilva300': 'storm-scale', 'radar': 'radar'}
        cells = [''] * 5
        cells[0 if q == 'convective' else 4] = cell(d)
        body.append(f"{lab[a]} $-$ {lab[b]}, paired & & " + ' & '.join(cells) + r'\\')
    body.append(r'\midrule')
body = body[:-1]
cap = (r'Rules applied to 568\,526 common wet intervals (July 2024--October 2026). Storm-scale lightning uses 5\,km and '
       r'$[t-10,t+40]$ min for the convective class, with $t$ the 30-min interval start. The no-flash class uses 300 or 100\,km '
       r'in a centred 180-min window. The flash domain truncates the 300-km circle. The event rule groups wet intervals with gaps '
       r'of at most 2\,h and uses any flash within 30\,km in $[t-30,t+60)$ min of a constituent wet interval. '
       r'Shares: convective/ambiguous/stratiform (\%). Rates in \%\,$^\circ$C$^{-1}$, reductions and differences in percentage points per degree, 95\,\% percentile intervals from 1000 paired day-bootstrap replicates. '
       r'Std: class rate weighted to the pooled season shares within each dewpoint bin, renormalised to seasons represented in the class. '
       r'The raw LI and radar intervals reuse the bootstrap of the main table (D15). The standardised estimates, range intervals and paired differences use the shared D17 draws.')
tex = '\n'.join([r'\begin{table}[t]', r'\centering', r'\caption{' + cap + '}', r'\label{tab:S18}', r'\footnotesize', r'\vspace{6pt}',
                 r'\begin{adjustbox}{max width=\textwidth}', r'\begin{tabular}{@{}lllllll@{}}', r'\toprule',
                 r'Classifier & Shares & Convective & Conv., std & Stratiform & Strat., std & Reduction\\', r'\midrule', *body,
                 r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}', ''])
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path, default=ROOT / 'generated/tables/supp_publicados_D17.tex')
output = parser.parse_args().output
output.parent.mkdir(parents=True, exist_ok=True)
output.write_text(tex, encoding='utf-8')
print(output)
for reg in ('ES51', 'ES52'):
    for a, b, q in PAIRS:
        d = paired(reg, a, b, q); print(reg, a, b, q, round(d['estimate'], 2), [round(x, 2) for x in d['ci95']])
