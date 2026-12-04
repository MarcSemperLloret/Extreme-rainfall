"""D15: supplementary table S16 (paired classifier contrasts) from outputs/classifier-comparison/results.json.

usage: python n_suplemento_D15.py
"""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
R = json.loads((ROOT / 'outputs/classifier-comparison/results.json').read_text(encoding='utf-8'))
OUT = ROOT / 'generated/tables/supp_clasificadores_D15.tex'
REG = {'ES51': 'Catalonia', 'ES52': 'Valencia region'}
CMP = [('radar', 'Radar $-$ LI'), ('combined', 'LI or radar $-$ LI'), ('lightning_px', 'LI parallax $-$ LI')]
COLS = ['convective', 'stratiform', 'gap', 'reduction']


def num(v):
    return f'{v:.1f}'.replace('-', '$-$') if round(v, 1) != 0 else '0.0'


def cell(d):
    lo, hi = d['ci95']
    return f"{num(d['estimate'])} ({num(lo)} to {num(hi)})"


def holm():
    return {(x['region'], x['cls']): x['p_holm'] for x in R['primary_family']}


rows = []
H = holm()
for reg in ('ES51', 'ES52'):
    rows.append(r'\multicolumn{5}{@{}l}{\textit{' + REG[reg] + '}}\\\\')
    for blk, bname in (('block1', 'days'), ('block7', '7-day blocks')):
        s = R['cells'][f'{reg}|{blk}']['summary']
        for k, lab in CMP:
            rows.append(f'{lab}, {bname} & ' + ' & '.join(cell(s[f'{k}-lightning|{c}']) for c in COLS) + r'\\')
    rows.append(r'\midrule')
rows = rows[:-1]
ph = H
cap = (r'Paired differences between classifiers on the same 568\,526 wet intervals (July 2024--October 2026), '
       r'in percentage points per degree, with 95\,\% percentile intervals from 1000 paired replicates by day or by 7-day calendar blocks. '
       r'Gap: change in the convective-minus-stratiform slope difference. Reduction: change in the mixture reduction '
       r'(non-ambiguous slope minus slope at fixed convective fraction). The four radar-minus-LI class differences by day form the primary family: '
       f"Holm-adjusted $p$ = {ph[('ES51','convective')]:.3f} and {ph[('ES51','stratiform')]:.3f} in Catalonia, "
       f"{ph[('ES52','convective')]:.3f} and {ph[('ES52','stratiform')]:.3f} in Valencia. Other rows are descriptive.")
tex = '\n'.join([
    r'\begin{table}[t]', r'\centering', r'\caption{' + cap + '}', r'\label{tab:S16}', r'\small', r'\vspace{6pt}',
    r'\begin{adjustbox}{max width=\textwidth}', r'\begin{tabular}{@{}lllll@{}}', r'\toprule',
    r'Contrast & Convective & Stratiform & Gap & Reduction\\', r'\midrule', *rows, r'\bottomrule', r'\end{tabular}',
    r'\end{adjustbox}', r'\end{table}', ''])
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(tex, encoding='utf-8')
print(OUT)
