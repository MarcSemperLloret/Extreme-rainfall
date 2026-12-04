"""D18 and D19: supplementary tables S19 (heavy rain without lightning) and S20 (mixture reduction on the common population).

usage: python x_suplemento_D18_D19.py
"""
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
R18 = json.loads((ROOT / 'outputs/heavy-rain-without-lightning/results.json').read_text(encoding='utf-8'))
R19 = json.loads((ROOT / 'outputs/common-sample-mixture/results.json').read_text(encoding='utf-8'))
OUT = ROOT / 'generated/tables/supp_sin_rayos_D18_D19.tex'
REG = {'ES51': 'Catalonia', 'ES52': 'Valencia region'}


def num(v, d=1):
    t = f'{v:.{d}f}'
    return t.replace('-', '$-$') if float(t) != 0 else f'{0:.{d}f}'


def cell(x, d=1, pct=False):
    k = 100 if pct else 1
    lo, hi = x['ci95']
    return f"{num(k * x['estimate'], d)} ({num(k * lo, d)} to {num(k * hi, d)})"


rows = []
for reg in ('ES51', 'ES52'):
    P1 = R18['P1']; P3 = R18['P3']; P4 = R18['P4'][reg]['summary']
    rows.append(r'\multicolumn{3}{@{}l}{\textit{' + REG[reg] + r'}}\\')
    for thr in (5, 10, 20):
        for rad in (10, 30, 50):
            a = P1[f'{reg}|{thr}|{rad}|no_lightning']; e = P1[f'{reg}|{thr}|{rad}|echo_given_no_lightning']
            rows.append(f"No flash within {rad}\\,km, p30 $\\geq$ {thr}\\,mm (\\%; with echo $\\geq$45\\,dBZ) & {cell(a, 0, True)}; {cell(e, 0, True)} & $n$={a['n']}\\\\")
    rows.append(f"No flash within 30\\,km, p30 $\\geq$ 10\\,mm, LI availability screened (\\%) & {cell(P1[f'{reg}|10|30|screened'], 0, True)} & $n$={P1[f'{reg}|10|30|screened']['n']}\\\\")
    for se in ('DJF', 'MAM', 'JJA', 'SON'):
        x = P1[f'{reg}|10|30|season|{se}']
        rows.append(f"No flash within 30\\,km, p30 $\\geq$ 10\\,mm, {se} (\\%) & {cell(x, 0, True)} & $n$={x['n']}\\\\")
    rows.append(f"Day minus night share (percentage points) & {cell(R18['P2'][f'{reg}|day_minus_night'], 0, True)} & \\\\")
    lab = {'tb_ir': 'Cloud-top IR temperature (K)', 'cape': 'CAPE (J\\,kg$^{-1}$)', 'tcwv': 'Total column water vapour (kg\\,m$^{-2}$)',
           'freezing_level_m': 'Freezing level (m)', 't500': 'Temperature at 500\\,hPa ($^\\circ$C)'}
    for v, l in lab.items():
        x = P3[f'{reg}|{v}']
        rows.append(f"{l}: medians {num(x['median_no_lightning'])} / {num(x['median_lightning'])}, difference & {cell(x)} & $n$={x['n_no_lightning']}/{x['n_lightning']}\\\\")
    for k, l in (('effect_echo', 'Slope change, removing convective-echo intervals'), ('effect_matched', 'Slope change, removing intensity-matched controls'),
                 ('echo_minus_matched', 'Difference of the two'), ('reduction_3_minus_2', 'Extra mixture reduction, three components')):
        rows.append(f"{l} (points per degree) & {cell(P4[k])} & \\\\")
    rows.append(r'\midrule')
rows = rows[:-1]
cap19 = (r'Heavy rain without lightning (D18), July 2024--October 2026 common sample. Shares with 95\,\% intervals from 1000 replicates of regional rain episodes; '
         r'physical traits compare convective-echo ($\geq$45\,dBZ) intervals of at least 10\,mm with no flash within 30\,km against those with a flash within 10\,km (ERA5 at the preceding hour; GridSat-B1 for 2024--2025 only; '
         r'freezing level interpolated between 850 and 500\,hPa). Slope changes refer to the LI no-lightning class, 1000 paired day-bootstrap replicates.')
t19 = '\n'.join([r'\begin{table}[p]', r'\centering', r'\caption{' + cap19 + '}', r'\label{tab:S19}', r'\scriptsize', r'\begin{adjustbox}{max width=\textwidth}',
                 r'\begin{tabular}{@{}lll@{}}', r'\toprule', r'Quantity & Estimate (95\,\% interval) & Sample\\', r'\midrule', *rows, r'\bottomrule', r'\end{tabular}', r'\end{adjustbox}', r'\end{table}', ''])
rows = []
names = {'dasilva300': 'Storm-scale lightning, 300\\,km', 'dasilva100': 'Storm-scale lightning, 100\\,km', 'lightning': 'LI, this study', 'radar': 'Radar', 'molnar': 'Event-level lightning'}
for reg in ('ES51', 'ES52'):
    c = R19['cells'][reg]
    rows.append(r'\multicolumn{3}{@{}l}{\textit{' + REG[reg] + f" ($n={c['n']:,}$)".replace(',', r'\,') + r'}}\\')
    for k, l in names.items():
        rows.append(f"{l} & {cell(c['summary'][k])} & {num(c['own_population'][k])}\\\\")
    rows.append(f"Range across rules & {cell(c['summary']['range'])} & \\\\")
    rows.append(r'\midrule')
rows = rows[:-1]
cap20 = (r'Mixture reduction (percentage points per degree) of each rule on the intervals that all rules classify unambiguously (D19), with 95\,\% intervals from 1000 paired day-bootstrap replicates, '
         r'and on each rule\textquotesingle s own non-ambiguous sample (table~S18). On the common population the three lightning rules coincide by construction.')
t20 = '\n'.join([r'\begin{table}[t]', r'\centering', r'\caption{' + cap20 + '}', r'\label{tab:S20}', r'\small', r'\begin{tabular}{@{}lll@{}}', r'\toprule',
                 r'Rule & Common population & Own population\\', r'\midrule', *rows, r'\bottomrule', r'\end{tabular}', r'\end{table}', ''])
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(t19 + '\n' + t20, encoding='utf-8')
print(OUT)
