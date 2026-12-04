"""Supplementary tables S2-S7 (LaTeX) generated from the result files -> generated/tables/supp_tables.tex.

S2 negative controls (all runs, including the failed ones)   S3 secondary cells (percentiles, seasons, durations)
S4 sensitivities (QC, radar thresholds)                       S5 quantile regression and ERA5 dewpoint
S6 bootstrap p-values and Holm                                S7 Q3 (SST, autumn, coastal)

usage: python e_suplemento.py
"""
from pathlib import Path
import json,math
D=Path(__file__).resolve().parents[1]/'outputs'/'primary-analysis';OUT=Path(__file__).resolve().parents[1]/'generated'/'tables'/'supp_tables.tex'
P=Path(__file__).resolve().parents[1]/'preprocessing/observations/results/art9_escalado/c_escalado/previo_D8_sin_xema2026'
J=lambda f:json.loads((D/f).read_text(encoding='utf-8'))
R=J('resultados.json');C=J('controles.json');S=J('sensibilidades.json');Q=J('q3_sst.json');PV=J('pvalores.json')
REG={'ES51':'Catalonia','ES52':'Valencia'};CLS={'radar':'radar','rayos':'lightning'}

def f(d,nd=1):
    if not d or d.get('rate') is None or not math.isfinite(d['rate']): return 'n.c.'
    lo,hi=d['ci95'];lo='--' if lo is None or not math.isfinite(lo) else f'{lo:.{nd}f}';hi='--' if hi is None or not math.isfinite(hi) else f'{hi:.{nd}f}'
    return f"{d['rate']:.{nd}f} ({lo}, {hi})"
def n(d): return f"{d['n']:,}".replace(',','\\,') if d and 'n' in d else ''

def cname(k):
    k=k.replace('|',' ').replace('ES51','Catalonia').replace('ES52','Valencia')
    return k.replace('dewpoint_permuted_full_calibrated_D6','dewpoint permuted (calibrated)').replace('dewpoint_permuted_full','dewpoint permuted').replace('type_permuted_H1','type labels permuted (H1)')

def table(cap,lab,cols,rows,size='\\footnotesize'):
    t=[f'\\begin{{table}}[p]\\centering\\caption{{{cap}}}\\label{{{lab}}}{size}\\begin{{adjustbox}}{{max width=\\textwidth}}',f'\\begin{{tabular}}{{@{{}}{"l"*len(cols)}@{{}}}}\\toprule',' & '.join(cols)+'\\\\\\midrule']
    t+=[' & '.join(r)+'\\\\' for r in rows];t+=['\\bottomrule\\end{tabular}\\end{adjustbox}\\end{table}','']
    return '\n'.join(t)

out=[]
# S2 controls
old1=json.loads((D.parent.parent/'preprocessing/observations/results/art9_escalado/c_escalado/controles_estimador_v1_FALLIDO.json').read_text(encoding='utf-8')) if False else None
rows=[]
src={'original estimator (BIC lower segment)':'controles_estimador_v1_FALLIDO.json','single slope, common bins (D5)':'controles_estimador_v2.json'}
base=Path(__file__).resolve().parents[1]/'preprocessing/observations/results/art9_escalado/c_escalado'
for lab,fn in src.items():
    c=json.loads((base/fn).read_text(encoding='utf-8'))
    for k,v in c.items():
        if isinstance(v,dict) and 'share_ci_includes_0' in v: rows.append([lab,cname(k),f"{v['share_ci_includes_0']:.3f}",str(v['n_permutations']),'yes' if v['share_ci_includes_0']>=0.92 else '\\textbf{no}'])
pre=json.loads((P/'controles.json').read_text(encoding='utf-8'))
for lab,c in (('D6 calibrated, before D8',pre),('final run after D8',C)):
    for k,v in c.items():
        if isinstance(v,dict) and 'share_ci_includes_0' in v and ('calibrated' in k or 'type' in k or lab.startswith('final')):
            rows.append([lab,cname(k),f"{v['share_ci_includes_0']:.3f}",str(v['n_permutations']),'yes' if v['passed'] else '\\textbf{no}'])
for r in ('ES51','ES52'):
    d=C[f'{r}|dewpoint_permuted_within_month_DIAGNOSTIC'];rows.append(['final run after D8',f'{REG[r]} dewpoint permuted within month (diagnostic)',f"slope {d['mean_rate']:.2f} ({d['p2_5']:.2f}, {d['p97_5']:.2f})",str(d['n']),'--'])
    k=C['D6_calibration'][r];rows.append(['final run after D8',f'{REG[r]} null calibration factor $k$',f"{k['k']:.3f} (SD$_\\mathrm{{null}}$ {k['sd_null']:.3f}, SE$_\\mathrm{{boot}}$ {k['se_boot']:.3f})",'100','--'])
out.append(table('Negative controls, all runs in chronological order. Share: fraction of permutations whose 95\\,\\% bootstrap interval includes zero (pass $\\geq 0.92$, the binomial tolerance adopted in D5 before the repeated runs; under the original 0.95 criterion the first run also failed for Catalonia, 0.920). The final run after D8 is the gate for all reported results.','tab:S2',['Run','Control','Share / value','Permutations','Pass'],rows))

# S3 secondary cells
rows=[]
for r in ('ES51','ES52'):
    for cl in ('radar','rayos'):
        for key,lab in [('P90','P90, 30 min'),('P99.9','P99.9, 30 min'),('MAM','spring (MAM)'),('JJA','summer (JJA)'),('SON','autumn (SON)'),('DJF','winter (DJF)'),('p1max','max 1 min'),('p10max','max 10 min'),('p60','1 h'),('p180','3 h')]:
            cells=[R['secondary'].get(f'{r}|{cl}|{key}|{k}') for k in ('pooled','convective','stratiform')]
            if not any(cells): continue
            rows.append([REG[r],CLS[cl],lab]+[f(x) for x in cells]+[n(cells[0])])
out.append(table('Secondary cells: scaling rates (\\%\\,$^\\circ$C$^{-1}$, 95\\,\\% interval, 200 day-bootstrap replicates) for other percentiles, seasons and durations. n.c.: not computable (fewer than 5 bins of 300 intervals).','tab:S3',['Region','Classifier','Cell','Pooled','Convective','Stratiform','$n$ pooled'],rows,'\\scriptsize'))

# S4 sensitivities
rows=[]
for r in ('ES51','ES52'):
    for key,lab in [('all_years|pooled','main (all classes, all years)'),('all_years|MAM|pooled','spring'),('all_years|JJA|pooled','summer'),('all_years|SON|pooled','autumn'),('all_years|DJF|pooled','winter'),('wet0.5|pooled','wet threshold 0.5 mm'),('no_DANA|pooled','without 2019/2024 flood days'),('validated_only|pooled','validated XEMA only'),('td_prev1h|pooled','dewpoint 1 h'),('td_prev6h|pooled','dewpoint 6 h'),('radar_40dBZ|convective','radar convective $\\geq$40 dBZ'),('radar_50dBZ|convective','radar convective $\\geq$50 dBZ')]:
        d=R['secondary'].get(f'{r}|{key}')
        if d: rows.append([REG[r],lab,f(d,2),n(d)])
out.append(table('Sensitivities of the pooled scaling rate (P99, 30 min; \\%\\,$^\\circ$C$^{-1}$, 95\\,\\% interval).','tab:S4',['Region','Variant','Rate','$n$'],rows))

# S5 QR and ERA5
qr_rows=[];era_rows=[]
cell_label={'pooled':'P','convective':'C','stratiform':'S'}
for k,v in S['quantile_regression'].items():
    r,cl,s=k.split('|');qr_rows.append([REG[r],'all years' if cl=='all_years' else CLS[cl],cell_label.get(s,s),f(v)])
for k,v in S['era5_dewpoint'].items():
    r,cl,s=k.split('|')
    if 'error' in v: raise ValueError(f'Incomplete ERA5 sensitivity: {k}: {v}')
    era_rows.append([REG[r],'all years' if cl=='all_years' else CLS[cl],cell_label.get(s,s.replace('season_','')),f(v['era5']),f(v['station_same_intervals']),f"{v['corr_station_era5']:.2f}",f"{v['bias_era5_minus_station']:+.2f}",n(v['era5'])])
cov=S['era5_coverage']
coverage_audit=J('../comprobacion_era5_20261024/auditoria_cobertura.json')
caption=(f"Quantile-regression and ERA5 dewpoint sensitivities (rates in \\%\\,$^\\circ$C$^{{-1}}$, 95\\,\\% day-bootstrap intervals, 200 replicates). "
         f"ERA5 covers {cov['n_months']} months ({cov['months'][0]} to {coverage_audit['end_utc'][:10]}), with no internal hourly gaps. "
         "P: pooled, including ambiguous intervals; C/S: convective/stratiform observational labels. "
         "ERA5 and station estimates use identical intervals within each row ($n$), excluding gauge records after the ERA5 endpoint. "
         "D7 estimates bins separately within each subset and for each dewpoint source; these are sensitivity estimates, not common-bin H1--H3 tests. "
         "$r$: dewpoint correlation; bias: ERA5 minus station (\\,$^\\circ$C).")
def s5_panel(title,cols,rows):
    return '\n'.join([f'\\textbf{{{title}}}\\par\\smallskip',
                      '\\begin{tabular}{@{}'+'l'*len(cols)+'@{}}\\toprule',
                      ' & '.join(cols)+'\\\\\\midrule',
                      *[' & '.join(row)+'\\\\' for row in rows],
                      '\\bottomrule\\end{tabular}'])
out.append('\n'.join([f'\\begin{{table}}[p]\\centering\\caption{{{caption}}}\\label{{tab:S5}}\\footnotesize',
                      s5_panel('(a) Quantile regression ($\\tau=0.99$, log intensity on station dewpoint)', ['Region','Classifier','Cell','Rate'],qr_rows),
                      '\\par\\medskip',
                      s5_panel('(b) ERA5 2-m dewpoint and station dewpoint on the same intervals', ['Region','Classifier','Cell','ERA5','Station','$r$','Bias','$n$'],era_rows),
                      '\\end{table}','']))

# S6 p-values
rows=[]
for fam,lab in (('holm_radar','radar (primary)'),('holm_rayos','lightning (replication)')):
    for k,v in PV[fam].items():
        r,h=k.split('|');cl='radar' if 'radar' in fam else 'rayos';c=PV['cells'][f'{r}|{cl}']
        det={'H1':f"conv {c['H1']['p_conv']:.3f}; strat {c['H1']['p_strat']:.3f}",'H2':'','H3':f"conv {c['H3']['p_convective']:.3f}; strat {c['H3']['p_stratiform']:.3f}"}[h]
        rows.append([lab,REG[r],h,f"{v['p']:.3f}",det,f"{v['p_holm']:.3f}",'yes' if v['rejected_null'] else 'no'])
out.append(table('Bootstrap $p$-values (1000 day-bootstrap replicates, $(b+1)/(B+1)$) for the pre-declared hypotheses and Holm correction within each family of six tests. H1 and H2 one-sided; H3 equivalence (two one-sided tests, margin $\\pm2$\\,\\%\\,$^\\circ$C$^{-1}$ around CC), requiring both types. Supported: null rejected at 5\\,\\% after Holm.','tab:S6',['Family','Region','Hypothesis','$p$','Components','$p_\\mathrm{Holm}$','Supported'],rows))

# S7 Q3
rows=[]
for k,v in Q.items():
    p=k.split('|');rows.append([REG[p[0]],' '.join(p[3:]),f(v),n(v)+(f" ({v['stations']} stations)" if 'stations' in v else '')])
out.append(table('Q3: scaling of autumn (SON) P99 30-min rainfall at coastal stations with the previous day\'s sea-surface temperature (OISST v2.1, nearest sea pixel within 32.5\\,km), \\%\\,$^\\circ$C$^{-1}$.','tab:S7',['Region','Cell','Rate','$n$'],rows))
# ------------------------------------------------------------------ D9 robustness (added after the primary results)
RB=J('robustez.json');VN={'main_10km':'main (10 km, $\\geq$1 flash)','radius_5km':'radius 5 km','radius_20km':'radius 20 km','two_flashes':'$\\geq$2 flashes',
    'ambiguous_as_convective':'ambiguous $\\to$ convective','ambiguous_as_stratiform':'ambiguous $\\to$ stratiform'}
rows=[]
for k,v in RB['rayos_variantes'].items():
    r,var=k.split('|');sh=v['shares']
    rows.append([REG[r],VN[var],f"{100*sh['convective']:.0f}/{100*sh['ambiguous']:.0f}/{100*sh['stratiform']:.0f}",f(v['pooled']),f(v['convective']),f(v['stratiform']),f(dict(rate=v['H1_conv']['diff'],ci95=v['H1_conv']['ci95'])),f"{v['Q2_share']:.2f}"])
out.append(table('Lightning-classifier variants (D9.3): shares of convective/ambiguous/stratiform intervals (\\%), scaling rates (\\%\\,$^\\circ$C$^{-1}$, 95\\,\\% interval, 200 day-bootstrap replicates), pooled-minus-convective difference (H1) and share of the pooled excess explained by the type shift (Q2).','tab:S8',['Region','Variant','Shares','Pooled','Convective','Stratiform','H1','Q2 share'],rows,'\\scriptsize'))
rows=[]
for r in ('ES51','ES52'):
    E=RB['espacial'];rows.append([REG[r],'pooled, raw intensity',f(R['secondary'][f'{r}|all_years|pooled'])])
    m=C[f'{r}|dewpoint_permuted_within_month_DIAGNOSTIC'];rows.append([REG[r],'null: dewpoint shuffled within calendar month',f"{m['mean_rate']:.1f} ({m['p2_5']:.1f}, {m['p97_5']:.1f})"])
    m=E[f'perm|{r}|station_month'];rows.append([REG[r],'null: dewpoint shuffled within station $\\times$ month',f"{m['mean_rate']:.1f} ({m['p2_5']:.1f}, {m['p97_5']:.1f})"])
    AS=J('anomalias_D12_station.json');AM=J('anomalias_D11.json')
    rows.append([REG[r],'centred on station (station contrasts adjusted)',f(AS[f'{r}|all']['pooled'])])
    rows.append([REG[r],'centred on station and calendar month (event scale)',f(AM[f'{r}|all']['pooled'])])
    for lab,A_ in (('station',AS),('station-month',AM)):
        for t in ('pooled','convective','stratiform'): rows.append([REG[r],f'centred on {lab}, lightning {t}',f(A_[f'{r}|rayos'][t])])
out.append(table('Climatological diagnostics (D4 diagnostic, D9.1, D11 and D12): permutation nulls (mean and 2.5--97.5\\,\\% of 200 or 100 permutations) and scaling rates with dewpoint and intensity jointly centred on each station or on each station and calendar month (\\%\\,$^\\circ$C$^{-1}$, 95\\,\\% interval, 200 day-bootstrap replicates).','tab:S9',['Region','Quantity','Rate'],rows))
rows=[]
for k,v in RB['q2_estacion'].items():
    r,cl,se=k.split('|')
    if v is None: rows.append([REG[r],CLS[cl],se,'n.c.','','','','']);continue
    sh=v['share_explained'];ci=v['share_ci95']
    rows.append([REG[r],CLS[cl],se,f"{v['rate_observed_conv_strat']:.1f}",f"{v['rate_fixed_fraction']:.1f}",f"{v['rates']['convective']:.1f} / {v['rates']['stratiform']:.1f}",f"{sh:.2f} ({ci[0]:.2f}, {ci[1]:.2f})",f"{v['n']:,}".replace(',','\\,')])
out.append(table('Rain-type decomposition within each season (D9.2): observed convective-plus-stratiform rate, rate with the convective fraction fixed, within-type rates and share of the excess explained (95\\,\\% interval from 200 day-bootstrap replicates; unstable where the observed rate is close to the mean type rate).','tab:S10',['Region','Classifier','Season','Observed','Fraction fixed','Conv. / strat.','Share','$n$'],rows,'\\scriptsize'))
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text('\n'.join(out),encoding='utf-8');print('ok',OUT)
