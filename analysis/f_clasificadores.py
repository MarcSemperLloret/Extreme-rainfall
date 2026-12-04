"""D10: four rain-type classifiers on the SAME wet intervals (2024-07-04 .. 2026-10-15), robustness only.

lightning      article-9 rule with L2 positions (flash within 10 km/+-10 min -> convective; none within 30 km/+-30 min -> stratiform)
lightning_px   same rule with flashes corrected for parallax at 8 km (article 11, D2)
radar          OPERA CIRRUS zmax6 >= 45 dBZ convective, < 35 dBZ stratiform
combined       convective if lightning-convective OR zmax6 >= 45; stratiform if no flash within 30 km AND zmax6 < 35
Common sample: wet intervals of the article-9 table with radar observed (3 measured frames, finite zmax6), excluding
the clutter stations of article 11 D1 (station frequency of zmax6 >= 45 above Q3 + 3 IQR of its network).
Output: c_escalado/clasificadores_D10.json

usage: python f_clasificadores.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
R11=c.CONV/'results/art11_rayos';_D={}

def build():
    T=c.load();T=T[(T.bin_start>='2024-07-04')&(T.bin_start<'2026-10-16')].copy();T['station']=T.station.astype(str)
    Rd=pd.read_parquet(R11/'b_radar/radar.parquet');Rd['station']=Rd.station.astype(str)
    ok=Rd[(Rd.nframes==3)&Rd.zmax6.notna()];f=ok.assign(core=ok.zmax6>=45).groupby(['net','station']).core.mean();clut=set()
    for net,v in f.groupby(level=0):
        q1,q3=v.quantile(.25),v.quantile(.75);clut|=set(v[v>q3+3*(q3-q1)].index)
    T=T.merge(Rd[['net','station','bin_start','zmax6','nframes']],on=['net','station','bin_start'],how='inner')
    T=T[(T.nframes==3)&T.zmax6.notna()&~pd.Series(list(zip(T.net,T.station)),index=T.index).isin(clut)]
    B=pd.read_parquet(R11/'a_bins/bins.parquet',columns=['net','station','bin_start']);B['station']=B.station.astype(str)
    B=B.join(pd.read_parquet(R11/'b_rayos/conteos_H8.parquet',columns=['n10','n30w']).rename(columns={'n10':'px10','n30w':'px30'}))
    T=T.merge(B,on=['net','station','bin_start'],how='left')
    l10,l30=T.flashes_10km.fillna(0).values,T.flashes_30km.fillna(0).values;p10,p30=T.px10.fillna(0).values,T.px30.fillna(0).values;z=T.zmax6.values
    lab=lambda conv,strat:np.where(conv,'convective',np.where(strat,'stratiform','ambiguous'))
    T['lightning']=lab(l10>0,l30==0);T['lightning_px']=lab(p10>0,p30==0);T['radar']=lab(z>=45,z<35);T['combined']=lab((l10>0)|(z>=45),(l30==0)&(z<35))
    return T,len(clut)

def _init():
    T,_=build();_D['T']=T

def job(args):
    reg,cls=args;T=_D['T'];S=T[T.region==reg];td=S.td_prev3h.values;p=S.p30.values;typ=S[cls].values;days=S.day.values
    E=c.edges_of(td);est={k:c.rate(td[m],p[m],edges=E)[0] for k,m in (('pooled',np.ones(len(td),bool)),('convective',typ=='convective'),('stratiform',typ=='stratiform'))}
    g=np.random.default_rng(abs(hash((reg,cls)))%2**32);b=c.DayBoot(days);dr={k:[] for k in ('pooled','convective','stratiform','H1')}
    for _ in range(200):
        i=c._draw(b,g);e=c.edges_of(td[i]);pr=c.rate(td[i],p[i],edges=e)[0];cv=i[typ[i]=='convective'];st=i[typ[i]=='stratiform']
        rc=c.rate(td[cv],p[cv],edges=e)[0];dr['pooled'].append(pr);dr['convective'].append(rc);dr['stratiform'].append(c.rate(td[st],p[st],edges=e)[0]);dr['H1'].append(pr-rc)
    q=c.q2(td,p,typ)
    return reg,cls,dict(n=int(len(S)),shares={k:float(np.mean(typ==k)) for k in ('convective','ambiguous','stratiform')},
        **{k:dict(rate=float(est[k]),ci95=c.ci(dr[k],False)) for k in ('pooled','convective','stratiform')},
        H1=dict(diff=float(est['pooled']-est['convective']),ci95=c.ci(dr['H1'],False)),Q2=q)

def main():
    T,ncl=build();print('sample',len(T),T.groupby('region').size().to_dict(),'clutter stations',ncl,flush=True)
    res={'sample':dict(n=int(len(T)),by_region=T.groupby('region').size().to_dict(),clutter_stations_excluded=ncl),'cells':{}}
    with ProcessPoolExecutor(4,initializer=_init) as ex:
        for reg,cls,o in ex.map(job,[(r,k) for r in ('ES51','ES52') for k in ('lightning','lightning_px','radar','combined')]):
            res['cells'][f'{reg}|{cls}']=o;print(reg,cls,{k:round(o[k]['rate'],2) for k in ('pooled','convective','stratiform')},'H1',round(o['H1']['diff'],2),o['H1']['ci95'],'Q2',round(o['Q2']['share_explained'],2) if o['Q2'] else None,flush=True)
    (c.OUT/'clasificadores_D10.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8');print('ok')

if __name__=='__main__': main()
