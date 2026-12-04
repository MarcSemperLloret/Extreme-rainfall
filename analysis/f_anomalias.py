"""D11: event-scale scaling. Dewpoint anomaly from the station x calendar-month mean of wet intervals; intensity divided
by the station x calendar-month P99 of wet intervals (keys with >= 100 wet intervals). Same estimator (D5).
Output: c_escalado/anomalias_D11.json

usage: python f_anomalias.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
_D={}

import os
KEY=os.environ.get('ANOM_KEY','station_month')   # D12: 'station' or 'station_month'
def prep():
    T=c.load();T['key']=T.station.astype(str)+('|'+T.month.astype(str) if KEY=='station_month' else '');g=T.groupby('key')
    n=g.p30.transform('size');T=T[n>=100].copy();g=T.groupby('key')
    T['tda']=T.td_prev3h-g.td_prev3h.transform('mean');T['pn']=T.p30/g.p30.transform(lambda v:v.quantile(.99));return T

def _init(): _D['T']=prep()

def job(args):
    reg,cls=args;T=_D['T'];G=T[T.region==reg]
    if cls=='all': S=G;typ=None
    else: S=c.period(G,'rayos');typ=S.type.values
    td=S.tda.values;p=S.pn.values;days=S.day.values;E=c.edges_of(td);g=np.random.default_rng(abs(hash(args))%2**32);b=c.DayBoot(days)
    out={'n':int(len(S))}
    sel={'pooled':np.ones(len(td),bool)} if typ is None else {'pooled':np.ones(len(td),bool),'convective':typ=='convective','stratiform':typ=='stratiform'}
    dr={k:[] for k in sel}
    est={k:c.rate(td[m],p[m],edges=E)[0] for k,m in sel.items()}
    for _ in range(200):
        i=c._draw(b,g);e=c.edges_of(td[i])
        for k,m in sel.items():
            j=i[m[i]];dr[k].append(c.rate(td[j],p[j],edges=e)[0])
    for k in sel: out[k]=dict(rate=float(est[k]),ci95=c.ci(dr[k],False))
    if typ is not None: out['Q2']=c.q2(td,p,typ)
    return reg,cls,out

def main():
    res={}
    with ProcessPoolExecutor(4,initializer=_init) as ex:
        for reg,cls,o in ex.map(job,[(r,k) for r in ('ES51','ES52') for k in ('all','rayos')]):
            res[f'{reg}|{cls}']=o;print(reg,cls,{k:(round(v['rate'],2),[round(x,2) for x in v['ci95']]) for k,v in o.items() if isinstance(v,dict) and 'rate' in v},
                                         'Q2',{k:round(v,2) for k,v in o['Q2'].items()} if o.get('Q2') else '',flush=True)
    (c.OUT/('anomalias_D11.json' if KEY=='station_month' else 'anomalias_D12_station.json')).write_text(json.dumps(res,indent=1,default=float),encoding='utf-8');print('ok')

if __name__=='__main__': main()
