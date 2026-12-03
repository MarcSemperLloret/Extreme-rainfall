"""D16: D15 paired classifier contrasts with seasonal control (exploratory).

centred  dewpoint anomaly / intensity ratio on station x calendar month, keys and statistics from the full table
         (as D11, keys with >= 100 wet intervals), then restricted to the D10 common sample
son      raw common sample restricted to September-November
Also: seasonal composition of each class under each classifier.
Plan: PLAN_D16_CONTROL_ESTACIONAL_20261024.md. Output: resultados/control_estacional_D16/

usage: python o_control_estacional.py [--replicates 1000]
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,hashlib,json,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
import f_clasificadores as f
import m_contraste_clasificadores as m

OUT=Path(__file__).resolve().parents[1]/'resultados/control_estacional_D16';_D={}
SEASON={12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'}

def build():
    T,_=f.build();F=c.load();F['key']=F.station.astype(str)+'|'+F.month.astype(str);g=F.groupby('key')
    n=g.p30.transform('size');F=F[n>=100];g=F.groupby('key')
    st=pd.DataFrame({'td_mean':g.td_prev3h.mean(),'p99':g.p30.quantile(.99)})
    T['key']=T.station.astype(str)+'|'+T.month.astype(str);T=T.join(st,on='key')
    T['tda']=T.td_prev3h-T.td_mean;T['pn']=T.p30/T.p99;T['season']=T.month.map(SEASON)
    return T

def _init(): _D['T']=build()

def job(args):
    reg,var,seed,nb=args;S=_D['T'];S=S[S.region==reg]
    if var=='centred': n0=len(S);S=S[S.tda.notna()&S.pn.notna()];td,p=S.tda.to_numpy(),S.pn.to_numpy()
    else: n0=len(S);S=S[S.season=='SON'];td,p=S.td_prev3h.to_numpy(),S.p30.to_numpy()
    S=S.reset_index(drop=True);lab={k:S[k].to_numpy() for k in m.CLS}
    est=m.stats(td,p,lab);g=np.random.default_rng(seed);b=c.DayBoot(S.day.values);reps=[]
    for _ in range(nb):
        i=c._draw(b,g);reps.append(m.stats(td[i],p[i],{k:v[i] for k,v in lab.items()}))
    return reg,var,dict(n=int(len(S)),n_common=int(n0),seed=seed,estimate=est,replicates=reps)

def composition(T):
    out={}
    for reg in ('ES51','ES52'):
        S=T[T.region==reg]
        for k in m.CLS:
            for t in ('convective','stratiform'):
                out[f'{reg}|{k}|{t}']=S[S[k]==t].season.value_counts(normalize=True).reindex(['DJF','MAM','JJA','SON']).fillna(0).round(3).to_dict()
    return out

def main():
    a=argparse.ArgumentParser();a.add_argument('--replicates',type=int,default=1000);a=a.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    jobs=[(r,'centred',20261224+100*j,a.replicates) for j,r in enumerate(m.REG)]+[(r,'son',20261324+100*j,a.replicates) for j,r in enumerate(m.REG)]
    T=build();res={'plan':'PLAN_D16_CONTROL_ESTACIONAL_20261024.md','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'table_sha256':hashlib.sha256(c.TAB.read_bytes()).hexdigest(),'season_composition':composition(T),'cells':{}}
    del T
    with ProcessPoolExecutor(4,initializer=_init) as ex:
        for reg,var,o in ex.map(job,jobs):
            key=f'{reg}|{var}';(OUT/f'replicas_{reg}_{var}.json').write_text(json.dumps(o['replicates'],default=float),encoding='utf-8')
            res['cells'][key]=dict(n=o['n'],n_common=o['n_common'],seed=o['seed'],replicates=len(o['replicates']),summary=m.summarise(o['estimate'],o['replicates']));print(key,'done',flush=True)
    target={'ES51':['stratiform'],'ES52':['convective','stratiform']};sign={'convective':1,'stratiform':-1};crit={}
    for reg,cls in target.items():
        ok=[]
        for t in cls:
            d=res['cells'][f'{reg}|centred']['summary'][f'radar-lightning|{t}'];lo,hi=d['ci95']
            ok.append(np.sign(d['estimate'])==sign[t] and (lo>0 if sign[t]>0 else hi<0))
        crit[reg]=bool(any(ok))
    res['criterion_survives']=crit
    (OUT/'results.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8')
    for k,v in res['cells'].items():
        s=v['summary'];print(k,v['n'],{x:(round(s[x]['estimate'],2),[round(y,2) for y in s[x]['ci95']]) for x in ('radar-lightning|convective','radar-lightning|stratiform','radar-lightning|reduction','lightning|reduction','radar|reduction')})
    print('criterion',crit)

if __name__=='__main__': main()
