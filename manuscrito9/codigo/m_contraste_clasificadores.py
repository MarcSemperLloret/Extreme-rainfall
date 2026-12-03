"""D15: paired bootstrap contrasts between rain-type classifiers on the D10 common sample (exploratory).

Same sample, labels and estimator as f_clasificadores (D10). Every replicate draws one set of days (or 7-day
calendar blocks) and evaluates all four classifiers on it, so classifier differences are paired.
Primary family (Holm, 4 tests): radar - lightning, convective and stratiform, ES51 and ES52.
Plan: PLAN_D15_CONTRASTE_CLASIFICADORES_20261024.md. Output: resultados/contraste_clasificadores_D15/

usage: python m_contraste_clasificadores.py [--replicates 1000] [--workers 4]
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,hashlib,json,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
import f_clasificadores as f

OUT=Path(__file__).resolve().parents[1]/'resultados/contraste_clasificadores_D15'
CLS=('lightning','lightning_px','radar','combined');REG=('ES51','ES52');_D={}

def stats(td,p,lab):
    """class rates on pooled edges (as D10) and mixture components (c.q2) for every classifier."""
    E=c.edges_of(td);o={'pooled':c.rate(td,p,edges=E)[0]}
    for k in CLS:
        t=lab[k];o[f'{k}|convective']=c.rate(td[t=='convective'],p[t=='convective'],edges=E)[0]
        o[f'{k}|stratiform']=c.rate(td[t=='stratiform'],p[t=='stratiform'],edges=E)[0]
        q=c.q2(td,p,t) or {}
        o[f'{k}|observed']=q.get('rate_observed_conv_strat',np.nan);o[f'{k}|fixed']=q.get('rate_fixed_fraction',np.nan)
        o[f'{k}|reduction']=o[f'{k}|observed']-o[f'{k}|fixed']
    for k in CLS[1:]:
        for s in ('convective','stratiform','reduction'): o[f'{k}-lightning|{s}']=o[f'{k}|{s}']-o[f'lightning|{s}']
        o[f'{k}-lightning|gap']=(o[f'{k}|convective']-o[f'{k}|stratiform'])-(o['lightning|convective']-o['lightning|stratiform'])
    return o

def blocks(S,length):
    start,end=pd.Timestamp('2024-07-04'),pd.Timestamp('2026-10-16');n=(end-start).days
    code=((S.day-start).dt.days).to_numpy();order=np.argsort(code,kind='stable');bd=np.searchsorted(code[order],np.arange(n+1))
    parts=[order[bd[d]:bd[d+1]] for d in range(n)]
    def draw(g):
        st=g.integers(0,n-length+1,int(np.ceil(n/length)));days=(st[:,None]+np.arange(length)).reshape(-1)[:n]
        return np.concatenate([parts[d] for d in days])
    return draw

def _init():
    T,_=f.build();_D['T']=T

def job(args):
    reg,length,seed,nb=args;S=_D['T'];S=S[S.region==reg].reset_index(drop=True)
    td,p=S.td_prev3h.to_numpy(),S.p30.to_numpy();lab={k:S[k].to_numpy() for k in CLS}
    est=stats(td,p,lab);g=np.random.default_rng(seed)
    if length==1: b=c.DayBoot(S.day.values);draw=lambda: c._draw(b,g)
    else: d=blocks(S,length);draw=lambda: d(g)
    reps=[]
    for _ in range(nb):
        i=draw();reps.append(stats(td[i],p[i],{k:v[i] for k,v in lab.items()}))
    return reg,length,dict(n=int(len(S)),seed=seed,estimate=est,replicates=reps)

def summarise(est,reps):
    out={}
    for k,v in est.items():
        a=np.array([r[k] for r in reps],float);a=a[np.isfinite(a)]
        pv=min(1.0,max(2*min((a<=0).mean(),(a>0).mean()),1/(len(a)+1))) if '-lightning' in k else None
        out[k]=dict(estimate=float(v),ci95=c.ci(a,False),n_finite=int(len(a)),p_two_sided=pv)
    return out

def holm(ps):
    o=np.argsort(ps);m=len(ps);adj=np.empty(m);run=0
    for r,i in enumerate(o): run=max(run,(m-r)*ps[i]);adj[i]=min(1,run)
    return adj

def main():
    a=argparse.ArgumentParser();a.add_argument('--replicates',type=int,default=1000);a.add_argument('--workers',type=int,default=4);a=a.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    jobs=[(r,1,20261024+100*j,a.replicates) for j,r in enumerate(REG)]+[(r,7,20261124+100*j,a.replicates) for j,r in enumerate(REG)]
    res={'plan':'PLAN_D15_CONTRASTE_CLASIFICADORES_20261024.md','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'table_sha256':hashlib.sha256(c.TAB.read_bytes()).hexdigest(),'cells':{}}
    with ProcessPoolExecutor(min(a.workers,len(jobs)),initializer=_init) as ex:
        for reg,length,o in ex.map(job,jobs):
            key=f'{reg}|block{length}';(OUT/f'replicas_{reg}_block{length}.json').write_text(json.dumps(o['replicates'],default=float),encoding='utf-8')
            res['cells'][key]=dict(n=o['n'],seed=o['seed'],replicates=len(o['replicates']),summary=summarise(o['estimate'],o['replicates']));print(key,'done',flush=True)
    prim=[(r,s) for r in REG for s in ('convective','stratiform')]
    ps=np.array([res['cells'][f'{r}|block1']['summary'][f'radar-lightning|{s}']['p_two_sided'] for r,s in prim])
    res['primary_family']=[dict(region=r,cls=s,p=float(p),p_holm=float(h),
        diff=res['cells'][f'{r}|block1']['summary'][f'radar-lightning|{s}']['estimate'],
        ci95_day=res['cells'][f'{r}|block1']['summary'][f'radar-lightning|{s}']['ci95'],
        ci95_block7=res['cells'][f'{r}|block7']['summary'][f'radar-lightning|{s}']['ci95']) for (r,s),p,h in zip(prim,ps,holm(ps))]
    res['criterion']={r:any(x['p_holm']<0.05 and (x['ci95_block7'][0]>0 or x['ci95_block7'][1]<0) for x in res['primary_family'] if x['region']==r) for r in REG}
    (OUT/'results.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8')
    for x in res['primary_family']: print(x)
    print('criterion',res['criterion'])

if __name__=='__main__': main()
