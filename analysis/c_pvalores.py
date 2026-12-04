"""Exact bootstrap p-values and Holm correction for the pre-declared primary tests (protocol v2 'multiplicity').

Reruns the primary cells (P99, 30 min, all seasons) with 1000 day-bootstrap replicates, keeping the draws:
  H1  one-sided, pooled rate > both within-type rates: p = max over the two differences of P*(diff <= 0)
  H2  one-sided, logistic slope > 0:                   p = P*(slope <= 0)
  H3  equivalence (TOST) |rate - CC| < 2 for each type: p = max(P*(rate <= CC-2), P*(rate >= CC+2)), and the
      hypothesis 'both types' takes the max over types
P-values use the (b+1)/(B+1) convention. Holm at 5 % over the 6 primary tests (radar: H1-H3 x 2 regions); the
lightning replication is reported with the same p-values, Holm-adjusted within its own family of 6.
Same cell definitions and seeds family as c_escalado; intervals are not recalibrated (k = 1.00-1.02).

usage: python c_pvalores.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c

def pv(x,cond):
    x=np.asarray(x,float);x=x[np.isfinite(x)];return (int(cond(x).sum())+1)/(len(x)+1),len(x)

def job(args):
    reg,cls=args;T=c.load();S=c.period(T[T.region==reg],cls);o=c.primary(S,return_draws=True);d=o.pop('_draws')
    h1=[pv(d['H1_conv'],lambda x:x<=0),pv(d['H1_strat'],lambda x:x<=0)]
    h3={k:max(pv(d[k],lambda x,cc=o[k]['cc']:x<=cc-2)[0],pv(d[k],lambda x,cc=o[k]['cc']:x>=cc+2)[0]) for k in ('convective','stratiform')}
    return reg,cls,dict(H1=dict(p=max(h1[0][0],h1[1][0]),p_conv=h1[0][0],p_strat=h1[1][0],B=h1[0][1]),
                        H2=dict(p=pv(d['H2_slope'],lambda x:x<=0)[0]),
                        H3=dict(p=max(h3.values()),p_convective=h3['convective'],p_stratiform=h3['stratiform']),
                        rates={k:o[k]['rate'] for k in ('pooled','convective','stratiform')},ci={k:o[k]['ci95'] for k in ('pooled','convective','stratiform')})

def holm(ps,alpha=0.05):
    order=sorted(ps,key=ps.get);m=len(ps);rej={};stop=False;adj={};run=0
    for i,k in enumerate(order):
        run=max(run,min(1,(m-i)*ps[k]));adj[k]=run
        if not stop and ps[k]<=alpha/(m-i): rej[k]=True
        else: stop=True;rej[k]=False
    return rej,adj

def main():
    ctl=json.loads((c.OUT/'controles.json').read_text(encoding='utf-8'))
    if not ctl.get('all_passed'): raise SystemExit('controls not passed')
    res={}
    with ProcessPoolExecutor(4) as ex:
        for reg,cls,o in ex.map(job,[(r,k) for r in ('ES51','ES52') for k in ('radar','rayos')]): res[f'{reg}|{cls}']=o;print(reg,cls,'done',flush=True)
    out={'cells':res}
    for cls in ('radar','rayos'):
        ps={f'{r}|{h}':res[f'{r}|{cls}'][h]['p'] for r in ('ES51','ES52') for h in ('H1','H2','H3')}
        rej,adj=holm(ps);out[f'holm_{cls}']={k:dict(p=ps[k],p_holm=adj[k],rejected_null=rej[k]) for k in ps}
    (c.OUT/'pvalores.json').write_text(json.dumps(out,indent=1,default=float),encoding='utf-8');print(json.dumps({k:v for k,v in out.items() if k.startswith('holm')},indent=1))

if __name__=='__main__': main()
