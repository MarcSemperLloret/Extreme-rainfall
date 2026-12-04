"""D19: mixture reduction of each D17 rule on the population that every rule classifies unambiguously (exploratory).
Plan: PLAN_D19_MEZCLA_POBLACION_COMUN_20261025.md. Output: outputs/common-sample-mixture/results.json

usage: python w_mezcla_comun.py [--replicates 1000]
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,hashlib,json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
import r_clasificadores_publicados as r

OUT=Path(__file__).resolve().parents[1]/'outputs/common-sample-mixture';_D={}

def stats(td,p,lab):
    o={}
    for k in r.CLS:
        q=c.q2(td,p,lab[k]) or {};o[k]=q.get('rate_observed_conv_strat',np.nan)-q.get('rate_fixed_fraction',np.nan)
    a=np.array([o[k] for k in r.CLS]);o['range']=np.nanmax(a)-np.nanmin(a);return o

def _init(): _D['T']=r.build()

def job(args):
    reg,seed,nb=args;S=_D['T'];S=S[S.region==reg]
    keep=np.ones(len(S),bool)
    for k in r.CLS: keep&=(S[k]!='ambiguous').to_numpy()
    S=S[keep].reset_index(drop=True);td,p=S.td_prev3h.to_numpy(),S.p30.to_numpy();lab={k:S[k].to_numpy() for k in r.CLS}
    shares={k:float(np.mean(lab[k]=='convective')) for k in r.CLS}
    est=stats(td,p,lab);g=np.random.default_rng(seed);b=c.DayBoot(S.day.values);reps=[]
    for _ in range(nb):
        i=c._draw(b,g);reps.append(stats(td[i],p[i],{k:v[i] for k,v in lab.items()}))
    return reg,dict(n=int(len(S)),convective_share=shares,summary={k:dict(estimate=float(v),ci95=c.ci([x[k] for x in reps],False)) for k,v in est.items()})

def main():
    a=argparse.ArgumentParser();a.add_argument('--replicates',type=int,default=1000);a=a.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    D17=json.loads((Path(__file__).resolve().parents[1]/'outputs/published-rule-sensitivities/results.json').read_text(encoding='utf-8'))
    res={'plan':'PLAN_D19_MEZCLA_POBLACION_COMUN_20261025.md','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'cells':{}}
    with ProcessPoolExecutor(2,initializer=_init) as ex:
        for reg,o in ex.map(job,[(g,20261724+100*j,a.replicates) for j,g in enumerate(('ES51','ES52'))]):
            o['own_population']={k:D17['cells'][reg]['summary'][f'{k}|reduction']['estimate'] for k in r.CLS};res['cells'][reg]=o
    res['criterion']={reg:('inconclusive' if v['n']<30000 else bool(v['summary']['range']['ci95'][0]>1)) for reg,v in res['cells'].items()}
    (OUT/'results.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8')
    for reg,v in res['cells'].items():
        print(reg,'n',v['n'],'conv share',{k:round(x,2) for k,x in v['convective_share'].items()})
        for k,s in v['summary'].items(): print('  ',k,round(s['estimate'],2),[round(x,2) for x in s['ci95']],'own',round(v['own_population'].get(k,np.nan),2) if k in v['own_population'] else '')
    print(res['criterion'])

if __name__=='__main__': main()
