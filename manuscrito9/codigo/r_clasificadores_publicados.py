"""D17: published-type classifiers on the D10 common sample, raw and season-standardised within-type rates (exploratory).

Classifiers
  lightning   this article (10 km, +-10 min / none within 30 km, +-30 min)
  dasilva300  Da Silva and Haerter (2025)-type: flash within 5 km, +-10 min / none within 300 km, centred 180 min (truncated domain)
  dasilva100  same with 100 km (declared variant)
  molnar      Molnar et al. (2015)-type: events split by > 2 h dry; event convective if any flash within 30 km, +-30 min; binary
  radar       >= 45 dBZ / < 35 dBZ
Season-standardised rate: in each common dewpoint bin, class intervals are reweighted to the season shares of the pooled bin.
Plan: PLAN_D17_CLASIFICADORES_PUBLICADOS_20261024.md. Output: resultados/clasificadores_publicados_D17/

usage: python r_clasificadores_publicados.py [--replicates 1000]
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

OUT=Path(__file__).resolve().parents[1]/'resultados/clasificadores_publicados_D17';_D={}
CLS=('lightning','dasilva300','dasilva100','molnar','radar')
SEASON={12:0,1:0,2:0,3:1,4:1,5:1,6:2,7:2,8:2,9:3,10:3,11:3}

def molnar_labels():
    F=c.load();F=F[(F.bin_start>='2024-07-04')&(F.bin_start<'2026-10-16')].copy();F['station']=F.station.astype(str)
    F=F.sort_values(['net','station','bin_start'])
    gap=F.groupby(['net','station']).bin_start.diff()>pd.Timedelta(hours=2.5)
    first=F.groupby(['net','station']).cumcount()==0
    F['event']=(gap|first).cumsum()
    conv=F.groupby('event').flashes_30km.transform(lambda v:(v.fillna(0)>0).any())
    F['molnar']=np.where(conv,'convective','stratiform')
    return F[['net','station','bin_start','molnar','event']]

def build():
    T,_=f.build()
    S=pd.read_parquet(c.R/'b_rayos/conteos_sens.parquet',columns=['net','station','bin_start','n5']);S['station']=S.station.astype(str)
    L=pd.read_parquet(c.R/'b_rayos/conteos_lejanos.parquet');L['station']=L.station.astype(str)
    T=T.merge(S,on=['net','station','bin_start'],how='left').merge(L,on=['net','station','bin_start'],how='left').merge(molnar_labels(),on=['net','station','bin_start'],how='left')
    n5=T.n5.fillna(0).values
    lab=lambda conv,strat:np.where(conv,'convective',np.where(strat,'stratiform','ambiguous'))
    T['dasilva300']=lab(n5>0,T.n300w75.fillna(0).values==0);T['dasilva100']=lab(n5>0,T.n100w75.fillna(0).values==0)
    T['season_i']=T.month.map(SEASON).astype(int)
    return T

def wq(v,w,q):
    o=np.argsort(v);cw=np.cumsum(w[o]);return v[o][np.searchsorted(cw,q*cw[-1])]

def rate_std(td,p,sea,mask,E):
    """season-standardised class rate on pooled edges E."""
    n=len(E)-1;b=np.clip(np.searchsorted(E,td,side='right')-1,0,n-1);xs=[];ys=[]
    for k in range(n):
        inb=b==k;cl=inb&mask
        if cl.sum()<300: continue
        ref=np.bincount(sea[inb],minlength=4)/inb.sum();cs=np.bincount(sea[cl],minlength=4)/cl.sum()
        pres=cs>0;r=np.where(pres,ref,0);r=r/r.sum();w=(r/np.where(pres,cs,1))[sea[cl]]
        xs.append(np.median(td[cl]));ys.append(wq(p[cl],w,0.99))
    xs,ys=np.array(xs),np.array(ys)
    if len(xs)<5 or (ys<=0).any(): return np.nan
    return 100*(np.exp(np.polyfit(xs,np.log(ys),1)[0])-1)

def stats(td,p,sea,lab):
    E=c.edges_of(td);o={'pooled':c.rate(td,p,edges=E)[0]}
    for k in CLS:
        t=lab[k]
        for s in ('convective','stratiform'):
            mk=t==s;o[f'{k}|{s}']=c.rate(td[mk],p[mk],edges=E)[0];o[f'{k}|{s}|std']=rate_std(td,p,sea,mk,E)
        q=c.q2(td,p,t) or {};o[f'{k}|reduction']=q.get('rate_observed_conv_strat',np.nan)-q.get('rate_fixed_fraction',np.nan)
    for s in ('convective','stratiform'):
        for v,suf in (('raw',''),('std','|std')):
            a=np.array([o[f'{k}|{s}{suf}'] for k in CLS]);o[f'range|{s}|{v}']=np.nanmax(a)-np.nanmin(a)
        o[f'range|{s}|raw-std']=o[f'range|{s}|raw']-o[f'range|{s}|std']
    return o

def _init(): _D['T']=build()

def job(args):
    reg,seed,nb=args;S=_D['T'];S=S[S.region==reg].reset_index(drop=True)
    td,p,sea=S.td_prev3h.to_numpy(),S.p30.to_numpy(),S.season_i.to_numpy();lab={k:S[k].to_numpy() for k in CLS}
    shares={k:{s:float(np.mean(lab[k]==s)) for s in ('convective','ambiguous','stratiform')} for k in CLS}
    est=stats(td,p,sea,lab);g=np.random.default_rng(seed);b=c.DayBoot(S.day.values);reps=[]
    for _ in range(nb):
        i=c._draw(b,g);reps.append(stats(td[i],p[i],sea[i],{k:v[i] for k,v in lab.items()}))
    return reg,dict(n=int(len(S)),seed=seed,shares=shares,estimate=est,replicates=reps)

def summ(est,reps):
    out={}
    for k,v in est.items():
        a=np.array([r[k] for r in reps],float);a=a[np.isfinite(a)]
        out[k]=dict(estimate=float(v),ci95=c.ci(a,False),n_finite=int(len(a)),median=float(np.median(a)) if len(a) else np.nan)
    return out

def main():
    a=argparse.ArgumentParser();a.add_argument('--replicates',type=int,default=1000);a=a.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    jobs=[(r,20261424+100*j,a.replicates) for j,r in enumerate(m.REG)]
    res={'plan':'PLAN_D17_CLASIFICADORES_PUBLICADOS_20261024.md','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'table_sha256':hashlib.sha256(c.TAB.read_bytes()).hexdigest(),'cells':{}}
    with ProcessPoolExecutor(2,initializer=_init) as ex:
        for reg,o in ex.map(job,jobs):
            (OUT/f'replicas_{reg}.json').write_text(json.dumps(o['replicates'],default=float),encoding='utf-8')
            res['cells'][reg]=dict(n=o['n'],seed=o['seed'],shares=o['shares'],replicates=len(o['replicates']),summary=summ(o['estimate'],o['replicates']));print(reg,'done',flush=True)
    crit={}
    for reg in m.REG:
        s=res['cells'][reg]['summary']
        crit[reg]=dict(reproduces_spread=bool(s['range|convective|raw']['estimate']>3.5),
                       std_reduces_dependence=bool(s['range|convective|raw-std']['estimate']>0 and s['range|convective|raw-std']['ci95'][0]>0),
                       mixture_persists=bool(all(s[f'{k}|reduction']['ci95'][0]>0 for k in CLS)))
    res['criteria']=crit
    (OUT/'results.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8')
    for reg in m.REG:
        s=res['cells'][reg]['summary'];print(reg,res['cells'][reg]['shares'])
        for k in s: print('  ',k,round(s[k]['estimate'],2),[round(x,2) for x in s[k]['ci95']])
    print(crit)

if __name__=='__main__': main()
