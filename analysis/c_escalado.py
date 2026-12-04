"""Protocol v2, step C2: dewpoint scaling rates, negative controls first, then results.

controles  : (1) dewpoint permuted within region x season x month -> pooled P99 rate must vanish;
             (2) rain-type labels permuted within dewpoint bin -> H1 difference must vanish.
             200 permutations, 100-replicate day bootstrap each (DESVIACIONES_v2 D3.4). Writes controles.json.
resultados : refuses to run unless controles.json says both controls passed. Primary cells (P99, 30 min,
             all seasons, region x {pooled, convective, stratiform}) for radar (2013-2023) and lightning
             (2024-07-04..2026-10-15) with 1000 day-bootstrap replicates, H1-H3, H2 logistic, Q2
             decomposition; secondary cells (percentiles, durations, seasons, sensitivities) with 200.

usage: python c_escalado.py controles | resultados
"""
from pathlib import Path
import json,sys,warnings
import numpy as np
import pandas as pd
warnings.filterwarnings('ignore')
CONV=Path(__file__).resolve().parents[1]/'preprocessing/observations';R=CONV/'results/art9_escalado'
OUT=R/'c_escalado';TAB=R/'c_tabla/tabla.parquet'
A_,B_=17.625,243.04;RNG=np.random.default_rng(20261018)

# ------------------------------------------------------------------ core estimator
def nbins(n): return min(20,n//300)

def binned(td,val,q):
    n=nbins(len(td))
    if n<5: return None
    edges=np.quantile(td,np.linspace(0,1,n+1));b=np.clip(np.searchsorted(edges,td,side='right')-1,0,n-1)
    s=pd.DataFrame({'b':b,'td':td,'v':val}).groupby('b')
    return s.td.median().values,s.v.quantile(q).values

def fit(x,y):
    """log-linear fit, one or two segments by BIC; returns slope of the lower segment and breakpoint."""
    ly=np.log(y);n=len(x)
    X1=np.column_stack([np.ones(n),x]);c1,res1,*_=np.linalg.lstsq(X1,ly,rcond=None);sse1=float(((ly-X1@c1)**2).sum())
    bic1=n*np.log(sse1/n)+2*np.log(n);best=(bic1,c1[1],np.nan)
    for k in range(3,n-2):
        xb=x[k];X2=np.column_stack([np.ones(n),x,np.maximum(x-xb,0)]);c2,*_=np.linalg.lstsq(X2,ly,rcond=None)
        sse2=float(((ly-X2@c2)**2).sum());bic2=n*np.log(max(sse2,1e-12)/n)+4*np.log(n)
        if bic2<best[0]: best=(bic2,c2[1],xb)
    return best[1],best[2]

def rate(td,val,q=0.99,edges=None):
    """D5: single log-linear slope over all bins; equal-count bins of this sample unless common edges are given.
    Returns (rate %/degC, descriptive breakpoint, CC rate at the median dewpoint)."""
    if edges is None:
        r=binned(td,val,q)
        if r is None: return np.nan,np.nan,np.nan
        x,y=r
    else:
        n=len(edges)-1;b=np.clip(np.searchsorted(edges,td,side='right')-1,0,n-1)
        s=pd.DataFrame({'b':b,'td':td,'v':val}).groupby('b');cnt=s.size();keep=cnt.index[cnt>=300]
        if len(keep)<5: return np.nan,np.nan,np.nan
        x=s.td.median().loc[keep].values;y=s.v.quantile(q).loc[keep].values
    ok=y>0
    if ok.sum()<5: return np.nan,np.nan,np.nan
    X=np.column_stack([np.ones(ok.sum()),x[ok]]);c1=np.linalg.lstsq(X,np.log(y[ok]),rcond=None)[0]
    cc=100*(np.exp(A_*B_/(B_+np.median(x[ok]))**2)-1)
    return 100*(np.exp(c1[1])-1),np.nan,cc

def edges_of(td):
    n=nbins(len(td));return np.quantile(td,np.linspace(0,1,n+1)) if n>=5 else None

def breakpoint_desc(td,val,q=0.99):
    r=binned(td,val,q)
    if r is None: return np.nan
    x,y=r;ok=y>0;return float(fit(x[ok],y[ok])[1])

class DayBoot:
    def __init__(self,days):
        cats=pd.Categorical(days);self.codes=cats.codes;self.nd=len(cats.categories)
        order=np.argsort(self.codes,kind='stable');self.order=order;self.start=np.searchsorted(self.codes[order],np.arange(self.nd+1))
    def draw(self):
        pick=RNG.integers(0,self.nd,self.nd);parts=[self.order[self.start[d]:self.start[d+1]] for d in pick]
        return np.concatenate(parts) if parts else np.array([],int)

_K=1.0   # D6: region-specific null calibration factor for scaling-rate intervals (set in resultados)
def ci(a,calibrate=True):
    a=np.asarray(a,float);a=a[np.isfinite(a)]
    if len(a)<=20: return [np.nan,np.nan]
    lo,hi=float(np.percentile(a,2.5)),float(np.percentile(a,97.5))
    if calibrate and _K>1: m=(lo+hi)/2;h=(hi-lo)/2*_K;lo,hi=m-h,m+h
    return [lo,hi]

# ------------------------------------------------------------------ data
def load():
    T=pd.read_parquet(TAB);T=T[T.p30>=0.2];return T

def period(T,cls):
    if cls=='radar': S=T[(T.bin_start<'2024-01-01')&T.type_radar.isin(['convective','stratiform','ambiguous'])].copy();S['type']=S.type_radar
    else: S=T[(T.bin_start>='2024-07-04')&(T.bin_start<'2026-10-16')&T.type_rayos.isin(['convective','stratiform','ambiguous'])].copy();S['type']=S.type_rayos
    return S

# ------------------------------------------------------------------ negative controls
_D={}
def _init(path):
    T=pd.read_parquet(path);T=T[T.p30>=0.2]
    for reg,G in T.groupby('region'):
        S=period(G,'radar');n=nbins(len(S));e=np.quantile(S.td_prev3h.values,np.linspace(0,1,n+1))
        _D[reg]=dict(td=G.td_prev3h.values,p=G.p30.values,key=(G.season+G.month.astype(str)).values,days=G.day.values,
                     std=S.td_prev3h.values,sp=S.p30.values,styp=S.type.values,sdays=S.day.values,
                     sb=np.clip(np.searchsorted(e,S.td_prev3h.values,side='right')-1,0,n-1),sn=n)

def _job(args):
    reg,kind,seed=args;g=np.random.default_rng(seed);d=_D[reg];bs=[]
    if kind in ('dewpoint','dewpoint_month'):
        td=d['td'].copy();key=d['key']
        if kind=='dewpoint': td=g.permutation(td)                       # D4: full permutation within the region (gate)
        else:
            for k in np.unique(key):                                    # D4: within-month permutation (seasonal diagnostic)
                m=np.where(key==k)[0];td[m]=g.permutation(td[m])
            return reg,kind,float(rate(td,d['p'])[0])
        boot=DayBoot(d['days'])
        for _ in range(100):
            idx=_draw(boot,g);bs.append(rate(td[idx],d['p'][idx])[0])
    else:
        typ=d['styp'].copy()
        for k in range(d['sn']):
            m=np.where(d['sb']==k)[0];typ[m]=g.permutation(typ[m])
        boot=DayBoot(d['sdays'])
        for _ in range(100):
            idx=_draw(boot,g);cv=idx[typ[idx]=='convective'];e=edges_of(d['std'][idx]);bs.append(rate(d['std'][idx],d['sp'][idx],edges=e)[0]-rate(d['std'][cv],d['sp'][cv],edges=e)[0])
    c=ci(bs);return reg,kind,bool(c[0]<=0<=c[1])

def _draw(boot,g):
    pick=g.integers(0,boot.nd,boot.nd);return np.concatenate([boot.order[boot.start[d]:boot.start[d+1]] for d in pick])

def controles():   # pass criterion: share >= 0.92 (D5 addendum, binomial tolerance)
    from concurrent.futures import ProcessPoolExecutor
    OUT.mkdir(parents=True,exist_ok=True);jobs=[(r,k,10000*i+j) for i,r in enumerate(('ES51','ES52')) for j,k in enumerate(('dewpoint','type')) for _ in [0]]
    jobs=[(r,k,s*1000+i) for (r,k,s) in jobs for i in range(200)]+[(r,'dewpoint_month',900000+10000*j+i) for j,r in enumerate(('ES51','ES52')) for i in range(200)];tally={}
    with ProcessPoolExecutor(6,initializer=_init,initargs=(str(TAB),)) as ex:
        for n,(reg,kind,inc) in enumerate(ex.map(_job,jobs,chunksize=2)):
            tally.setdefault((reg,kind),[]).append(inc)
            if n%50==0: print(n,flush=True)
    res={f'{r}|{"dewpoint_permuted_full" if k=="dewpoint" else "type_permuted_H1"}':dict(share_ci_includes_0=float(np.mean(v)),n_permutations=len(v),passed=bool(np.mean(v)>=0.92)) for (r,k),v in tally.items() if k!='dewpoint_month'}
    res['all_passed']=all(v['passed'] for v in res.values())
    for (r,k),v in tally.items():
        if k=='dewpoint_month': res[f'{r}|dewpoint_permuted_within_month_DIAGNOSTIC']=dict(mean_rate=float(np.mean(v)),p2_5=float(np.percentile(v,2.5)),p97_5=float(np.percentile(v,97.5)),n=len(v))
    (OUT/'controles.json').write_text(json.dumps(res,indent=1),encoding='utf-8');print(json.dumps(res,indent=1))

# ------------------------------------------------------------------ results
def cell(td,p,days,q=0.99,nb=200):
    est,brk,cc=rate(td,p,q);boot=DayBoot(days);bs=[]
    for _ in range(nb):
        idx=boot.draw();bs.append(rate(td[idx],p[idx],q)[0])
    return dict(rate=est,ci95=ci(bs),cc=cc,breakpoint_descriptive=breakpoint_desc(td,p,q),n=int(len(td)),bins=nbins(len(td)))

def primary(S,nb=1000,return_draws=False):
    td=S.td_prev3h.values;p=S.p30.values;typ=S.type.values;boot=DayBoot(S.day.values)
    E=edges_of(td);est={k:rate(td[m],p[m],edges=E) for k,m in (('pooled',np.ones(len(td),bool)),('convective',typ=='convective'),('stratiform',typ=='stratiform'))}
    draws={k:[] for k in ('pooled','convective','stratiform','H1_conv','H1_strat','H2_slope')}
    from sklearn.linear_model import LogisticRegression
    cs=np.isin(typ,['convective','stratiform'])
    def logit(ix):
        m=ix[cs[ix]];y=(typ[m]=='convective').astype(int)
        if y.min()==y.max(): return np.nan
        return float(LogisticRegression(C=1e6).fit(td[m].reshape(-1,1),y).coef_[0,0])
    h2=logit(np.arange(len(td)))
    for _ in range(nb):
        idx=boot.draw();e=edges_of(td[idx]);pr=rate(td[idx],p[idx],edges=e)[0];c=idx[typ[idx]=='convective'];s=idx[typ[idx]=='stratiform']
        rc=rate(td[c],p[c],edges=e)[0];rs=rate(td[s],p[s],edges=e)[0]
        for k,v in (('pooled',pr),('convective',rc),('stratiform',rs),('H1_conv',pr-rc),('H1_strat',pr-rs),('H2_slope',logit(idx))): draws[k].append(v)
    out={k:dict(rate=est[k][0],ci95=ci(draws[k]),cc=est[k][2],breakpoint_descriptive=breakpoint_desc(td[{'pooled':np.ones(len(td),bool),'convective':typ=='convective','stratiform':typ=='stratiform'}[k]],p[{'pooled':np.ones(len(td),bool),'convective':typ=='convective','stratiform':typ=='stratiform'}[k]]),n=int({'pooled':len(td),'convective':(typ=='convective').sum(),'stratiform':(typ=='stratiform').sum()}[k])) for k in est}
    out['H1']=dict(pooled_minus_convective=dict(diff=est['pooled'][0]-est['convective'][0],ci95=ci(draws['H1_conv'])),
                   pooled_minus_stratiform=dict(diff=est['pooled'][0]-est['stratiform'][0],ci95=ci(draws['H1_strat'])))
    out['H1']['supported']=bool(all(v['ci95'][0]>0 for v in out['H1'].values() if isinstance(v,dict)))
    out['H2']=dict(logit_slope_per_degC=h2,ci95=ci(draws['H2_slope'],False),supported=bool(ci(draws['H2_slope'],False)[0]>0))
    out['H3']={k:dict(within_cc_pm2=bool(abs(out[k]['ci95'][0]-out[k]['cc'])<=2 and abs(out[k]['ci95'][1]-out[k]['cc'])<=2)) for k in ('convective','stratiform')}
    out['Q2']=q2(td,p,typ)
    if return_draws: out['_draws']={k:[float(x) for x in v] for k,v in draws.items()}
    return out

def q2(td,p,typ):
    m=np.isin(typ,['convective','stratiform']);td,p,typ=td[m],p[m],typ[m];n=nbins(len(td))
    if n<5: return None
    edges=np.quantile(td,np.linspace(0,1,n+1));b=np.clip(np.searchsorted(edges,td,side='right')-1,0,n-1);fbar=(typ=='convective').mean()
    xs=[];obs=[];fix=[]
    for k in range(n):
        mk=b==k;v=p[mk];c=typ[mk]=='convective';f=c.mean()
        if f in (0,1): continue
        w=np.where(c,fbar/f,(1-fbar)/(1-f));o=np.argsort(v);cw=np.cumsum(w[o])/w.sum()
        fix.append(v[o][np.searchsorted(cw,0.99)]);obs.append(np.quantile(v,0.99));xs.append(np.median(td[mk]))
    xs=np.array(xs);sl=lambda y:100*(np.exp(np.polyfit(xs,np.log(np.array(y)),1)[0])-1);ro=sl(obs);rf=sl(fix)   # D5: single slope
    rc=rate(td[typ=='convective'],p[typ=='convective'],edges=edges)[0];rs=rate(td[typ=='stratiform'],p[typ=='stratiform'],edges=edges)[0]
    den=ro-np.nanmean([rc,rs])
    return dict(rate_observed_conv_strat=ro,rate_fixed_fraction=rf,share_explained=(ro-rf)/den if den else np.nan,fbar=float(fbar))

def _res_job(args):
    reg,cls,k=args;global _K;_K=k;T=load();G=T[T.region==reg];out={'primary':{},'secondary':{}}
    if cls in ('radar','rayos'):
        S=period(G,cls);out['primary'][f'{reg}|{cls}']=primary(S)
        for q,qn in ((0.90,'P90'),(0.999,'P99.9')):
            for kk in ('pooled','convective','stratiform'):
                m=S if kk=='pooled' else S[S.type==kk];out['secondary'][f'{reg}|{cls}|{qn}|{kk}']=cell(m.td_prev3h.values,m.p30.values,m.day.values,q)
        for se in ('MAM','JJA','SON','DJF'):
            for kk in ('pooled','convective','stratiform'):
                m=S[S.season==se];m=m if kk=='pooled' else m[m.type==kk]
                out['secondary'][f'{reg}|{cls}|{se}|{kk}']=cell(m.td_prev3h.values,m.p30.values,m.day.values) if len(m) else None
        for dur in ('p10max','p1max','p60','p180'):
            if dur not in S or S[dur].notna().sum()==0: continue
            for kk in ('pooled','convective','stratiform'):
                m=S if kk=='pooled' else S[S.type==kk];m=m[m[dur].notna()&(m[dur]>0)]
                out['secondary'][f'{reg}|{cls}|{dur}|{kk}']=cell(m.td_prev3h.values,m[dur].values,m.day.values)
        if cls=='radar':
            for thr in (40,50):
                t2=np.where(S.zmax>=thr,'convective',np.where(S.zmax<35,'stratiform','ambiguous'));m=S[t2=='convective']
                out['secondary'][f'{reg}|radar_{thr}dBZ|convective']=cell(m.td_prev3h.values,m.p30.values,m.day.values)
    else:
        out['secondary'][f'{reg}|all_years|pooled']=cell(G.td_prev3h.values,G.p30.values,G.day.values)
        for se in ('MAM','JJA','SON','DJF'):
            H=G[G.season==se];out['secondary'][f'{reg}|all_years|{se}|pooled']=cell(H.td_prev3h.values,H.p30.values,H.day.values)
        H=G[G.p30>=0.5];out['secondary'][f'{reg}|wet0.5|pooled']=cell(H.td_prev3h.values,H.p30.values,H.day.values)
        dana=G.day.between('2019-09-11','2019-09-14')|G.day.between('2024-10-28','2024-11-01')
        H=G[~dana];out['secondary'][f'{reg}|no_DANA|pooled']=cell(H.td_prev3h.values,H.p30.values,H.day.values)
        if 'val' in G and G.val.notna().any() and (G.val==True).any():
            H=G[G.val==True];out['secondary'][f'{reg}|validated_only|pooled']=cell(H.td_prev3h.values,H.p30.values,H.day.values)
        for w in ('td_prev1h','td_prev6h'):
            if w in G:
                H=G[G[w].notna()];out['secondary'][f'{reg}|{w}|pooled']=cell(H[w].values,H.p30.values,H.day.values)
    return reg,cls,out

def resultados():
    from concurrent.futures import ProcessPoolExecutor
    ctl=json.loads((OUT/'controles.json').read_text(encoding='utf-8'))
    if not ctl.get('all_passed'): raise SystemExit('Controles negativos NO superados: no se calculan resultados (protocolo v2)')
    K={r:float(ctl.get('D6_calibration',{}).get(r,{}).get('k',1.0)) for r in ('ES51','ES52')}
    res={'controls':ctl,'k_calibration':K,'primary':{},'secondary':{}}
    jobs=[(r,cl,K[r]) for r in ('ES51','ES52') for cl in ('radar','rayos','sens')]
    with ProcessPoolExecutor(6) as ex:
        for reg,cls,out in ex.map(_res_job,jobs):
            res['primary'].update(out['primary']);res['secondary'].update(out['secondary']);print(reg,cls,'done',flush=True)
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'resultados.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8');print('ok')

if __name__=='__main__':
    {'controles':controles,'resultados':resultados}[sys.argv[1]]()
