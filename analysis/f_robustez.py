"""D9 robustness analyses (after the primary results; reported as robustness, not as tests).

espacial   : (1a) rates of station-normalised intensity (p30 / station P99) and (1b) dewpoint permuted within
             station x calendar month (100 permutations, point estimates only)
q2estacion : Q2 decomposition within each season, radar and lightning, 200 day-bootstrap replicates of the share
rayos      : lightning-classifier variants (radius 5/20 km, >= 2 flashes, ambiguous -> convective / stratiform)
sintetico  : synthetic test: two rain types that both scale at exactly CC, classified by a reflectivity-like
             rule and by a lightning-like rule with 15 % label error; 50 simulations
todo       : all of the above -> c_escalado/robustez.json

usage: python f_robustez.py todo
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys,warnings
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
warnings.filterwarnings('ignore')
CNT=c.R/'b_rayos/conteos_sens.parquet'

def boot_rate(td,p,days,nb=200,seed=0,edges=None):
    g=np.random.default_rng(seed);est=c.rate(td,p,edges=edges)[0];b=c.DayBoot(days);bs=[]
    for _ in range(nb):
        i=c._draw(b,g);bs.append(c.rate(td[i],p[i],edges=c.edges_of(td[i]) if edges is not None else None)[0])
    return dict(rate=float(est),ci95=c.ci(bs),n=int(len(td)))

# ------------------------------------------------------------------ 1 spatial confounding
def _esp(args):
    kind,reg,sub,seed=args;T=c.load();G=T[T.region==reg].copy()
    G['pn']=G.p30/G.groupby('station').p30.transform(lambda v:v.quantile(0.99))
    if kind=='norm':
        H=G if sub=='all' else G[G.season==sub]
        return args,boot_rate(H.td_prev3h.values,H.pn.values,H.day.values,seed=seed)
    if kind=='norm_type':
        cls,typ=sub.split('|');S=c.period(G,cls);td=S.td_prev3h.values;pn=S.pn.values;ty=S.type.values
        sel=np.ones(len(S),bool) if typ=='pooled' else ty==typ;g=np.random.default_rng(seed);bt=c.DayBoot(S.day.values);bs=[]
        est=c.rate(td[sel],pn[sel],edges=c.edges_of(td))[0]      # bins of the pooled sample, as in c_escalado.primary
        for _ in range(200):
            i=c._draw(bt,g);j=i[sel[i]];bs.append(c.rate(td[j],pn[j],edges=c.edges_of(td[i]))[0])
        return args,dict(rate=float(est),ci95=c.ci(bs),n=int(sel.sum()))
    g=np.random.default_rng(seed);td=G.td_prev3h.values.copy();key=(G.station.astype(str)+'|'+G.month.astype(str)).values;out=[]
    idx=pd.Series(np.arange(len(G))).groupby(key).indices
    for _ in range(100):
        t2=td.copy()
        for k,ix in idx.items(): t2[ix]=td[g.permutation(ix)]
        out.append(c.rate(t2,G.p30.values)[0])
    return args,dict(mean_rate=float(np.mean(out)),p2_5=float(np.percentile(out,2.5)),p97_5=float(np.percentile(out,97.5)),n=100)

# ------------------------------------------------------------------ 2 Q2 within season
def _q2s(args):
    reg,cls,se,seed=args;T=c.load();S=c.period(T[T.region==reg],cls);S=S[S.season==se]
    td=S.td_prev3h.values;p=S.p30.values;typ=S.type.values;est=c.q2(td,p,typ)
    if est is None: return args,None
    g=np.random.default_rng(seed);b=c.DayBoot(S.day.values);sh=[]
    for _ in range(200):
        i=c._draw(b,g);r=c.q2(td[i],p[i],typ[i]);sh.append(r['share_explained'] if r else np.nan)
    sh=np.array(sh,float);sh=sh[np.isfinite(sh)]
    est['share_ci95']=[float(np.percentile(sh,2.5)),float(np.percentile(sh,97.5))] if len(sh)>20 else [np.nan,np.nan]
    E=c.edges_of(td);est['rates']={k:c.rate(td[typ==k],p[typ==k],edges=E)[0] for k in ('convective','stratiform')}
    est['rates']['pooled']=c.rate(td,p,edges=E)[0];est['n']=int(len(td));return args,est

# ------------------------------------------------------------------ 3 lightning classifier variants
VARIANTS={'main_10km':dict(col='n10',k=1),'radius_5km':dict(col='n5',k=1),'radius_20km':dict(col='n20',k=1),
          'two_flashes':dict(col='n10',k=2),'ambiguous_as_convective':dict(col='n10',k=1,amb='convective'),
          'ambiguous_as_stratiform':dict(col='n10',k=1,amb='stratiform')}
def _ray(args):
    reg,var,seed=args;v=VARIANTS[var];T=c.load();G=T[(T.region==reg)&(T.bin_start>='2024-07-04')&(T.bin_start<'2026-10-16')]
    C=pd.read_parquet(CNT);C['station']=C.station.astype(str);G=G.merge(C,on=['net','station','bin_start'],how='inner')
    typ=np.where(G[v['col']]>=v['k'],'convective',np.where(G.n30w==0,'stratiform','ambiguous'))
    if 'amb' in v: typ=np.where(typ=='ambiguous',v['amb'],typ)
    td=G.td_prev3h.values;p=G.p30.values;days=G.day.values;E=c.edges_of(td);g=np.random.default_rng(seed);b=c.DayBoot(days)
    est={k:c.rate(td[m],p[m],edges=E)[0] for k,m in (('pooled',np.ones(len(td),bool)),('convective',typ=='convective'),('stratiform',typ=='stratiform'))}
    dr={k:[] for k in ('pooled','convective','stratiform','H1_conv')}
    for _ in range(200):
        i=c._draw(b,g);e=c.edges_of(td[i]);pr=c.rate(td[i],p[i],edges=e)[0];cv=i[typ[i]=='convective'];st=i[typ[i]=='stratiform']
        rc=c.rate(td[cv],p[cv],edges=e)[0];dr['pooled'].append(pr);dr['convective'].append(rc);dr['stratiform'].append(c.rate(td[st],p[st],edges=e)[0]);dr['H1_conv'].append(pr-rc)
    q=c.q2(td,p,typ)
    return args,dict(shares={k:float(np.mean(typ==k)) for k in ('convective','ambiguous','stratiform')},
                     **{k:dict(rate=float(est[k]),ci95=c.ci(dr[k])) for k in ('pooled','convective','stratiform')},
                     H1_conv=dict(diff=float(est['pooled']-est['convective']),ci95=c.ci(dr['H1_conv'])),Q2_share=q['share_explained'] if q else None)

# ------------------------------------------------------------------ 4 synthetic circularity test
def _calib(reg='ES52'):
    T=c.load();S=c.period(T[T.region==reg],'rayos');S=S[S.type.isin(['convective','stratiform'])]
    from sklearn.linear_model import LogisticRegression
    lr=LogisticRegression(C=1e6).fit(S.td_prev3h.values.reshape(-1,1),(S.type=='convective').astype(int))
    td0=float(np.median(S.td_prev3h));par={}
    for k in ('convective','stratiform'):
        m=S[S.type==k];lp=np.log(m.p30.values)-np.log(1.07)*(m.td_prev3h.values-td0)   # remove an exact-CC trend
        par[k]=(float(lp.mean()),float(lp.std()))
    return dict(a=float(lr.intercept_[0]),b=float(lr.coef_[0,0]),td0=td0,par=par,td=S.td_prev3h.values)

def _sim(args):
    seed,cal=args;g=np.random.default_rng(seed);N=400000
    td=g.choice(cal['td'],N);pc=1/(1+np.exp(-(cal['a']+cal['b']*td)));conv=g.random(N)<pc
    mu=np.where(conv,cal['par']['convective'][0],cal['par']['stratiform'][0]);sd=np.where(conv,cal['par']['convective'][1],cal['par']['stratiform'][1])
    p=np.exp(mu+np.log(1.07)*(td-cal['td0'])+sd*g.standard_normal(N))   # no wet-threshold truncation (D9 addendum)
    true=np.where(conv,'convective','stratiform')
    R=2*p*np.exp(np.log(2)+0.5*g.standard_normal(len(p)))                # peak rate (mm/h): mean rate x lognormal peak factor
    dbz=10*np.log10(200*R**1.6)+3*g.standard_normal(len(p))
    radar=np.where(dbz>=45,'convective',np.where(dbz<35,'stratiform','ambiguous'))
    u=g.random(len(p))
    light=np.where(conv,np.where(u<0.15,'stratiform','convective'),np.where(u<0.02,'convective','stratiform'))   # missed 15 %, false 2 %
    lsym=np.where(u<0.15,np.where(conv,'stratiform','convective'),true)                                       # symmetric 15 % (worst case)
    E=c.edges_of(td);out={'pooled':c.rate(td,p,edges=E)[0]}
    for name,lab in (('true',true),('radar',radar),('lightning',light),('lightning_symmetric',lsym)):
        for k in ('convective','stratiform'): out[f'{name}|{k}']=c.rate(td[lab==k],p[lab==k],edges=E)[0]
        q=c.q2(td,p,lab);out[f'{name}|Q2_share']=q['share_explained'] if q else np.nan
    return out

def sintetico():
    cal=_calib();cal2={k:v for k,v in cal.items() if k!='td'}
    with ProcessPoolExecutor(6) as ex: sims=list(ex.map(_sim,[(s,cal) for s in range(50)]))
    keys=sims[0].keys();return dict(calibration=cal2,results={k:dict(mean=float(np.nanmean([s[k] for s in sims])),p2_5=float(np.nanpercentile([s[k] for s in sims],2.5)),p97_5=float(np.nanpercentile([s[k] for s in sims],97.5))) for k in keys},n_sim=len(sims))

def todo():
    ctl=json.loads((c.OUT/'controles.json').read_text(encoding='utf-8'))
    if not ctl.get('all_passed'): raise SystemExit('controls not passed')
    res={'espacial':{},'q2_estacion':{},'rayos_variantes':{}}
    jobs=[('esp',(k,r,s,100+i)) for i,(k,r,s) in enumerate([(k,r,s) for r in ('ES51','ES52') for k,s in [('norm','all'),('norm','MAM'),('norm','JJA'),('norm','SON'),('norm','DJF'),('perm','station_month')]+[('norm_type',f'{cl}|{t}') for cl in ('radar','rayos') for t in ('pooled','convective','stratiform')]])]
    jobs+=[('q2s',(r,cl,se,300+i)) for i,(r,cl,se) in enumerate([(r,cl,se) for r in ('ES51','ES52') for cl in ('radar','rayos') for se in ('MAM','JJA','SON','DJF')])]
    jobs+=[('ray',(r,v,500+i)) for i,(r,v) in enumerate([(r,v) for r in ('ES51','ES52') for v in VARIANTS])]
    F={'esp':_esp,'q2s':_q2s,'ray':_ray}
    with ProcessPoolExecutor(6) as ex:
        futs=[(k,ex.submit(F[k],a)) for k,a in jobs]
        for k,f in futs:
            try: a,o=f.result()
            except Exception as e: print('ERROR',k,e,flush=True);continue
            key='|'.join(str(x) for x in a[:-1]);res[{'esp':'espacial','q2s':'q2_estacion','ray':'rayos_variantes'}[k]][key]=o;print(k,key,'done',flush=True)
    res['sintetico']=sintetico();print('sintetico done',flush=True)
    (c.OUT/'robustez.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8');print('ok')

def solo_norm_type():
    import json as _j;R=_j.loads((c.OUT/'robustez.json').read_text(encoding='utf-8'))
    jobs=[('norm_type',r,f'{cl}|{t}',700+i) for i,(r,cl,t) in enumerate([(r,cl,t) for r in ('ES51','ES52') for cl in ('radar','rayos') for t in ('pooled','convective','stratiform')])]
    with ProcessPoolExecutor(6) as ex:
        for a,o in ex.map(_esp,jobs): R['espacial']['|'.join(str(x) for x in a[:-1])]=o;print(a,round(o['rate'],2),[round(x,2) for x in o['ci95']],flush=True)
    (c.OUT/'robustez.json').write_text(_j.dumps(R,indent=1,default=float),encoding='utf-8');print('ok')

if __name__=='__main__':
    {'todo':todo,'norm_type':solo_norm_type}[sys.argv[1]]()
