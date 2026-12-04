"""D18: heavy rain without nearby lightning and its effect on rain-type scaling (exploratory).

extract  ERA5 (CAPE, total column water vapour, T500, freezing level interpolated in height between 850 and 500 hPa,
         hour at or before the interval start, nearest 0.25 deg point) and GridSat-B1 IR brightness temperature (nearest
         3-h image and pixel, 2024-2025 only) for every common-sample interval with p30 >= 5 mm
         -> outputs/heavy-rain-without-lightning/intensos.parquet
analyse  P1 frequency, P2 day/night, P3 physical traits, P4 effect on the no-lightning class slope (removal of convective-echo
         intervals vs p30-matched controls) and a three-component mixture decomposition
         -> outputs/heavy-rain-without-lightning/results.json
Plan: PLAN_D18_LLUVIA_SIN_RAYOS_20261024.md

usage: python v_lluvia_sin_rayos.py extract | analyse [--replicates 1000]
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,glob,hashlib,json,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
import f_clasificadores as f
import b_rayos as b

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/heavy-rain-without-lightning'
E5=c.CONV/'data/raw/valencia_2004_2025/era5';GS=c.CONV/'data/raw/gridsat_b1_medoc'
D14=ROOT/'outputs/lightning-availability/tabla_LI_con_disponibilidad.parquet'
SEASON={12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'};_D={}

def common():
    T,_=f.build()
    W=pd.read_parquet(b.OUT/'conteos_ventana30.parquet');W['station']=W.station.astype(str)
    T=T.merge(W,on=['net','station','bin_start'],how='left')
    A=pd.read_parquet(D14,columns=['net','station','bin_start','available','quality']);A['station']=A.station.astype(str)
    T=T.merge(A,on=['net','station','bin_start'],how='left')
    T['season']=T.month.map(SEASON);T['night']=~T.bin_start.dt.hour.between(8,19)
    return T

def stations():
    out=[]
    for net in ('xema','avamet'):
        s=pd.read_csv(b.A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon']);s['net']=net;out.append(s[['net','station','lat','lon']])
    return pd.concat(out)

def _era5_month(args):
    import xarray as xr
    ym,rows=args;R=pd.DataFrame(rows);out={}
    sf=glob.glob(str(E5/'superficie_mensual_grib'/f'*_{ym}_025deg.grib'));lf=glob.glob(str(E5/'niveles_mensual_grib'/f'*_{ym}*_025deg.grib'))
    if not sf or not lf: return []
    op=lambda fn,sn:xr.open_dataset(fn,engine='cfgrib',decode_timedelta=True,backend_kwargs=dict(indexpath='',filter_by_keys={'shortName':sn}))
    S={k:op(sf[0],k)[k] for k in ('cape','tcwv')}
    L={k:xr.concat([op(x,k)[k] for x in sorted(lf)],'time') for k in ('t','z')}
    tt=pd.DatetimeIndex(S['cape'].time.values);lt=pd.DatetimeIndex(L['t'].time.values)
    lat=S['cape'].latitude.values;lon=S['cape'].longitude.values;lev=list(L['t'].isobaricInhPa.values)
    i850,i500=lev.index(850.0),lev.index(500.0);res=[]
    for r in R.itertuples():
        h=pd.Timestamp(r.bin_start).floor('h');ii=int(np.abs(lat-r.lat).argmin());jj=int(np.abs(lon-r.lon).argmin())
        k=tt.get_indexer([h])[0];kl=lt.get_indexer([h])[0]
        if k<0 or kl<0: res.append((r.idx,np.nan,np.nan,np.nan,np.nan));continue
        cape=float(S['cape'].values[k,ii,jj]);tcwv=float(S['tcwv'].values[k,ii,jj])
        t8,t5=float(L['t'].values[kl,i850,ii,jj]),float(L['t'].values[kl,i500,ii,jj]);z8,z5=float(L['z'].values[kl,i850,ii,jj])/9.80665,float(L['z'].values[kl,i500,ii,jj])/9.80665
        fl=z8+(t8-273.15)/(t8-t5)*(z5-z8) if t8>273.15>t5 else np.nan
        res.append((r.idx,cape,tcwv,t5-273.15,fl))
    return res

def extract():
    OUT.mkdir(parents=True,exist_ok=True);T=common();H=T[T.p30>=5].copy().merge(stations(),on=['net','station'],how='left')
    H['idx']=np.arange(len(H));H['ym']=H.bin_start.dt.strftime('%Y%m')
    jobs=[(ym,g[['idx','bin_start','lat','lon']].to_dict('records')) for ym,g in H.groupby('ym')]
    with ProcessPoolExecutor(6) as ex: parts=[x for p in ex.map(_era5_month,jobs) for x in p]
    E=pd.DataFrame(parts,columns=['idx','cape','tcwv','t500','freezing_level_m']);H=H.merge(E,on='idx',how='left')
    tb=[]
    for r in H.itertuples():
        t=pd.Timestamp(r.bin_start)+pd.Timedelta(minutes=15);t3=(t+pd.Timedelta(minutes=90)).floor('3h')
        fn=GS/f'{t3:%Y}'/f'gridsat_{t3:%Y%m%d%H}.npz'
        if not fn.exists(): tb.append(np.nan);continue
        z=np.load(fn);ii=int(np.abs(z['lat']-r.lat).argmin());jj=int(np.abs(z['lon']-r.lon).argmin());tb.append(float(z['irwin_cdr'][ii,jj]))
    H['tb_ir']=tb;H.drop(columns=['ym']).to_parquet(OUT/'intensos.parquet',index=False)
    print(len(H),'intervals; ERA5 valid',int(H.cape.notna().sum()),'freezing level valid',int(H.freezing_level_m.notna().sum()),'GridSat valid',int(H.tb_ir.notna().sum()))

def episodes(H,reg):
    d=np.sort(H[(H.region==reg)&(H.p30>=5)].day.unique());ep=np.cumsum(np.r_[1,np.diff(d).astype('timedelta64[D]').astype(int)>1])
    return dict(zip(d,ep))

def epboot(H,fn,nb,seed):
    """statistic fn(H) and 95 % interval by resampling episodes."""
    g=np.random.default_rng(seed);eps=H.ep.unique();idx={e:np.flatnonzero(H.ep.values==e) for e in eps};est=fn(H);reps=[]
    for _ in range(nb):
        pick=g.choice(eps,len(eps));reps.append(fn(H.iloc[np.concatenate([idx[e] for e in pick])]))
    a=np.array(reps,float);a=a[np.isfinite(a)]
    return dict(estimate=float(est),ci95=[float(np.percentile(a,2.5)),float(np.percentile(a,97.5))] if len(a)>20 else [np.nan,np.nan])

def q3(td,p,cls):
    """three-component analogue of c.q2: P99 with all component fractions fixed at their overall means within common bins."""
    m=cls>=0;td,p,cls=td[m],p[m],cls[m];n=c.nbins(len(td))
    if n<5: return np.nan,np.nan
    e=np.quantile(td,np.linspace(0,1,n+1));bb=np.clip(np.searchsorted(e,td,side='right')-1,0,n-1);fbar=np.bincount(cls,minlength=3)/len(cls);xs=[];obs=[];fix=[]
    for k in range(n):
        mk=bb==k;v=p[mk];cc=cls[mk];fk=np.bincount(cc,minlength=3)/len(cc)
        if (fk==0).any(): continue
        w=(fbar/fk)[cc];o=np.argsort(v);cw=np.cumsum(w[o])/w.sum()
        fix.append(v[o][np.searchsorted(cw,0.99)]);obs.append(np.quantile(v,0.99));xs.append(np.median(td[mk]))
    if len(xs)<5: return np.nan,np.nan
    sl=lambda y:100*(np.exp(np.polyfit(np.array(xs),np.log(np.array(y)),1)[0])-1)
    return sl(obs),sl(fix)

def p4_stats(td,p,strat,conv,echo,ctrl):
    E=c.edges_of(td);r=lambda mk:c.rate(td[mk],p[mk],edges=E)[0]
    a=r(strat);bb=r(strat&~echo);cc=r(strat&~ctrl)
    q=c.q2(td,p,np.where(conv,'convective',np.where(strat,'stratiform','ambiguous'))) or {}
    cls3=np.where(conv,0,np.where(strat&echo,1,np.where(strat,2,-1)));o3,f3=q3(td,p,cls3)
    return {'strat_a':a,'strat_b_no_echo':bb,'strat_c_matched':cc,'effect_echo':a-bb,'effect_matched':a-cc,'echo_minus_matched':(a-bb)-(a-cc),
            'reduction_2':q.get('rate_observed_conv_strat',np.nan)-q.get('rate_fixed_fraction',np.nan),'reduction_3':o3-f3,'reduction_3_minus_2':(o3-f3)-(q.get('rate_observed_conv_strat',np.nan)-q.get('rate_fixed_fraction',np.nan))}

def matched_controls(td,p,strat,echo):
    """for every no-lightning interval with convective echo, the nearest-p30 unused no-lightning interval without echo in the same pooled dewpoint bin."""
    E=c.edges_of(td);n=len(E)-1;bb=np.clip(np.searchsorted(E,td,side='right')-1,0,n-1);ctrl=np.zeros(len(td),bool)
    for k in range(n):
        tgt=np.flatnonzero((bb==k)&strat&echo);cand=np.flatnonzero((bb==k)&strat&~echo)
        if not len(tgt) or not len(cand): continue
        cand=cand[np.argsort(p[cand])];cv=p[cand].copy();used=np.zeros(len(cand),bool)
        for t in tgt[np.argsort(-p[tgt])]:
            j=int(np.searchsorted(cv,p[t]));lo=j-1;hi=j
            while lo>=0 and used[lo]: lo-=1
            while hi<len(cv) and used[hi]: hi+=1
            opts=[x for x in (lo,hi) if 0<=x<len(cv)]
            if not opts: break
            best=min(opts,key=lambda x:abs(cv[x]-p[t]));used[best]=True;ctrl[cand[best]]=True
    return ctrl

def _init(): _D['T']=common()

def p4_job(args):
    reg,seed,nb=args;S=_D['T'];S=S[S.region==reg].reset_index(drop=True)
    td,p=S.td_prev3h.to_numpy(),S.p30.to_numpy();conv=(S.lightning=='convective').to_numpy();strat=(S.lightning=='stratiform').to_numpy();echo=(S.zmax6>=45).to_numpy()
    ctrl=matched_controls(td,p,strat,echo);est=p4_stats(td,p,strat,conv,echo,ctrl);g=np.random.default_rng(seed);bt=c.DayBoot(S.day.values);reps=[]
    for _ in range(nb):
        i=c._draw(bt,g);reps.append(p4_stats(td[i],p[i],strat[i],conv[i],echo[i],ctrl[i]))
    summ={k:dict(estimate=float(v),ci95=c.ci([r[k] for r in reps],False)) for k,v in est.items()}
    return reg,dict(n=int(len(S)),n_strat_echo=int((strat&echo).sum()),n_controls=int(ctrl.sum()),summary=summ)

def analyse(nb):
    H=pd.read_parquet(OUT/'intensos.parquet');res={'plan':'PLAN_D18_LLUVIA_SIN_RAYOS_20261024.md','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'P1':{},'P2':{},'P3':{}}
    for j,reg in enumerate(('ES51','ES52')):
        G=H[H.region==reg].copy();G['ep']=G.day.map(episodes(H,reg));seed=20261524+100*j
        for thr in (5,10,20):
            X=G[G.p30>=thr]
            for rad in (10,30,50):
                nl=X[f'n{rad}w30']==0
                res['P1'][f'{reg}|{thr}|{rad}|no_lightning']=dict(n=int(len(X)),**epboot(X,lambda d,r=rad:float((d[f'n{r}w30']==0).mean()),nb,seed))
                res['P1'][f'{reg}|{thr}|{rad}|echo_given_no_lightning']=dict(n=int(nl.sum()),**epboot(X[nl],lambda d:float((d.zmax6>=45).mean()),nb,seed+1))
            if thr==10:
                for se,Y in X.groupby('season'): res['P1'][f'{reg}|10|30|season|{se}']=dict(n=int(len(Y)),**epboot(Y,lambda d:float((d.n30w30==0).mean()),nb,seed+2))
                Q=X[X.quality==True];res['P1'][f'{reg}|10|30|screened']=dict(n=int(len(Q)),**epboot(Q,lambda d:float((d.n30w30==0).mean()),nb,seed+3))
                res['P2'][f'{reg}|day_minus_night']=dict(n_day=int((~X.night).sum()),n_night=int(X.night.sum()),**epboot(X,lambda d:float((d[~d.night].n30w30==0).mean()-(d[d.night].n30w30==0).mean()),nb,seed+4))
                Z=X[X.zmax6>=45];N=Z.n30w30==0;Ev=Z.n10w30>0
                for v in ('tb_ir','cape','tcwv','freezing_level_m','t500'):
                    W=Z[(N|Ev)&Z[v].notna()]
                    res['P3'][f'{reg}|{v}']=dict(n_no_lightning=int((W.n30w30==0).sum()),n_lightning=int((W.n10w30>0).sum()),
                        median_no_lightning=float(W[W.n30w30==0][v].median()),median_lightning=float(W[W.n10w30>0][v].median()),
                        **epboot(W,lambda d,v=v:float(d[d.n30w30==0][v].median()-d[d.n10w30>0][v].median()),nb,seed+5))
    with ProcessPoolExecutor(2,initializer=_init) as ex:
        res['P4']={reg:o for reg,o in ex.map(p4_job,[(r,20261624+100*j,nb) for j,r in enumerate(('ES51','ES52'))])}
    crit={}
    for reg in ('ES51','ES52'):
        d=res['P4'][reg]['summary']['echo_minus_matched'];p2=res['P2'][f'{reg}|day_minus_night']
        tb=res['P3'][f'{reg}|tb_ir'];ca=res['P3'][f'{reg}|cape']
        crit[reg]=dict(scaling_effect=bool(d['ci95'][0]>0),warm_rain_traits=bool(tb['ci95'][0]>0 and ca['ci95'][1]<0),detection_not_excluded=bool(p2['ci95'][0]>0))
    res['criteria']=crit;(OUT/'results.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8');print(json.dumps(crit,indent=1))

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('stage');a.add_argument('--replicates',type=int,default=1000);a=a.parse_args()
    extract() if a.stage=='extract' else analyse(a.replicates)
