"""Protocol v2, declared sensitivities not computed in c_escalado (DESVIACIONES_v2 D7):

era5      : ERA5 2 m dewpoint at the nearest 0.25 deg grid point of every station, hourly, for the months
            available on disk -> c_sens/era5_d2m_estaciones.parquet. Then td_era5_prev3h = mean of the ERA5
            hours h with bin_start-3h <= h < bin_start (the station-dewpoint window).
calcular  : (1) quantile regression (tau 0.99) of log intensity on dewpoint, rate = 100(e^b-1), for the
            primary cells (region x classifier x pooled/convective/stratiform) and the all-years pooled cell;
            (2) the binned estimator of c_escalado with td_era5_prev3h instead of station dewpoint (pooled, all
            years, by season, and the radar/lightning primary cells), plus the station-dewpoint rate on the
            SAME intervals so the comparison is like for like. 200 day-bootstrap replicates each.
            Refuses to run unless the negative controls passed.

calcular_era5: repeat only the ERA5 comparison, preserving the existing quantile-regression results.

usage: python c_sensibilidades.py era5 | calcular | calcular_era5
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import glob,json,re,sys,warnings
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
warnings.filterwarnings('ignore')
E5=c.CONV/'data/raw/valencia_2004_2025/era5';OUT=c.R/'c_sens';D2M=OUT/'era5_d2m_estaciones.parquet'

# ------------------------------------------------------------------ ERA5
def _stations():
    st=[]
    for net in ('xema','avamet'):
        s=pd.read_csv(c.R/'a_intervalos'/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon'])
        st.append(s.assign(net=net)[['net','station','lat','lon']])
    return pd.concat(st,ignore_index=True)

def _month_files():
    fs={}
    for f in sorted(glob.glob(str(E5/'superficie'/'*.nc')))+sorted(glob.glob(str(E5/'superficie_mensual_grib'/'*.grib'))):
        m=re.search(r'_(\d{6})(_\d\d-\d\d)?_025deg',f)
        if m and int(m.group(1)[:4])>=2009: fs.setdefault(m.group(1),[]).append(f)
    return fs

def _read(args):
    f,ii,jj=args;import xarray as xr
    if f.endswith('.nc'): d=xr.open_dataset(f);v=d['d2m'];tn='valid_time'
    else:
        d=xr.open_dataset(f,engine='cfgrib',decode_timedelta=True,backend_kwargs=dict(filter_by_keys={'shortName':'2d'},indexpath=''));v=d['d2m'];tn='valid_time' if 'valid_time' in v.dims else 'time'
    a=v.values[:,ii,jj]-273.15;t=pd.to_datetime(v[tn].values)
    return pd.DataFrame(a.astype('float32'),index=t)

def era5():
    import xarray as xr
    st=_stations();fs=_month_files();g=xr.open_dataset(sorted(glob.glob(str(E5/'superficie'/'*.nc')))[0])
    la=g.latitude.values;lo=g.longitude.values
    ii=np.abs(la[None,:]-st.lat.values[:,None]).argmin(1);jj=np.abs(lo[None,:]-st.lon.values[:,None]).argmin(1)
    jobs=[(f,ii,jj) for m in sorted(fs) for f in fs[m]];parts=[]
    with ProcessPoolExecutor(6) as ex:
        for k,p in enumerate(ex.map(_read,jobs)):
            parts.append(p)
            if k%25==0: print(k,len(jobs),flush=True)
    W=pd.concat(parts).sort_index();W=W[~W.index.duplicated()];W.columns=[f'{a}|{b}' for a,b in zip(st.net,st.station)]
    OUT.mkdir(parents=True,exist_ok=True);W.to_parquet(D2M)
    months=sorted({t.strftime('%Y-%m') for t in W.index})
    (OUT/'era5_cobertura.json').write_text(json.dumps(dict(months=months,n_months=len(months),hours=len(W),stations=W.shape[1],
        grid='nearest 0.25 deg point, no land mask'),indent=1),encoding='utf-8');print('ok',len(months),'months')

def add_era5(T):
    W=pd.read_parquet(D2M);hours=W.index.values.astype('datetime64[h]').astype(np.int64)
    out=np.full(len(T),np.nan)
    for (net,stn),ix in T.groupby(['net','station']).indices.items():
        col=f'{net}|{stn}'
        if col not in W: continue
        v=W[col].values.astype(float);cs=np.concatenate([[0],np.cumsum(np.nan_to_num(v))]);cn=np.concatenate([[0],np.cumsum(np.isfinite(v))])
        b=T.bin_start.values[ix].astype('datetime64[h]').astype(np.int64)   # whole hour containing the bin start
        b=np.where(T.bin_start.values[ix].astype('datetime64[m]').astype(np.int64)%60==0,b,b+1)   # first hour >= bin_start
        i1=np.searchsorted(hours,b);i0=np.searchsorted(hours,b-3)
        n=cn[i1]-cn[i0];ok=(n==3)&(i1-i0==3)                               # all 3 hours present and contiguous
        out[ix[ok]]=(cs[i1]-cs[i0])[ok]/3
    T=T.copy();T['td_era5_prev3h']=out;return T

# ------------------------------------------------------------------ quantile regression
def qr_rate(td,p,tau=0.99):
    from statsmodels.regression.quantile_regression import QuantReg
    X=np.column_stack([np.ones(len(td)),td]);b=QuantReg(np.log(p),X).fit(q=tau,max_iter=2000).params[1]
    return 100*(np.exp(b)-1)

def qr_cell(td,p,days,nb=200,seed=0):
    g=np.random.default_rng(seed);est=qr_rate(td,p);boot=c.DayBoot(days);bs=[]
    for _ in range(nb):
        idx=c._draw(boot,g);bs.append(qr_rate(td[idx],p[idx]))
    return dict(rate=float(est),ci95=c.ci(bs),n=int(len(td)))

def binned_cell(td,p,days,nb=200,seed=0):
    g=np.random.default_rng(seed);est,_,cc=c.rate(td,p);boot=c.DayBoot(days);bs=[]
    for _ in range(nb):
        idx=c._draw(boot,g);bs.append(c.rate(td[idx],p[idx])[0])
    return dict(rate=float(est),ci95=c.ci(bs),cc=float(cc),n=int(len(td)),
                seed=seed,n_bootstrap=nb,n_bootstrap_finite=int(np.isfinite(bs).sum()),bootstrap_rates=bs)

def _job(args):
    try: return _job1(args)
    except Exception as e: return args,dict(error=f'{type(e).__name__}: {e}')

def _job1(args):
    kind,reg,cls,sub,seed,k=args;c._K=k;T=c.load();T=T[T.region==reg]
    S=T if cls=='all_years' else c.period(T,cls)
    if sub not in ('pooled',) and not sub.startswith('season_'): S=S[S.type==sub]
    if sub.startswith('season_'): S=S[S.season==sub[7:]]
    if kind=='qr': return args,qr_cell(S.td_prev3h.values,S.p30.values,S.day.values,seed=seed)
    S=add_era5(S);S=S[S.td_era5_prev3h.notna()]
    return args,dict(era5=binned_cell(S.td_era5_prev3h.values,S.p30.values,S.day.values,seed=seed),
                     station_same_intervals=binned_cell(S.td_prev3h.values,S.p30.values,S.day.values,seed=seed+1),
                     corr_station_era5=float(np.corrcoef(S.td_prev3h.values,S.td_era5_prev3h.values)[0,1]),
                     bias_era5_minus_station=float(np.mean(S.td_era5_prev3h.values-S.td_prev3h.values)))

def calcular(only_era5=False):
    ctl=json.loads((c.OUT/'controles.json').read_text(encoding='utf-8'))
    if not ctl.get('all_passed'): raise SystemExit('Controles negativos NO superados')
    K={r:float(ctl.get('D6_calibration',{}).get(r,{}).get('k',1.0)) for r in ('ES51','ES52')}
    cells=[(r,cl,s) for r in ('ES51','ES52') for cl in ('radar','rayos') for s in ('pooled','convective','stratiform')]
    cells+=[(r,'all_years','pooled') for r in ('ES51','ES52')]
    era=cells+[(r,'all_years',f'season_{s}') for r in ('ES51','ES52') for s in ('MAM','JJA','SON','DJF')]
    jobs=[('qr',r,cl,s,1000+i,K[r]) for i,(r,cl,s) in enumerate(cells)]+[('era5',r,cl,s,5000+i,K[r]) for i,(r,cl,s) in enumerate(era)]
    res={'controls_passed':True,'era5_coverage':json.loads((OUT/'era5_cobertura.json').read_text(encoding='utf-8')),'quantile_regression':{},'era5_dewpoint':{}}
    if only_era5:
        previous=json.loads((OUT/'sensibilidades.json').read_text(encoding='utf-8'))
        if not previous.get('controls_passed') or len(previous['quantile_regression'])!=len(cells):
            raise SystemExit('Existing quantile-regression results are missing or incomplete')
        res['quantile_regression']=previous['quantile_regression']
        jobs=[job for job in jobs if job[0]=='era5']
    with ProcessPoolExecutor(6) as ex:
        for (kind,r,cl,s,_,_),out in ex.map(_job,jobs):
            res['quantile_regression' if kind=='qr' else 'era5_dewpoint'][f'{r}|{cl}|{s}']=out;print(kind,r,cl,s,'done',flush=True)
            (OUT/'sensibilidades_en_curso.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8')
    errors={key:value['error'] for key,value in res['era5_dewpoint'].items() if 'error' in value}
    if errors: raise SystemExit(f'ERA5 comparisons failed: {errors}')
    (OUT/'sensibilidades_en_curso.json').replace(OUT/'sensibilidades.json');print('ok')

if __name__=='__main__':
    {'era5':era5,'calcular':calcular,'calcular_era5':lambda:calcular(only_era5=True)}[sys.argv[1]]()
