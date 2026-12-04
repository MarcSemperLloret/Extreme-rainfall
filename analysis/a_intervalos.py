"""Protocol v2 (protocolo_escalado_v2.json), step A: 30-min intervals with prior dewpoint, XEMA and AVAMET.

For every station and 30-min UTC bin on a regular grid:
  p30            precipitation in the bin (complete bins only)
  p10max/p1max   secondary durations (AVAMET max 10-min sum; XEMA var 72, max 1-min)
  p60, p180      precipitation over the 1 h / 3 h ending with the bin (all bins complete)
  td_prev3h      mean dewpoint of the 6 half-hours before the bin start (>= 4 valid), Magnus
                 (Alduchov and Eskridge 1996: a=17.625, b=243.04 degC)
Timestamp conventions as in article 8: XEMA marks the interval START; AVAMET marks the interval END.
Humidity QC: RH in (1,100], T in (-30,50), Td <= T+0.5. Precipitation QC that needs neighbours (>120 mm,
>=20 mm corroboration) is applied in step C, not here. Outputs only wet bins (p30 >= 0.2 mm) plus
completeness per station-year. No statistic of interest is computed here.

usage: python a_intervalos.py xema | avamet
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import glob,json,sys,warnings
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyarrow.dataset as ds
warnings.filterwarnings('ignore')

CONV=Path(__file__).resolve().parents[1]/'preprocessing/observations'
OUT=CONV/'results/art9_escalado/a_intervalos'
XEMA=CONV/'data/raw/xema_2009_2025';XEMA26=XEMA   # 2026 files live in the same tree
AVAMET=CONV/'data/processed/avamet_2019_2026-10-16.parquet'
A,B=17.625,243.04

def dewpoint(t,rh):
    ok=(rh>1)&(rh<=100)&(t>-30)&(t<50)
    g=np.log(np.where(ok,rh,np.nan)/100)+A*t/(B+t);td=B*g/(A-g)
    return np.where(ok&(td<=t+0.5),td,np.nan)

def derive(g):
    """g: one station on a regular 30-min grid with columns p30, complete, td, (p10max|p1max). Returns wet rows."""
    g=g.sort_index()
    pc=g.p30.where(g.complete)
    g['p60']=pc.rolling(2,min_periods=2).sum();g['p180']=pc.rolling(6,min_periods=6).sum()
    g['td_prev3h']=g.td.shift(1).rolling(6,min_periods=4).mean()
    g['td_prev1h']=g.td.shift(1).rolling(2,min_periods=2).mean()     # D3.8 sensitivity
    g['td_prev6h']=g.td.shift(1).rolling(12,min_periods=8).mean()    # D3.8 sensitivity
    w=g[g.complete&(g.p30>=0.2)]
    return w

# ------------------------------------------------------------------ XEMA
def xema_year(y):
    frames={}
    for v in ('ppt','ppt1min','t','hr'):
        fs=sorted(glob.glob(str(XEMA/v/str(y)/f'xema_{v}_{y}*.csv.gz')))+sorted(glob.glob(str(XEMA/v/str(y-1)/f'xema_{v}_{y-1}12.csv.gz')))
        if not fs: continue
        d=pd.concat([pd.read_csv(f,usecols=['codi_estacio','data_lectura','valor_lectura','codi_estat']) for f in fs])
        # D2 (DESVIACIONES_v2): Meteocat leaves codi_estat empty for not-yet-validated data (almost all of 2024);
        # accept V (validated), T (provisional) and empty; any other code is dropped. 'val' keeps V for the sensitivity.
        d=d[d.codi_estat.isna()|d.codi_estat.isin(['V','T'])];d['t']=pd.to_datetime(d.data_lectura).dt.floor('30min')
        frames[v]=d.groupby(['codi_estacio','t']).valor_lectura.first()
        if v=='ppt': frames['val']=d.assign(val=d.codi_estat.eq('V')).groupby(['codi_estacio','t']).val.first()
    if 'ppt' not in frames: return None
    w=pd.DataFrame(frames).rename(columns={'ppt':'p30','ppt1min':'p1max','t':'T','hr':'RH'});w['val']=w['val'].fillna(False).astype(bool)
    for c in ('p1max','T','RH'):
        if c not in w: w[c]=np.nan
    w['td']=dewpoint(w['T'].values,w['RH'].values);w['complete']=w.p30.notna()&(w.p30>=0)
    rows=[];comp=[]
    for st,g in w.groupby(level=0):
        g=g.droplevel(0);idx=pd.date_range(f'{y-1}-12-31 18:00',f'{y}-12-31 23:30',freq='30min')
        g=g.reindex(idx);g['complete']=g.complete.fillna(False).astype(bool)
        wet=derive(g);wet=wet[wet.index.year==y]
        wet=wet.assign(station=st,bin_start=wet.index)[['station','bin_start','p30','p1max','p60','p180','td_prev3h','td_prev1h','td_prev6h','td','T','val']]
        rows.append(wet)
        gy=g[g.index.year==y];comp.append(dict(station=st,year=y,bins=len(gy),valid_ptr=int((gy.complete&gy.td.notna()).sum())))
    return pd.concat(rows) if rows else None,pd.DataFrame(comp)

def run_xema():
    out=OUT/'xema';out.mkdir(parents=True,exist_ok=True);years=range(2009,2027)
    with ProcessPoolExecutor(4) as ex:
        for y,res in zip(years,ex.map(xema_year,years)):
            if res is None: continue
            wet,comp=res;wet.to_parquet(out/f'humedos_{y}.parquet',index=False);comp.to_csv(out/f'completitud_{y}.csv',index=False)
            print('xema',y,len(wet),flush=True)
    m=pd.read_csv(XEMA/'metadatos_estaciones.csv')[['codi_estacio','nom_estacio','latitud','longitud','altitud']]
    m.columns=['station','name','lat','lon','alt'];m.to_csv(out/'estaciones.csv',index=False)

# ------------------------------------------------------------------ AVAMET
def avamet_month(ym):
    y,m=ym;start=pd.Timestamp(y,m,1);end=start+pd.offsets.MonthBegin(1)
    t=ds.dataset(str(AVAMET),format='parquet').to_table(
        columns=['station_id','observed_utc','temperature_c','relative_humidity_pct','precipitation_interval_mm'],
        filter=(ds.field('date_local')>=(start-pd.Timedelta(days=1)).date())&(ds.field('date_local')<=end.date())).to_pandas()
    if not len(t): return None
    t['t']=t.observed_utc.dt.tz_convert(None);t=t.sort_values(['station_id','t']).drop_duplicates(['station_id','t'])
    dt=t.groupby('station_id').t.diff().dt.total_seconds()/60
    cad=dt.groupby(t.station_id).agg(lambda s:s.mode().iloc[0] if s.notna().any() else np.nan);t['cad']=t.station_id.map(cad)
    t=t[t.cad.isin([5,10])].copy()
    t['bin']=(t.t-pd.to_timedelta(t.cad,unit='min')).dt.floor('30min')          # END convention -> interval start
    t['td']=dewpoint(t.temperature_c.values,t.relative_humidity_pct.values)
    t['neg']=t.precipitation_interval_mm<0
    t['b10']=(t.t-pd.to_timedelta(t.cad,unit='min')).dt.floor('10min')
    p10=t.groupby(['station_id','bin','b10']).precipitation_interval_mm.sum().groupby(level=[0,1]).max().rename('p10max')
    g=t.groupby(['station_id','bin']).agg(n=('precipitation_interval_mm','count'),p30=('precipitation_interval_mm','sum'),cad=('cad','first'),
                                         neg=('neg','any'),td=('td','mean'),T=('temperature_c','mean'),ntd=('td','count'))
    g=g.join(p10);g['complete']=(g.n==(30/g.cad))&~g.neg;g.loc[g.ntd<2,'td']=np.nan
    rows=[];comp=[]
    for st,s in g.groupby(level=0):
        s=s.droplevel(0);idx=pd.date_range(start-pd.Timedelta(hours=6),end-pd.Timedelta(minutes=30),freq='30min')
        s=s.reindex(idx);s['complete']=s.complete.fillna(False).astype(bool)
        wet=derive(s);wet=wet[(wet.index>=start)&(wet.index<end)]
        rows.append(wet.assign(station=st,bin_start=wet.index)[['station','bin_start','p30','p10max','p60','p180','td_prev3h','td_prev1h','td_prev6h','td','T']])
        sm=s[(s.index>=start)&(s.index<end)];comp.append(dict(station=st,year=y,month=m,bins=len(sm),valid_ptr=int((sm.complete&sm.td.notna()).sum())))
    return y,m,(pd.concat(rows) if rows else pd.DataFrame()),pd.DataFrame(comp)

def run_avamet():
    out=OUT/'avamet';out.mkdir(parents=True,exist_ok=True)
    months=[(y,m) for y in range(2019,2027) for m in range(1,13) if (y,m)<=(2026,10)]
    with ProcessPoolExecutor(3) as ex:
        for res in ex.map(avamet_month,months):
            if res is None: continue
            y,m,wet,comp=res;wet.to_parquet(out/f'humedos_{y}{m:02d}.parquet',index=False);comp.to_csv(out/f'completitud_{y}{m:02d}.csv',index=False)
            print('avamet',y,m,len(wet),flush=True)
    inv={}
    for f in sorted(glob.glob(str(CONV/'data/raw/avamet_diario/*/estaciones_*.json'))):   # station inventories returned with each day
        for r in json.load(open(f,encoding='utf-8')): inv[r['code']]=r                     # later days overwrite earlier ones
    pd.DataFrame([dict(station=k,name=r['name'],lat=r['latitude'],lon=r['longitude'],alt=r['altitude_m']) for k,r in inv.items()]).to_csv(out/'estaciones.csv',index=False)

if __name__=='__main__':
    {'xema':run_xema,'avamet':run_avamet}[sys.argv[1]]()
