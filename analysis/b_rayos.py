"""Protocol v2, step B2: lightning (MTG-LI) rain type for wet 30-min intervals, 2024-07-04 .. 2026-10-15.

extraer:   every LI flash inside 34-43N, 5W-4E -> one parquet per day (time UTC, lat, lon, filter confidence),
           read from the daily provider TAR of 10-min ZIPs (BODY netCDF, CF scaling applied by netCDF4).
clasificar: for each wet interval (step A) of a gauge in its region:
           convective  >= 1 flash within 10 km and within [start-10 min, end+10 min]
           stratiform  no flash within 30 km and within [start-30 min, end+30 min]
           ambiguous   otherwise.  All flashes are used (no confidence filter; L2 LFL is already filtered).

usage: python b_rayos.py extraer | clasificar
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import glob,io,sys,tarfile,zipfile,warnings
import numpy as np
import pandas as pd
import netCDF4
from scipy.spatial import cKDTree
from pyproj import Transformer
warnings.filterwarnings('ignore')
CONV=Path(__file__).resolve().parents[1]/'preprocessing/observations'
LI=CONV/'data/raw/valencia_2004_2025/li';A=CONV/'results/art9_escalado/a_intervalos'
OUT=CONV/'results/art9_escalado/b_rayos';FL=OUT/'destellos'
BOX=(34,43,-5,4);T0=pd.Timestamp('2000-01-01')
TO=Transformer.from_crs(4326,3035,always_xy=True)

def extract(tarpath):
    day=Path(tarpath).stem[3:];out=FL/f'{day}.parquet'
    if out.exists(): return day,'existe'
    rows=[]
    with tarfile.open(tarpath) as t:
        for m in t.getmembers():
            if not m.name.endswith('.zip'): continue
            z=zipfile.ZipFile(io.BytesIO(t.extractfile(m).read()))
            for n in z.namelist():
                if not (n.endswith('.nc') and 'BODY' in n): continue
                d=netCDF4.Dataset('mem',memory=z.read(n))
                if d.dimensions['flashes'].size==0: continue
                lat=np.asarray(d['latitude'][:],float);lon=np.asarray(d['longitude'][:],float);tt=np.asarray(d['flash_time'][:],float)
                cf=np.asarray(d['flash_filter_confidence'][:],float) if 'flash_filter_confidence' in d.variables else np.full(len(lat),np.nan)
                k=(lat>=BOX[0])&(lat<=BOX[1])&(lon>=BOX[2])&(lon<=BOX[3])
                if k.any(): rows.append(pd.DataFrame(dict(t=T0+pd.to_timedelta(tt[k],unit='s'),lat=lat[k],lon=lon[k],conf=cf[k])))
    df=pd.concat(rows) if rows else pd.DataFrame(columns=['t','lat','lon','conf'])
    FL.mkdir(parents=True,exist_ok=True);df.to_parquet(out,index=False);return day,len(df)

def run_extract():
    tars=sorted(glob.glob(str(LI/'*'/'li_*.tar')))
    with ProcessPoolExecutor(6) as ex:
        for i,(d,n) in enumerate(ex.map(extract,tars,chunksize=2)):
            if i%50==0: print(d,n,flush=True)

def run_classify():
    import b_radar as br
    G=br.gauges()                       # same gauge-in-region rule as the radar step
    fl=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(str(FL/'*.parquet')))])
    fx,fy=TO.transform(fl.lon.values,fl.lat.values);fl['x']=fx;fl['y']=fy;fl=fl.sort_values('t').reset_index(drop=True)
    tsec=(fl.t-T0).dt.total_seconds().values;fx_=fl.x.values;fy_=fl.y.values
    st={}
    for net in ('xema','avamet'):
        s=pd.read_csv(A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon'])
        x,y=TO.transform(s.lon.values,s.lat.values);st.update({(net,k):(a,b) for k,a,b in zip(s.station,x,y)})
    res=[]
    for net in ('xema','avamet'):
        for f in sorted(glob.glob(str(A/net/'humedos_*.parquet'))):
            w=pd.read_parquet(f,columns=['station','bin_start']);w['station']=w.station.astype(str)
            w=w[(w.bin_start>='2024-07-04')&(w.bin_start<'2026-10-16')]
            for r in w.itertuples():
                if (net,r.station) not in G: continue
                gx,gy=st[(net,r.station)];b0=(r.bin_start-T0).total_seconds();b1=b0+1800
                i0,i1=np.searchsorted(tsec,[b0-1800,b1+1800])                 # time window first (flashes sorted by time)
                if i1<=i0: res.append((net,r.station,r.bin_start,0,0,'stratiform'));continue
                sl=slice(i0,i1);dt=tsec[sl];dist=np.hypot(fx_[sl]-gx,fy_[sl]-gy)
                c10=int(((dist<=10000)&(dt>=b0-600)&(dt<=b1+600)).sum());c30=int((dist<=30000).sum())
                typ='convective' if c10>0 else ('stratiform' if c30==0 else 'ambiguous')
                res.append((net,r.station,r.bin_start,c10,c30,typ))
    df=pd.DataFrame(res,columns=['net','station','bin_start','flashes_10km','flashes_30km','type'])
    df.to_parquet(OUT/'tipo_rayos.parquet',index=False);print(df.groupby(['net','type']).size().to_string())

if __name__=='__main__':
    {'extraer':run_extract,'clasificar':run_classify}[sys.argv[1]]()
