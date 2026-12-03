"""D9.3: flash counts for the lightning-classifier sensitivity (same gauges, intervals and flashes as b_rayos).

For every wet interval 2024-07-04..2026-10-15 of a gauge in its region, counts of MTG-LI flashes
  n5, n10, n20 : within 5 / 10 / 20 km and [start-10 min, end+10 min]
  n30w         : within 30 km and [start-30 min, end+30 min]   (stratiform rule, unchanged)
-> b_rayos/conteos_sens.parquet. Types are derived in f_robustez.py.

usage: python f_rayos_sens.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import glob,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import b_rayos as b
_F={}

def _init():
    fl=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(str(b.FL/'*.parquet')))])
    fx,fy=b.TO.transform(fl.lon.values,fl.lat.values);o=np.argsort((fl.t-b.T0).dt.total_seconds().values,kind='stable')
    _F['t']=(fl.t-b.T0).dt.total_seconds().values[o];_F['x']=fx[o];_F['y']=fy[o]

def _job(args):
    net,f,keep,stxy=args;t=_F['t'];X=_F['x'];Y=_F['y']
    w=pd.read_parquet(f,columns=['station','bin_start']);w['station']=w.station.astype(str)
    w=w[(w.bin_start>='2024-07-04')&(w.bin_start<'2026-10-16')&w.station.isin(keep)];rows=[]
    for st,bs in zip(w.station.values,w.bin_start.values):
        gx,gy=stxy[st];b0=(pd.Timestamp(bs)-b.T0).total_seconds();b1=b0+1800
        i0,i1=np.searchsorted(t,[b0-1800,b1+1800])
        if i1<=i0: rows.append((net,st,bs,0,0,0,0));continue
        dt=t[i0:i1];d=np.hypot(X[i0:i1]-gx,Y[i0:i1]-gy);near=(dt>=b0-600)&(dt<=b1+600)
        rows.append((net,st,bs,int((near&(d<=5000)).sum()),int((near&(d<=10000)).sum()),int((near&(d<=20000)).sum()),int((d<=30000).sum())))
    return pd.DataFrame(rows,columns=['net','station','bin_start','n5','n10','n20','n30w'])

def main():
    import b_radar as br
    G=br.gauges();jobs=[]
    for net in ('xema','avamet'):
        s=pd.read_csv(b.A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon'])
        x,y=b.TO.transform(s.lon.values,s.lat.values);stxy={k:(a,c) for k,a,c in zip(s.station,x,y)}
        keep={k for k in s.station if (net,k) in G}
        jobs+=[(net,f,keep,stxy) for f in sorted(glob.glob(str(b.A/net/'humedos_*.parquet'))) if any(y_ in Path(f).stem for y_ in ('2024','2025','2026'))]
    with ProcessPoolExecutor(6,initializer=_init) as ex: parts=list(ex.map(_job,jobs))
    df=pd.concat(parts,ignore_index=True);df.to_parquet(b.OUT/'conteos_sens.parquet',index=False)
    old=pd.read_parquet(b.OUT/'tipo_rayos.parquet');old['station']=old.station.astype(str)
    m=df.merge(old,on=['net','station','bin_start']);print(len(df),'intervals; n10 matches b_rayos:',bool((m.n10==m.flashes_10km).all()),'n30w matches:',bool((m.n30w==m.flashes_30km).all()))

if __name__=='__main__': main()
