"""D18: flash counts in the broad window [start-30 min, end+30 min] within 10, 30 and 50 km, for every wet interval
2024-07-04..2026-10-15 (same gauges and intervals as f_rayos_sens). n30w30 must equal b_rayos flashes_30km.
-> b_rayos/conteos_ventana30.parquet

usage: python t_rayos_ventana30.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import glob,sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import b_rayos as b
import f_rayos_sens as fr
_F=fr._F

def _job(args):
    net,f,keep,stxy=args;t=_F['t'];X=_F['x'];Y=_F['y']
    w=pd.read_parquet(f,columns=['station','bin_start']);w['station']=w.station.astype(str)
    w=w[(w.bin_start>='2024-07-04')&(w.bin_start<'2026-10-16')&w.station.isin(keep)];rows=[]
    for st,bs in zip(w.station.values,w.bin_start.values):
        gx,gy=stxy[st];b0=(pd.Timestamp(bs)-b.T0).total_seconds();b1=b0+1800
        i0,i1=np.searchsorted(t,[b0-1800,b1+1800])
        if i1<=i0: rows.append((net,st,bs,0,0,0));continue
        d=np.hypot(X[i0:i1]-gx,Y[i0:i1]-gy)
        rows.append((net,st,bs,int((d<=10000).sum()),int((d<=30000).sum()),int((d<=50000).sum())))
    return pd.DataFrame(rows,columns=['net','station','bin_start','n10w30','n30w30','n50w30'])

def main():
    import b_radar as br
    G=br.gauges();jobs=[]
    for net in ('xema','avamet'):
        s=pd.read_csv(b.A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon'])
        x,y=b.TO.transform(s.lon.values,s.lat.values);stxy={k:(a,c) for k,a,c in zip(s.station,x,y)}
        keep={k for k in s.station if (net,k) in G}
        jobs+=[(net,f,keep,stxy) for f in sorted(glob.glob(str(b.A/net/'humedos_*.parquet'))) if any(y_ in Path(f).stem for y_ in ('2024','2025','2026'))]
    with ProcessPoolExecutor(6,initializer=fr._init) as ex: parts=list(ex.map(_job,jobs))
    df=pd.concat(parts,ignore_index=True);df.to_parquet(b.OUT/'conteos_ventana30.parquet',index=False)
    old=pd.read_parquet(b.OUT/'conteos_sens.parquet');old['station']=old.station.astype(str)
    m=df.merge(old,on=['net','station','bin_start']);print(len(df),'intervals; n30w30 matches n30w:',bool((m.n30w30==m.n30w).all()))

if __name__=='__main__': main()
