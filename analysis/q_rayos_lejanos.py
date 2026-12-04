"""D17: distant-flash counts for the Da Silva and Haerter (2025)-type stratiform rule.

For every wet interval 2024-07-04..2026-10-15 of a gauge in its region (same gauges and intervals as f_rayos_sens), counts of MTG-LI flashes
  n100w75, n300w75 : within 100 / 300 km and [start-75 min, end+75 min] (a 180-min window centred on the interval)
The stored flash archive covers 34-43N, 5W-4E only, so the 300-km circle is truncated (declared in the D17 plan).
-> b_rayos/conteos_lejanos.parquet

usage: python q_rayos_lejanos.py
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
        i0,i1=np.searchsorted(t,[b0-4500,b1+4500])
        if i1<=i0: rows.append((net,st,bs,0,0));continue
        d=np.hypot(X[i0:i1]-gx,Y[i0:i1]-gy)
        rows.append((net,st,bs,int((d<=100000).sum()),int((d<=300000).sum())))
    return pd.DataFrame(rows,columns=['net','station','bin_start','n100w75','n300w75'])

def main():
    import b_radar as br
    G=br.gauges();jobs=[]
    for net in ('xema','avamet'):
        s=pd.read_csv(b.A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon'])
        x,y=b.TO.transform(s.lon.values,s.lat.values);stxy={k:(a,c) for k,a,c in zip(s.station,x,y)}
        keep={k for k in s.station if (net,k) in G}
        jobs+=[(net,f,keep,stxy) for f in sorted(glob.glob(str(b.A/net/'humedos_*.parquet'))) if any(y_ in Path(f).stem for y_ in ('2024','2025','2026'))]
    with ProcessPoolExecutor(6,initializer=fr._init) as ex: parts=list(ex.map(_job,jobs))
    df=pd.concat(parts,ignore_index=True);df.to_parquet(b.OUT/'conteos_lejanos.parquet',index=False)
    print(len(df),'intervals; share with no flash within 100 / 300 km:',round((df.n100w75==0).mean(),3),round((df.n300w75==0).mean(),3))

if __name__=='__main__': main()
