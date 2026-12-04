"""Article 11, step B2: radar quantities for every bin of step A (protocol v1 'radar_core', 'radar_informative').

For each UTC day, the measured CIRRUS frames (opera_cirrus.frames_day) are reduced per station:
  z6     maximum reflectivity at pixel centres within 6 km (dBZ; -99 observed without echo; NaN not covered)
  info   any echo >= 5 dBZ at pixel centres within 50 km on a 4-km sub-lattice (every 4th row and column)
and per 30-min bin (frames whose window midpoint falls in the bin, normally 3):
  zmax6 = max of z6, info50 = any(info), nframes. Sensitivity radii 30 and 80 km for 'info' are also stored.
Output: conveccion/results/art11_rayos/b_radar/radar.parquet (keys net, station, bin_start)

usage: python b_radar.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).parent))
import opera_cirrus as oc
from pyproj import Transformer
CONV=oc.BASE;A9=CONV/'results/art9_escalado/a_intervalos';R=CONV/'results/art11_rayos'
TO=Transformer.from_crs(4326,3035,always_xy=True);_S=None

def setup():
    global _S
    if _S is not None: return _S
    G=oc.geometry();X,Y=G['X'],G['Y'];lat=np.zeros(X.shape,bool);lat[::4,::4]=True
    B=pd.read_parquet(R/'a_bins/bins.parquet',columns=['net','station']).drop_duplicates();keys=list(zip(B.net,B.station.astype(str)))
    st=pd.concat([pd.read_csv(A9/n/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon']).drop_duplicates('station').assign(net=n) for n in ('xema','avamet')]).set_index(['net','station'])
    keys=[k for k in keys if k in st.index];x,y=TO.transform(st.loc[keys,'lon'].values,st.loc[keys,'lat'].values)
    idx={k:[] for k in ('c6','i30','i50','i80')};off={k:[0] for k in idx}
    for xi,yi in zip(x,y):
        d=np.hypot(X-xi,Y-yi)
        for k,(r,m) in {'c6':(6000,None),'i30':(30000,lat),'i50':(50000,lat),'i80':(80000,lat)}.items():
            sel=np.flatnonzero((d<=r)&(m if m is not None else True));idx[k].append(sel);off[k].append(off[k][-1]+len(sel))
    _S=dict(keys=keys,idx={k:np.concatenate(v) for k,v in idx.items()},off={k:np.array(v[:-1]) for k,v in off.items()})
    return _S

def day(d):
    S=setup();fr=oc.frames_day(d)
    if not fr: return None
    Z=np.stack([f['z'].ravel() for f in fr]);mids=pd.to_datetime([f['mid'] for f in fr]);bins=mids.floor('30min')
    z6=np.maximum.reduceat(np.nan_to_num(Z[:,S['idx']['c6']],nan=-np.inf),S['off']['c6'],axis=1);z6[np.isinf(z6)]=np.nan
    out=dict(z6=z6)
    for k in ('i30','i50','i80'):
        zz=Z[:,S['idx'][k]];out[k]=np.logical_or.reduceat(np.nan_to_num(zz,nan=-99)>=5,S['off'][k],axis=1)
    rows=[]
    for b in np.unique(bins):
        m=bins==b;n=int(m.sum())
        zm=np.nanmax(np.where(np.isnan(out['z6'][m]),-np.inf,out['z6'][m]),axis=0);zm=np.where(np.isinf(zm),np.nan,zm)
        rows.append(pd.DataFrame(dict(net=[k[0] for k in S['keys']],station=[k[1] for k in S['keys']],bin_start=b,zmax6=zm.astype(np.float32),
            info30=out['i30'][m].any(0),info50=out['i50'][m].any(0),info80=out['i80'][m].any(0),nframes=n)))
    return pd.concat(rows,ignore_index=True)

def main():
    (R/'b_radar').mkdir(parents=True,exist_ok=True)
    days=[d.strftime('%Y-%m-%d') for d in pd.date_range('2024-07-04','2026-10-15')];parts=[]
    with ProcessPoolExecutor(4) as ex:
        for i,res in enumerate(ex.map(day,days)):
            if res is not None: parts.append(res)
            if i%50==0: print(days[i],flush=True)
    D=pd.concat(parts,ignore_index=True);D.to_parquet(R/'b_radar/radar.parquet',index=False);print('ok',len(D),D.nframes.value_counts().head().to_dict())

if __name__=='__main__': main()
