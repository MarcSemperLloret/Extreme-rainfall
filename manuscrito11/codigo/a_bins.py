"""Article 11, step A: ALL complete 30-min bins (wet and dry) of the article-9 stations, 2024-07-04 .. 2026-10-15.

Reuses manuscrito9/codigo/a_intervalos.py unchanged except that derive() returns every complete bin instead of
only wet ones. Station-years: those counted in the article-9 table after D8 (tabla.parquet). Precipitation QC as
in article 9 (c_tabla.py): drop p30 > 120 mm; keep p30 >= 20 mm only if a gauge of the same network within 25 km
has >= 1 mm in the same bin. Output: conveccion/results/art11_rayos/a_bins/bins.parquet

usage: python a_bins.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import inspect,sys,json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pyproj import Transformer
M9=Path(__file__).resolve().parents[2]/'manuscrito9/codigo';sys.path.insert(0,str(M9))
import a_intervalos as ai
CONV=ai.CONV;OUT=CONV/'results/art11_rayos/a_bins';T0,T1=pd.Timestamp('2024-07-04'),pd.Timestamp('2026-10-16')

def patch():
    if getattr(ai,'_all_bins',False): return          # once per worker process
    src=inspect.getsource(ai.derive);old="w=g[g.complete&(g.p30>=0.2)]"
    assert src.count(old)==1;exec(src.replace(old,"w=g[g.complete]"),ai.__dict__);ai._all_bins=True

def xema(y):
    patch();r=ai.xema_year(y)
    if r is None: return None
    w,_=r;w=w[(w.bin_start>=T0)&(w.bin_start<T1)];w['net']='xema';return w.rename(columns={'p1max':'sub'})[['net','station','bin_start','p30','sub','td_prev3h','val']]

def avamet(ym):
    patch();r=ai.avamet_month(ym)
    if r is None: return None
    _,_,w,_=r
    if not len(w): return None
    w=w[(w.bin_start>=T0)&(w.bin_start<T1)].copy();w['net']='avamet';w['val']=np.nan
    return w.rename(columns={'p10max':'sub'})[['net','station','bin_start','p30','sub','td_prev3h','val']]

def main():
    OUT.mkdir(parents=True,exist_ok=True);parts=[]
    with ProcessPoolExecutor(3) as ex:
        for w in ex.map(xema,[2024,2025,2026]):
            if w is not None: parts.append(w);print('xema',len(w),flush=True)
        months=[(y,m) for y in (2024,2025,2026) for m in range(1,13) if (2024,7)<=(y,m)<=(2026,10)]
        for w in ex.map(avamet,months):
            if w is not None: parts.append(w);print('avamet',len(w),flush=True)
    B=pd.concat(parts,ignore_index=True);B['station']=B.station.astype(str)
    T=pd.read_parquet(CONV/'results/art9_escalado/c_tabla/tabla.parquet',columns=['net','station','bin_start']);T['station']=T.station.astype(str)
    sy=set(zip(T.net,T.station,T.bin_start.dt.year))
    n0=len(B);B=B[[(a,b,c) in sy for a,b,c in zip(B.net,B.station,B.bin_start.dt.year)]];n1=len(B)
    B=B[B.p30<=120];n2=len(B)
    TO=Transformer.from_crs(4326,3035,always_xy=True);drop=[]
    for net in ('xema','avamet'):
        st=pd.read_csv(ai.OUT/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon']).drop_duplicates('station').set_index('station')
        S=B[B.net==net];keep=sorted(set(S.station)&set(st.index));x,y=TO.transform(st.loc[keep,'lon'].values,st.loc[keep,'lat'].values)
        tr=cKDTree(np.column_stack([x,y]));pos={k:i for i,k in enumerate(keep)};nb={k:{keep[j] for j in tr.query_ball_point([x[i],y[i]],25000)}-{k} for k,i in pos.items()}
        wet1=S[S.p30>=1].groupby('bin_start').station.apply(set).to_dict();H=S[S.p30>=20]
        drop+=[ix for ix,s,b in zip(H.index,H.station,H.bin_start) if not (nb.get(s,set())&wet1.get(b,set()))]
    B=B.drop(index=drop);log=dict(bins_raw=n0,after_station_years=n1,after_120mm=n2,heavy_uncorroborated_dropped=len(drop),bins=len(B),
        by_net=B.groupby('net').size().to_dict(),stations=B.groupby('net').station.nunique().to_dict(),wet=int((B.p30>=0.2).sum()),heavy20=int((B.p30>=20).sum()))
    B.to_parquet(OUT/'bins.parquet',index=False);(OUT/'registro.json').write_text(json.dumps(log,indent=1,default=int),encoding='utf-8');print(json.dumps(log,indent=1,default=int))

if __name__=='__main__': main()
