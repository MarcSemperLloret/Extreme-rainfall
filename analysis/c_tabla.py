"""Protocol v2, step C1: analysis table (quality control + rain type), XEMA (ES51) and AVAMET (ES52).

Rules from protocolo_escalado_v2.json 'quality_control':
- station-year counts if >= 80% of its 30-min intervals have precipitation, temperature and humidity;
  a station enters with >= 5 such years (XEMA) or >= 3 (AVAMET); only its counting years are used;
- gauges must lie inside their region (same rule as steps B1/B2);
- co-located stations (< 1 km, same network) keep the one with more counting years;
- 30-min intervals > 120 mm are dropped; >= 20 mm are kept only if a gauge of the same network within
  25 km has >= 1 mm in the same interval (AVAMET negative intervals were already excluded in step A);
- the scaling variable td_prev3h must exist.
Adds rain type from radar (2013-2023) and lightning (2024-07-04..2026-10-15).

usage: python c_tabla.py
"""
from pathlib import Path
import glob,json,sys,warnings
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pyproj import Transformer
warnings.filterwarnings('ignore')
CONV=Path(__file__).resolve().parents[1]/'preprocessing/observations';R=CONV/'results/art9_escalado'
A=R/'a_intervalos';OUT=R/'c_tabla';TO=Transformer.from_crs(4326,3035,always_xy=True)
MINY={'xema':5,'avamet':3}
END_XEMA=pd.Timestamp('2026-10-17 17:00')   # D8: last XEMA reading downloaded (xema_ppt_202610.csv.gz)

def completeness(net):
    fs=sorted(glob.glob(str(A/net/'completitud_*.csv')))
    c=pd.concat([pd.read_csv(f,dtype={'station':str}) for f in fs]).groupby(['station','year'])[['bins','valid_ptr']].sum().reset_index()
    if net=='xema':   # D8: XEMA yearly files count bins to 31 Dec; the last year only has data up to END_XEMA
        y=END_XEMA.year;nb=int((END_XEMA-pd.Timestamp(f'{y}-01-01'))/pd.Timedelta('30min'))+1
        c.loc[c.year==y,'bins']=np.minimum(c.loc[c.year==y,'bins'],nb)
    c['ok']=c.valid_ptr/c.bins>=0.8;return c

def main():
    sys.path.insert(0,str(Path(__file__).parent));import b_radar as br
    G=br.gauges();OUT.mkdir(parents=True,exist_ok=True);log={};parts=[]
    for net in ('xema','avamet'):
        c=completeness(net);years=c[c.ok].groupby('station').year.apply(set)
        st=pd.read_csv(A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon']).set_index('station')
        keep=[s for s,ys in years.items() if len(ys)>=MINY[net] and (net,s) in G and s in st.index]
        # co-located stations (< 1 km): keep the one with more counting years
        x,y=TO.transform(st.loc[keep,'lon'].values,st.loc[keep,'lat'].values);xy=dict(zip(keep,zip(x,y)))
        tr=cKDTree(np.column_stack([x,y]));drop=set()
        for i,j in tr.query_pairs(1000):
            a,b=keep[i],keep[j];drop.add(b if len(years[a])>=len(years[b]) else a)
        keep=[s for s in keep if s not in drop];log[net]=dict(stations_with_years=int(len(years)),stations_kept=len(keep),colocated_dropped=len(drop))
        w=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(str(A/net/'humedos_*.parquet')))]);w['station']=w.station.astype(str)
        n0=len(w);w=w[w.station.isin(keep)];w=w[[y_ in years[s] for s,y_ in zip(w.station,w.bin_start.dt.year)]];n1=len(w)
        w=w[w.p30<=120];n2=len(w)
        # neighbour corroboration for >= 20 mm
        kx=np.array([xy[s] for s in keep]);tr=cKDTree(kx);neigh={keep[i]:{keep[j] for j in tr.query_ball_point(kx[i],25000)}-{keep[i]} for i in range(len(keep))}
        wet1=w[w.p30>=1].groupby('bin_start').station.apply(set).to_dict()
        heavy=w.p30>=20;okh=[bool(neigh[s]&wet1.get(b,set())) for s,b in zip(w.station[heavy],w.bin_start[heavy])]
        bad=w[heavy].index[~np.array(okh,bool)];w=w.drop(index=bad);n3=len(w)
        w=w[w.td_prev3h.notna()];n4=len(w)
        log[net].update(wet_intervals_raw=n0,after_station_year=n1,after_120mm=n2,heavy_uncorroborated_dropped=int(len(bad)),after_dewpoint=n4)
        w['net']=net;w['region']={'xema':'ES51','avamet':'ES52'}[net];parts.append(w)
    T=pd.concat(parts,ignore_index=True)
    rad=pd.read_parquet(R/'b_radar/tipo_radar.parquet');rad['station']=rad.station.astype(str)
    T=T.merge(rad[['net','station','bin_start','zmax','type']].rename(columns={'type':'type_radar'}),on=['net','station','bin_start'],how='left')
    ray=R/'b_rayos/tipo_rayos.parquet'
    if ray.exists():
        r=pd.read_parquet(ray);r['station']=r.station.astype(str)
        T=T.merge(r[['net','station','bin_start','flashes_10km','flashes_30km','type']].rename(columns={'type':'type_rayos'}),on=['net','station','bin_start'],how='left')
    T['month']=T.bin_start.dt.month;T['season']=T.month.map({12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'})
    T['day']=T.bin_start.dt.floor('D')
    T.to_parquet(OUT/'tabla.parquet',index=False)
    log['rows']=len(T);log['by_type_radar']=T.groupby(['net','type_radar']).size().to_dict().__repr__()
    if 'type_rayos' in T: log['by_type_rayos']=T.groupby(['net','type_rayos']).size().to_dict().__repr__()
    (OUT/'registro.json').write_text(json.dumps(log,indent=1,default=str),encoding='utf-8');print(json.dumps(log,indent=1,default=str))

if __name__=='__main__': main()
