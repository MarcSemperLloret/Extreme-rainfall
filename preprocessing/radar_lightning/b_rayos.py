"""Article 11, step B: MTG-LI flash counts and first-flash lead times for every bin of step A.

For each station, flashes within 30 km are selected once (KD-tree on EPSG:3035 positions) and counted for all
of its bins with sorted-time searches:
  n5, n10, n20   flashes within 5/10/20 km in [start-10 min, end+10 min]
  n10w5, n10w20  within 10 km in [start-5 min, end+5 min] and [start-20 min, end+20 min]
  n30w           within 30 km in [start-30 min, end+30 min]
  lead10, lead20 interval start minus time of the first flash within 10/20 km in [start-60 min, end] (s; NaN if none)
Options for the negative controls: time shift of all flashes (hours) and relocation of every gauge by 100 km in a
random direction (seeded) to a point inside the NUTS2 regions ES51/ES52/ES53/ES62 (else the station is dropped).

usage: python b_rayos.py [--shift-hours H] [--relocate SEED] [--only-n10]
"""
from pathlib import Path
import argparse,glob,json,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from pyproj import Transformer
CONV=Path(__file__).resolve().parents[2]/'preprocessing/observations'
import os
SUF=os.environ.get('LI_SUFFIX','')            # D2: '' (L2 positions) or e.g. '_H8' (parallax-corrected, H = 8 km)
FL=CONV/'results/art9_escalado/b_rayos'/(('destellos_paralaje_'+SUF[1:]+'km') if SUF else 'destellos');A9=CONV/'results/art9_escalado/a_intervalos'
BINS=CONV/'results/art11_rayos/a_bins/bins.parquet';OUT=CONV/'results/art11_rayos/b_rayos'
T0=pd.Timestamp('2000-01-01');TO=Transformer.from_crs(4326,3035,always_xy=True)

def flashes():
    fl=pd.concat([pd.read_parquet(f,columns=['t','lat','lon']) for f in sorted(glob.glob(str(FL/'*.parquet')))],ignore_index=True)
    x,y=TO.transform(fl.lon.values,fl.lat.values);t=(fl.t-T0).dt.total_seconds().values
    return np.column_stack([x,y]),t

def stations(seed=None):
    st=[]
    for net in ('xema','avamet'):
        s=pd.read_csv(A9/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon']).drop_duplicates('station');s['net']=net;st.append(s[['net','station','lat','lon']])
    st=pd.concat(st,ignore_index=True);x,y=TO.transform(st.lon.values,st.lat.values);st['x']=x;st['y']=y
    if seed is not None:
        import geopandas as gpd
        land=gpd.GeoSeries(pd.concat([gpd.read_file(CONV/f'data/raw/geografia/{c}_NUTS2021_01M.geojson') for c in ('ES51','ES52','ES53','ES62')]).geometry.union_all(),crs=4326).to_crs(3035).iloc[0]
        from shapely.geometry import Point
        g=np.random.default_rng(seed);nx=[];ny=[]
        for x0,y0 in zip(st.x,st.y):
            p=None
            for _ in range(50):
                a=g.uniform(0,2*np.pi);q=(x0+1e5*np.cos(a),y0+1e5*np.sin(a))
                if land.contains(Point(q)): p=q;break
            nx.append(np.nan if p is None else p[0]);ny.append(np.nan if p is None else p[1])
        st['x']=nx;st['y']=ny;st=st.dropna(subset=['x'])
    return st.set_index(['net','station'])

def counts(B,st,xy,t,shift_h=0.,only_n10=False):
    t=t+shift_h*3600.;tree=cKDTree(xy);cols=['n10'] if only_n10 else ['n5','n10','n20','n10w5','n10w20','n30w','lead10','lead20']
    out={c:np.full(len(B),np.nan if c.startswith('lead') else 0,dtype=np.float32 if c.startswith('lead') else np.int32) for c in cols}
    b0=((B.bin_start-T0).dt.total_seconds()).values;b1=b0+1800
    for (net,s),ix in B.groupby(['net','station']).indices.items():
        if (net,s) not in st.index:
            for c in cols: out[c][ix]=-1 if not c.startswith('lead') else np.nan
            continue
        x0,y0=st.loc[(net,s),['x','y']].values;sel=np.array(tree.query_ball_point([x0,y0],30000),dtype=np.int64)
        if not len(sel): continue
        d=np.hypot(xy[sel,0]-x0,xy[sel,1]-y0);tt=t[sel];o=np.argsort(tt);tt=tt[o];d=d[o]
        a,b=b0[ix],b1[ix]
        def cnt(r,w):
            u=tt[d<=r];return (np.searchsorted(u,b+w,side='right')-np.searchsorted(u,a-w,side='left')).astype(np.int32)
        out['n10'][ix]=cnt(10000,600)
        if only_n10: continue
        out['n5'][ix]=cnt(5000,600);out['n20'][ix]=cnt(20000,600);out['n10w5'][ix]=cnt(10000,300);out['n10w20'][ix]=cnt(10000,1200);out['n30w'][ix]=cnt(30000,1800)
        for r,c in ((10000,'lead10'),(20000,'lead20')):
            u=tt[d<=r];k=np.searchsorted(u,a-3600,side='left');ok=(k<len(u));first=np.where(ok,u[np.minimum(k,len(u)-1)],np.inf);hit=first<=b
            out[c][ix]=np.where(hit,a-first,np.nan).astype(np.float32)
    return pd.DataFrame(out,index=B.index)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--shift-hours',type=float,default=0.);ap.add_argument('--relocate',type=int,default=None);ap.add_argument('--only-n10',action='store_true')
    a=ap.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    B=pd.read_parquet(BINS,columns=['net','station','bin_start']);B['station']=B.station.astype(str)
    xy,t=flashes();st=stations(a.relocate);C=counts(B,st,xy,t,a.shift_hours,a.only_n10)
    name='conteos' if a.shift_hours==0 and a.relocate is None else f'conteos_shift{a.shift_hours:+g}h' if a.relocate is None else f'conteos_reloc{a.relocate}'
    C.to_parquet(OUT/f'{name}{SUF}.parquet');print(name,len(C),{c:int((C[c]>0).sum()) for c in C if not c.startswith('lead')},flush=True)

if __name__=='__main__': main()
