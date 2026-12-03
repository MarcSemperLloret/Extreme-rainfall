"""Reader for the OPERA CIRRUS maximum-reflectivity composite (1 km, from 2024-07-01) as stored by
manuscrito8/conveccion/scripts/descargar_radar_opera_integral.py (daily HDF5, regional window 34-43N 5W-4E).

Conventions (see ../README.md, 'Notas de datos'):
- each frame is the MAXIMUM over the 10 min ending at its nominal time (start/end in dataset_tags);
- frames are published every 5 min and overlap; only frames whose nominal minute ends in 0 are used. They tile
  time without overlap, and avoid the frames for which Spanish radar data are advected (pysteps) by Meteo-France;
- 2024-2025 come from COGs, 2026 from ODIM (half-pixel corrected, undetect -> NaN); both share one geometry;
- values: finite dBZ = echo; NaN = observed without echo ('undetect'); nodata (-9999000) = not covered.
  Returned arrays use: dBZ for echo, -99 for observed without echo, NaN for not covered.
- the per-frame 'nodes' list is NOT used to decide coverage (it is unreliable in CIRRUS; see diag_vacios.py).
No statistic involving gauges or lightning is computed here.
"""
from pathlib import Path
from datetime import datetime,timedelta
import json
import h5py
import numpy as np
from pyproj import CRS,Transformer

BASE=Path(__file__).resolve().parents[2]/'manuscrito8/conveccion'
DATA=BASE/'data/processed/radar_opera_integral'
SHAPE=(1093,909)                       # CIRRUS regional window
T0=datetime(2024,7,1)                  # first day of the CIRRUS composite
_GEOM=None

def geometry():
    """Common CIRRUS geometry (taken from 2025-06-01): transform, CRS and pixel-centre coordinates (EPSG:3035)."""
    global _GEOM
    if _GEOM is None:
        with h5py.File(DATA/'2025'/'2025-06-01.h5','r') as h:
            g=[g for g in h.values() if tuple(json.loads(g.attrs['grid_json'])['shape'][1:])==SHAPE][0];gj=json.loads(g.attrs['grid_json'])
        a,_,x0,_,e,y0=gj['transform'][:6];crs=CRS.from_wkt(gj['crs']);rr,cc=np.indices(SHAPE)
        lon,lat=Transformer.from_crs(crs,'EPSG:4326',always_xy=True).transform(x0+(cc+0.5)*a,y0+(rr+0.5)*e)
        X,Y=Transformer.from_crs('EPSG:4326','EPSG:3035',always_xy=True).transform(lon,lat)
        _GEOM=dict(transform=(a,x0,e,y0),crs=crs,lon=lon,lat=lat,X=X,Y=Y)
    return _GEOM

def _same_geometry(gj):
    a,_,x0,_,e,y0=gj['transform'][:6];A,X0,E,Y0=geometry()['transform']
    return tuple(gj['shape'][1:])==SHAPE and abs(a-A)<1e-6 and abs(e-E)<1e-6 and abs(x0-X0)<1 and abs(y0-Y0)<1

def read_day_file(path,lo,hi):
    """Measured (minute % 10 == 0) CIRRUS frames whose 10-min window midpoint lies in [lo, hi)."""
    out=[]
    if not path.exists(): return out
    with h5py.File(path,'r') as h:
        for g in h.values():
            gj=json.loads(g.attrs['grid_json'])
            if not _same_geometry(gj): continue
            nd=float(g.attrs['nodata']);n=int(g.attrs['committed_frames'])
            keys=list(g['source_key'].asstr()[:n]);sel=[]
            for i,k in enumerate(keys):
                stamp=k.split('@')[1];nominal=datetime.strptime(stamp,'%Y%m%dT%H%M')
                if nominal.minute%10: continue
                m=json.loads(g['metadata_json'][i])['dataset_tags']
                if 'startdate' in m:
                    s=datetime.strptime(m['startdate']+m['starttime'],'%Y%m%d%H%M%S');en=datetime.strptime(m['enddate']+m['endtime'],'%Y%m%d%H%M%S')
                else:   # ODIM-sourced 2026 frames: window = 10 min ending at the nominal time (dataset1/what of 2026-01-01T0000: 23:50:01-00:00:00)
                    en=nominal;s=nominal-timedelta(minutes=10)+timedelta(seconds=1)
                mid=s+(en-s)/2
                if lo<=mid<hi: sel.append((i,s,en,mid,k))
            if not sel: continue
            vals=g['values'][[x[0] for x in sel],0]
            for (i,s,en,mid,k),z in zip(sel,vals):
                zc=np.where(z==nd,np.nan,np.where(np.isnan(z),-99.,z)).astype(np.float32)
                out.append(dict(start=s,end=en,mid=mid,key=k,z=zc))
    return out

def frames_day(day):
    """All measured frames whose midpoint falls on the UTC day (the last ones come from the next file)."""
    d0=datetime.strptime(day,'%Y-%m-%d');d1=d0+timedelta(days=1)
    p=lambda d:DATA/f'{d:%Y}'/f'{d:%Y-%m-%d}.h5'
    fr=read_day_file(p(d0),d0,d1)+read_day_file(p(d1),d0,d1)
    seen=set();res=[]
    for f in sorted(fr,key=lambda f:f['mid']):
        if f['key'] in seen: continue
        seen.add(f['key']);res.append(f)
    return res

def cells_within(lon,lat,radius_m):
    """Row/column indices of CIRRUS pixel centres within radius_m (EPSG:3035 distance) of a point."""
    G=geometry();x,y=Transformer.from_crs('EPSG:4326','EPSG:3035',always_xy=True).transform(lon,lat)
    d=np.hypot(G['X']-x,G['Y']-y);return np.where(d<=radius_m)
