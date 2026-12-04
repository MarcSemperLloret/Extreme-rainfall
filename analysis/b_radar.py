"""Protocol v2, step B1: radar rain type for wet 30-min intervals, 2013-2023.

For each wet interval (step A) of a gauge inside its region (XEMA: ES51, AVAMET: ES52), take the OPERA
frames whose midpoint falls inside the interval and the maximum DBZH (QIND available, not nodata; observed cells without echo count as -99 dBZ) over
the radar cells within 6 km of the gauge. Frames count only if they contain the region's core radars
(article 8 network rule); intervals with no such frame are 'unclassified'.
  convective  max >= 45 dBZ;   stratiform  max < 35 dBZ;   ambiguous otherwise (35-45 dBZ).
The article 8 frame reader (validacion_medoc_v7.read_frames) is reused; only the masked reflectivity
field is added to each frame. Sensitivity thresholds 40 and 50 dBZ are derived later from the stored max.

usage: python b_radar.py
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import glob,inspect,json,sys,warnings
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
warnings.filterwarnings('ignore')
CONV=Path(__file__).resolve().parents[1]/'preprocessing/observations'
sys.path.insert(0,str(CONV/'scripts'))
import validacion_medoc_v7 as v

A=CONV/'results/art9_escalado/a_intervalos';OUT=CONV/'results/art9_escalado/b_radar'
REG={'xema':'ES51','avamet':'ES52'};RADIUS=6000.
_patched=False;_gauges=None

def patch():
    global _patched
    if _patched: return
    src=inspect.getsource(v.read_frames)
    old="out.append(dict(mid=mid,"
    assert src.count(old)==1
    src=src.replace(old,"out.append(dict(zc=np.where(ok,z,np.where(obs,-99.,np.nan)).astype(np.float32),mid=mid,")   # observed without echo (undetect) -> -99 dBZ
    exec(src,v.__dict__);_patched=True

def gauges():
    """Gauge -> region code, crop-relative indices of radar cells within 6 km (EPSG:3035 distances)."""
    global _gauges
    if _gauges is not None: return _gauges
    S=v.static();r0,r1,c0,c1=S['crop'];X=S['X'][r0:r1,c0:c1];Y=S['Y'][r0:r1,c0:c1];reg=S['region'][r0:r1,c0:c1]
    tree=cKDTree(np.column_stack([X.ravel(),Y.ravel()]));out={}
    for net,code in REG.items():
        st=pd.read_csv(A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon'])
        gx,gy=S['to3035'].transform(st.lon.values,st.lat.values);ri=v.REGIONS.index(code)
        for s,x,y in zip(st.station,gx,gy):
            idx=tree.query_ball_point([x,y],RADIUS)
            if not idx: continue
            ii=np.array(idx);rr,cc=np.unravel_index(ii,X.shape)
            j=int(tree.query([x,y])[1]);inside=reg.ravel()[j]==ri            # gauge cell must belong to the region
            if inside: out[(net,s)]=(code,rr,cc)
    _gauges=out;return out

def day(args):
    d,rows=args;patch();G=gauges()
    frames=v.radar_day(d)
    res=[]
    for r in rows.itertuples():
        g=G.get((r.net,r.station))
        if g is None: continue
        code,rr,cc=g;b0=pd.Timestamp(r.bin_start);b1=b0+pd.Timedelta(minutes=30)
        fs=[f for f in frames if b0<=pd.Timestamp(f['mid'])<b1]
        fv=[f for f in fs if v.CORE[code]<=set(f['nodes'])]
        if not fv: res.append((r.net,r.station,r.bin_start,np.nan,len(fs),0));continue
        mx=np.nanmax([np.nanmax(f['zc'][rr,cc]) if np.isfinite(f['zc'][rr,cc]).any() else np.nan for f in fv]) if fv else np.nan
        res.append((r.net,r.station,r.bin_start,mx,len(fs),len(fv)))
    return res

def main():
    OUT.mkdir(parents=True,exist_ok=True);G=gauges()
    print('gauges inside regions with radar cells:',{n:sum(1 for k in G if k[0]==n) for n in REG},flush=True)
    W=[]
    for net in REG:
        for f in sorted(glob.glob(str(A/net/'humedos_*.parquet'))):
            w=pd.read_parquet(f,columns=['station','bin_start']);w['station']=w.station.astype(str);w['net']=net
            W.append(w[(w.bin_start>='2013-01-01')&(w.bin_start<'2024-01-01')])
    W=pd.concat(W);W=W[[ (n,s) in G for n,s in zip(W.net,W.station)]]
    W['day']=W.bin_start.dt.strftime('%Y-%m-%d');jobs=list(W.groupby('day'))
    print('wet intervals to classify',len(W),'days',len(jobs),flush=True)
    out=[]
    with ProcessPoolExecutor(6) as ex:
        for i,res in enumerate(ex.map(day,jobs,chunksize=4)):
            out+=res
            if i%250==0: print(i,len(out),flush=True)
    df=pd.DataFrame(out,columns=['net','station','bin_start','zmax','frames','frames_core'])
    df['type']=np.where(df.zmax>=45,'convective',np.where(df.zmax<35,'stratiform',np.where(df.zmax.notna(),'ambiguous','unclassified')))
    df.to_parquet(OUT/'tipo_radar.parquet',index=False);print(df.groupby(['net','type']).size().to_string())

if __name__=='__main__': main()
