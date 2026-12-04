"""Protocol v2, Q3 (secondary): scaling of autumn (SON) 30-min extremes at coastal stations with the SST of the
previous day at the nearest sea pixel (OISST v2.1 0.25 deg). 'Coastal' = nearest sea-pixel centre <= 32.5 km
(DESVIACIONES_v2 D3.7). Same estimator as c_escalado (equal-count bins, P99, one/two segments by BIC,
200 day-bootstrap replicates). Refuses to run unless the negative controls passed.

usage: python c_q3_sst.py
"""
from pathlib import Path
import glob,json,sys
import numpy as np
import pandas as pd
import xarray as xr
from scipy.spatial import cKDTree
from pyproj import Transformer
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
CONV=c.CONV;SST=CONV/'data/raw/sst_oisst_regional';TO=Transformer.from_crs(4326,3035,always_xy=True)

def sst_daily():
    parts=[xr.open_dataset(f)['sst'] for f in sorted(glob.glob(str(SST/'anual'/'oisst_v21_*_regional.nc')))]
    d26=sorted(glob.glob(str(SST/'diario_2026'/'oisst_v21_*_regional.nc')))
    if d26: parts.append(xr.concat([xr.open_dataset(f)['sst'] for f in d26],dim='time'))
    return xr.concat(parts,dim='time').sortby('time')

def main():
    ctl=json.loads((c.OUT/'controles.json').read_text(encoding='utf-8'))
    if not ctl.get('all_passed'): raise SystemExit('Controles negativos NO superados')
    s=sst_daily();la,lo=np.meshgrid(s.lat.values,s.lon.values,indexing='ij');sea=np.isfinite(s.isel(time=0).values)
    px,py=TO.transform(lo[sea],la[sea]);tree=cKDTree(np.column_stack([px,py]));ii,jj=np.where(sea)
    T=c.load();T=T[T.season=='SON'];res={}
    for net in ('xema','avamet'):
        st=pd.read_csv(c.R/'a_intervalos'/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon'])
        x,y=TO.transform(st.lon.values,st.lat.values);dist,k=tree.query(np.column_stack([x,y]))
        st['coastal']=dist<=32500;st['pi']=ii[k];st['pj']=jj[k];st=st[st.coastal].set_index('station')
        G=T[(T.net==net)&T.station.isin(st.index)].copy()
        tday=(G.day-pd.Timedelta(days=1)).values.astype('datetime64[D]')
        ti=pd.Index(s.time.values.astype('datetime64[D]')).get_indexer(tday)
        arr=s.values;ok=ti>=0;val=np.full(len(G),np.nan)
        val[ok]=arr[ti[ok],st.loc[G.station[ok],'pi'].values,st.loc[G.station[ok],'pj'].values];G['sst']=val;G=G[G.sst.notna()]
        reg={'xema':'ES51','avamet':'ES52'}[net];c._K=float(ctl.get('D6_calibration',{}).get(reg,{}).get('k',1.0))   # D6
        res[f'{reg}|SON|coastal|pooled']=dict(c.cell(G.sst.values,G.p30.values,G.day.values),stations=int(G.station.nunique()))
        S=G[G.type_radar.isin(['convective','stratiform'])]
        for k in ('convective','stratiform'):
            m=S[S.type_radar==k];res[f'{reg}|SON|coastal|radar|{k}']=c.cell(m.sst.values,m.p30.values,m.day.values)
    (c.OUT/'q3_sst.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8');print('ok')

if __name__=='__main__': main()
