"""Satellite detectors versus OPERA intense echo, western Mediterranean (protocol v7).

Steps:  extraer --desde --hasta     CLAAS and GridSat unit-hour tables (blind: >2016 needs a frozen model)
        entrenar                    completeness guard, R0/R1/R2/R3 calibration, selection, freeze once
        evaluar                     omission, commission, box detection, daily skill by region x period x season
        prueba --dia --salida       development days only, for code checks

Unit: 20 km box x NUTS-2 region x UTC hour. Omission and commission are measured cell by cell with the
original (uncalibrated) detectors and fixed distance tolerances; calibrated factors only feed the
secondary daily metrics. CLAAS readers, parallax and quality masks are reused from
calibracion_satelite_radar_20261010.py, where they were verified against the development files.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from datetime import datetime,timedelta
import argparse,hashlib,json,pickle,sys
import numpy as np
import pandas as pd
import h5py
from scipy.ndimage import label
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from pyproj import Transformer
from shapely import contains_xy
from shapely.geometry import shape
from shapely.ops import unary_union

sys.path.insert(0,str(Path(__file__).resolve().parent))
import calibracion_satelite_radar_20261010 as v6   # verified CLAAS readers, parallax, masks, sza
from diagnosticar_paralaje import Geometry

BASE=v6.BASE
PROTOCOL=BASE/'config/prueba_calibracion_satelite_radar_v7f.json'
CORE_T=(40,45,50)   # v7d candidate convective-core thresholds (dBZ)
P=json.loads(PROTOCOL.read_text(encoding='utf-8'))
OUT=BASE/'results/validacion_medoc_v7'
FROZEN=OUT/'modelo_congelado.json'
AUDIT=BASE/'results/auditoria_cobertura_radar_regiones_20261011_v1'
GRIDSAT=BASE/'data/raw/gridsat_b1_medoc'
GRID='grid_9834313a041d711e';REGIONS=list(P['domain']['regions']);CORE={k:set(v) for k,v in P['domain']['core_network'].items()}
BOX_M=20000;MATCH_S=450;TOL_CLAAS=4000.;TOL_GS=5000.;SUPPORT=0.8
TRAIN_END='2016-12-31';TEST_END='2022-12-31'
DEV=set(P['development_days_excluded']);RESERVED={'2019-09-05','2019-09-11','2019-09-12','2019-09-13','2019-09-14'}
FEATURES=v6.FEATURES;PRIME={'Meteosat-10','Meteosat-11'}
# (BTD threshold K, parallax correction, tolerance m); R3c primary without parallax (v7c diagnostic)
GS_RULES={'R3c':(-2.5,False,5000.),'R3a':(2.5,False,5000.),'R3c_par':(-2.5,True,5000.),'R3c_tol15':(-2.5,False,15000.)}   # v7c
PROFILE=json.loads((BASE/'config/perfil_climatologico_era5_2004_2013.json').read_text(encoding='utf-8'))['profiles']

def cloud_height(tb,month):
    """Cloud-top height (m) from Tb11 with the monthly climatological profile (v7b)."""
    pr=PROFILE[str(month)];t=np.array(pr['t_K']);z=np.array(pr['z_m']);g=0.0065
    h=np.interp(-tb,-t,z)   # t decreases with height
    h=np.where(tb<t[-1],z[-1]+(t[-1]-tb)/g,h);h=np.where(tb>t[0],z[0]-(tb-t[0])/g,h)
    return np.clip(h,0,14000)

@lru_cache(1)
def msg_geometry():
    import xarray as xr
    with xr.open_dataset(BASE/'data/processed/claas/ctx_20181019_valencia_ampliado.nc',decode_timedelta=False) as d:
        return Geometry(dict(d.projection.attrs))
SEASON={12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'}
MIN_DAYS,MIN_ACTIVE=15,200

def sha(p): return v6.sha(p)

# ------------------------------------------------------------------ static geometry
@lru_cache(1)
def static():
    g=h5py.File(BASE/'data/processed/radar_opera_integral/2018/2018-10-19.h5','r')[GRID]
    grid=json.loads(g.attrs['grid_json']);a,_,x0,_,e,y0=grid['transform'];nr,nc=grid['shape'][1:];rr,cc=np.indices((nr,nc))
    lon,lat=Transformer.from_crs(grid['crs'],4326,always_xy=True).transform(x0+(cc+.5)*a,y0+(rr+.5)*e)
    to3035=Transformer.from_crs(4326,3035,always_xy=True);X,Y=to3035.transform(lon,lat)
    region=np.full((nr,nc),-1,np.int8)
    for i,k in enumerate(REGIONS):
        geo=json.loads((BASE/f'data/raw/geografia/{k}_NUTS2021_01M.geojson').read_text(encoding='utf-8'))
        poly=unary_union([shape(f['geometry']) for f in (geo['features'] if 'features' in geo else [geo])])
        inside=contains_xy(poly,lon,lat);common=np.load(AUDIT/f'mascara_comun_{k}_2014_2022.npy')
        assert common.size==inside.sum(),f'mask size mismatch {k}'
        sel=np.zeros_like(inside);sel[inside]=common;region[sel&(region<0)]=i
    box=(np.floor(X/BOX_M).astype(np.int64)*10000+np.floor(Y/BOX_M).astype(np.int64))
    unit=np.full((nr,nc),-1,np.int64);units=[]
    keys=sorted({(int(region[r,c]),int(box[r,c])) for r,c in zip(*np.where(region>=0))})
    idx={k:i for i,k in enumerate(keys)}
    for r,c in zip(*np.where(region>=0)): unit[r,c]=idx[(int(region[r,c]),int(box[r,c]))]
    centre={}
    for i,(rg,b) in enumerate(keys):
        m=unit==i;centre[i]=(float(lon[m].mean()),float(lat[m].mean()))
    ys,xs=np.where(region>=0);crop=(max(ys.min()-25,0),ys.max()+26,max(xs.min()-25,0),xs.max()+26)
    return dict(grid=grid,a=a,e=e,x0=x0,y0=y0,shape=(nr,nc),region=region,unit=unit,units=keys,centre=centre,crop=crop,
                X=X,Y=Y,to_grid=Transformer.from_crs(4326,grid['crs'],always_xy=True),to3035=to3035,cellarea=abs(a*e)/1e6)

# ------------------------------------------------------------------ radar
def read_frames(path,lo,hi):
    S=static();r0,r1,c0,c1=S['crop'];out=[]
    if not path.exists(): return out
    with h5py.File(path,'r') as f:
        if GRID not in f: return out
        g=f[GRID];nodata=float(g.attrs['nodata']);meta=[json.loads(m) for m in g['metadata_json'][:]]
        keep=[]
        for i,m in enumerate(meta):
            t=m['dataset_tags'];s=datetime.strptime(t['startdate']+t['starttime'],'%Y%m%d%H%M%S');en=datetime.strptime(t['enddate']+t['endtime'],'%Y%m%d%H%M%S')
            mid=s+(en-s)/2
            if lo<=mid<hi: keep.append((i,m,s,en,mid))
        if not keep: return out
        vals=g['values'][[k[0] for k in keep],:,r0:r1,c0:c1]
    reg=S['region'][r0:r1,c0:c1];uni=S['unit'][r0:r1,c0:c1]
    for j,(i,m,s,en,mid) in enumerate(keep):
        t=m['dataset_tags'];z,q=vals[j];nodes={k[4:] for k in t.get('nodes','').split(',')}
        obs=np.isfinite(z)&(z!=nodata)
        if t.get('undetect') is not None: obs|=(z==float(t['undetect']))
        if str(m['band_tags'][0].get('undetect','')).lower()=='nan': obs|=np.isnan(z)
        valid={k:bool(CORE[k]<=nodes and obs[reg==ri].mean()>=.9) for ri,k in enumerate(REGIONS)}
        ok=np.isfinite(z)&(z!=nodata)&np.isfinite(q)&(q>=0)&(q<=1);lab,n=label(ok&(z>=35),structure=np.ones((3,3)))
        intense=np.zeros_like(ok)
        if n:
            sizes=np.bincount(lab.ravel());k=sizes>=4;k[0]=False;intense=k[lab]
        cores={}
        for T in CORE_T:
            lb,nn=label(ok&(z>=T),structure=np.ones((3,3)));cm=np.zeros_like(ok)
            if nn:
                sz=np.bincount(lb.ravel());kk=sz>=4;kk[0]=False;cm=kk[lb]
            cores[T]=cm
        zz=np.where(np.isfinite(z)&(z!=nodata),z,-99.)   # exploratory commission classes (exploratorio_comision_v1)
        out.append(dict(mid=mid,start=s,end=en,valid=valid,intense=intense,cores=cores,z20=zz>=20,z5=zz>=5,nodes=sorted(nodes)))
    return out

def radar_day(day):
    """Frames whose midpoint falls on the UTC day; the last one comes from the next file."""
    d0=datetime.strptime(day,'%Y-%m-%d');d1=d0+timedelta(days=1)
    p=lambda d:BASE/f'data/processed/radar_opera_integral/{d:%Y}/{d:%Y-%m-%d}.h5'
    fr=read_frames(p(d0),d0,d1)+read_frames(p(d1),d0,d1)
    fr.sort(key=lambda f:f['mid']);return fr

def valid_hours(frames):
    hours={}
    for f in frames: hours.setdefault(f['mid'].replace(minute=0,second=0,microsecond=0),[]).append(f)
    return {h:fs for h,fs in hours.items() if len(fs)==4}

# ------------------------------------------------------------------ cell-level matching
def match(intense_xy,intense_unit,det_xy,det_unit,det_area,tol,cellarea,valid_units):
    """Per unit: echo area, covered echo area, detected area, detected area near echo (one instant)."""
    res={}
    ev=np.isin(intense_unit,valid_units);dv=np.isin(det_unit,valid_units)
    if ev.any():
        if len(det_xy):
            d,_=cKDTree(det_xy).query(intense_xy[ev],distance_upper_bound=tol);cov=np.isfinite(d)
        else: cov=np.zeros(ev.sum(),bool)
        for u,c in zip(intense_unit[ev],cov):
            r=res.setdefault(int(u),[0.,0.,0.,0.]);r[0]+=cellarea;r[1]+=cellarea*c
    if dv.any():
        if len(intense_xy):
            d,_=cKDTree(intense_xy).query(det_xy[dv],distance_upper_bound=tol);near=np.isfinite(d)
        else: near=np.zeros(dv.sum(),bool)
        for u,a_,nr in zip(det_unit[dv],det_area[dv],near):
            r=res.setdefault(int(u),[0.,0.,0.,0.]);r[2]+=a_;r[3]+=a_*nr
    return res

def frame_echo(f,T=None):
    """Intense echo (T=None, >=35 dBZ) or convective cores (T in CORE_T) as projected points and units."""
    S=static();r0,r1,c0,c1=S['crop'];m=f['intense'] if T is None else f['cores'][T]
    X=S['X'][r0:r1,c0:c1][m];Y=S['Y'][r0:r1,c0:c1][m];U=S['unit'][r0:r1,c0:c1][m]
    return np.column_stack([X,Y]),U

def valid_unit_ids(fs):
    """Units whose region is valid in every frame of the hour (protocol v7 valid_hour)."""
    S=static();ok=[ri for ri,k in enumerate(REGIONS) if all(f['valid'][k] for f in fs)]
    return np.array([i for i,(rg,b) in enumerate(S['units']) if rg in ok],dtype=np.int64)

def claas_table(day,frames,dev=False):
    c=v6.claas_day_dev(day) if dev else v6.claas_day_tar(day)
    if c is None: return None
    S=static();thermal,known=v6.masks(c);geo=Geometry(c['proj'])
    near=np.isfinite(c['lat'])&(c['lat']>=33.5)&(c['lat']<=43.5)&(c['lon']>=-5.5)&(c['lon']<=4.5)
    yy,xx=np.where(near);lat0,lon0,area0,acq0=c['lat'][yy,xx],c['lon'][yy,xx],c['pixel_area'][yy,xx],c['acq'][yy,xx]
    nominal=c['nominal'].astype('datetime64[s]').astype('int64');slots={}
    def slot(s):
        if s in slots: return slots[s]
        th=thermal[s][yy,xx];kn=known[s][yy,xx];h=np.where(th,c['cth'][s][yy,xx],0.0)
        lo,la,_=geo.correct(lon0,lat0,h);gx,gy=S['to_grid'].transform(lo,la);px,py=S['to3035'].transform(lo,la)
        col=np.floor((gx-S['x0'])/S['a']).astype(int);row=np.floor((gy-S['y0'])/S['e']).astype(int)
        ins=(row>=0)&(row<S['shape'][0])&(col>=0)&(col<S['shape'][1]);u=np.full(len(row),-1)
        u[ins]=S['unit'][row[ins],col[ins]]
        slots[s]=dict(u=u,x=px,y=py,t=nominal[s]+acq0,known=kn,thermal=th,area=area0,ctt=np.where(th,c['ctt'][s][yy,xx],np.nan),
                      cth=np.where(th,c['cth'][s][yy,xx],np.nan),ctp=np.where(th,c['ctp'][s][yy,xx],np.nan),cloudy=c['cma'][s][yy,xx]==1)
        return slots[s]
    rows=[];minctt={}
    for hstart,fs in valid_hours(frames).items():
        acc={};feat={};vu=valid_unit_ids(fs)
        if not len(vu): continue
        for f in fs:
            mid=np.datetime64(f['mid']).astype('datetime64[s]').astype('int64')
            lo=np.datetime64(f['start']).astype('datetime64[s]').astype('int64');hi=np.datetime64(f['end']).astype('datetime64[s]').astype('int64')
            s=int(np.argmin(np.abs(nominal+np.nanmedian(acq0)-mid)));sp=slot(s)
            ok=(np.abs(sp['t']-mid)<=MATCH_S)&(sp['t']>=lo)&(sp['t']<=hi)
            exy,eu=frame_echo(f);pxy=np.column_stack([sp['x'],sp['y']])
            for rule,thr in (('R0',225.),('R1',241.)):
                det=ok&sp['thermal']&(sp['ctt']<thr)
                for u,r in match(exy,eu,pxy[det],sp['u'][det],sp['area'][det]*0.25,TOL_CLAAS,S['cellarea']*0.25,vu).items():
                    a=acc.setdefault(u,{}).setdefault(rule,[0.,0.,0.,0.]);a[:]=[x+y for x,y in zip(a,r)]
            inu=ok&np.isin(sp['u'],vu)
            for u in np.unique(sp['u'][inu]):
                m=inu&(sp['u']==u);ft=feat.setdefault(int(u),dict(tot=0.,kn=0.,a225=0.,a241=0.,a253=0.,ctt=[],cth=[],ctp400=0.,cloudy=0.,slots=set()))
                ft['tot']+=sp['area'][m].sum();k=m&sp['known'];ft['kn']+=sp['area'][k].sum();th=k&sp['thermal']
                for thr in (225,241,253): ft[f'a{thr}']+=sp['area'][th&(sp['ctt']<thr)].sum()
                ft['ctt']+=list(sp['ctt'][th]);ft['cth']+=list(sp['cth'][th]);ft['ctp400']+=sp['area'][th&(sp['ctp']<400)].sum()
                ft['cloudy']+=sp['area'][k&sp['cloudy']].sum();ft['slots'].add(s)
                if th.any(): minctt[(int(u),s)]=float(np.nanmin(sp['ctt'][th]))
        for u in set(acc)|set(feat):
            rg,b=S['units'][u];ft=feat.get(u);r0=acc.get(u,{}).get('R0',[0.,0.,0.,0.]);r1=acc.get(u,{}).get('R1',[0.,0.,0.,0.])
            row=dict(day=day,hour=hstart.hour,region=REGIONS[rg],box=b,unit=u,radar_at=r0[0],
                     cov_R0=r0[1],det_R0=r0[2],near_R0=r0[3],cov_R1=r1[1],det_R1=r1[2],near_R1=r1[3])
            if ft and ft['kn']>0:
                kn=ft['kn'];ctt=np.array(ft['ctt'])
                row.update(support=ft['kn']/ft['tot'],at225=ft['a225']*.25,at241=ft['a241']*.25,at253=ft['a253']*.25,
                    f225=ft['a225']/kn,f241=ft['a241']/kn,f253=ft['a253']/kn,ctt_min=float(np.nanmin(ctt)) if len(ctt) else np.nan,
                    ctt_p10=float(np.nanpercentile(ctt,10)) if len(ctt) else np.nan,ctt_sd=float(np.nanstd(ctt,ddof=1)) if len(ctt)>1 else np.nan,
                    cth_max=float(np.nanmax(ft['cth'])) if len(ft['cth']) else np.nan,f_ctp400=ft['ctp400']/kn,f_cloudy=ft['cloudy']/kn,n_slots=len(ft['slots']))
                cl=[minctt.get((u,s-2),np.nan)-minctt.get((u,s),np.nan) for s in ft['slots']]
                row['cooling30']=float(np.nanmax(cl)) if np.isfinite(cl).any() else np.nan
            else: row['support']=0.
            lon,lat=S['centre'][u];row['sza']=v6.sza(lon,lat,hstart+timedelta(minutes=30))
            row['platform']=str(c['platform'][0]);rows.append(row)
    df=pd.DataFrame(rows)
    if len(df): df['tags']=json.dumps(c['tags']);df['claas_slots_skipped']=len(c.get('skipped_slots',[]))
    return df

def gridsat_table(day,frames):
    S=static();rows=[];skipped=0;vh=valid_hours(frames)
    for hh in range(0,24,3):
        hstart=datetime.strptime(day,'%Y-%m-%d')+timedelta(hours=hh);p=GRIDSAT/day[:4]/f"gridsat_{day.replace('-','')}{hh:02d}.npz"
        if hstart not in vh or not p.exists(): continue
        f=min(vh[hstart],key=lambda f:abs((f['mid']-(hstart+timedelta(minutes=12))).total_seconds()))
        vu=valid_unit_ids(vh[hstart])
        if not len(vu): continue
        z=np.load(p);meta=json.loads(p.with_suffix('.json').read_text(encoding='utf-8'))
        raw=meta['satname_raw'];n=len(meta['satlon']);w=len(raw)//n;names=[raw[k*w:(k+1)*w].strip('\x00 ') for k in range(n)]
        sid=z['satid_ir'].astype(int);sid=np.where(sid<0,sid+256,sid)//15
        sat=np.array([names[s] if s<n else 'missing' for s in sid.ravel()]).reshape(sid.shape)
        ir,wv=z['irwin_cdr'],z['irwvp']
        if np.isnan(ir).mean()>.5 or np.isnan(wv).mean()>.5: skipped+=1;continue
        lat,lon=np.meshgrid(z['lat'],z['lon'],indexing='ij')
        def place(lo,la):
            gx,gy=S['to_grid'].transform(lo,la);px,py=S['to3035'].transform(lo,la)
            col=np.floor((gx-S['x0'])/S['a']).astype(int);row=np.floor((gy-S['y0'])/S['e']).astype(int)
            ins=(row>=0)&(row<S['shape'][0])&(col>=0)&(col<S['shape'][1]);u=np.full(la.shape,-1);u[ins]=S['unit'][row[ins],col[ins]]
            return px,py,u
        hgt=cloud_height(np.nan_to_num(ir,nan=300.),hstart.month)
        clo,cla,_=msg_geometry().correct(lon,lat,hgt);geo={False:place(lon,lat),True:place(clo,cla)}
        px,py,u=geo[False]
        good=np.isin(sat,list(PRIME))&np.isfinite(ir)&np.isfinite(wv)
        area=(0.07*111.32)**2*np.cos(np.deg2rad(lat));exy,eu=frame_echo(f);acc={}
        for rule,(t,par,tol) in GS_RULES.items():
            qx,qy,qu=geo[par];det=good&((wv-ir)>t)
            for uu,r in match(exy,eu,np.column_stack([qx[det],qy[det]]),qu[det],area[det],tol,S['cellarea'],vu).items():
                acc.setdefault(uu,{})[rule]=r
        cover={int(x):float(area[good&(u==x)].sum()) for x in np.unique(u[good&np.isin(u,vu)])}
        plat=pd.Series(sat[good&np.isin(u,vu)]).mode()
        for uu in set(cover)|set(acc):
            rg,b=S['units'][uu];r={**{k:acc.get(uu,{}).get(k,[0.,0.,0.,0.]) for k in GS_RULES}}
            rows.append(dict(day=day,hour=hh,region=REGIONS[rg],box=b,unit=uu,echo=r['R3c'][0],gs_area=cover.get(uu,0.),
                **{f'{k}_{n}':r[k][i] for k in GS_RULES for i,n in enumerate(['echo','cov','det','near'])},gs_platform=str(plat.iloc[0]) if len(plat) else ''))
    df=pd.DataFrame(rows)
    if len(df): df['gs_images_skipped']=skipped
    return df

def day_tables(day,dev=False):
    frames=radar_day(day)
    if not frames: return None,None
    return claas_table(day,frames,dev),gridsat_table(day,frames)

# ------------------------------------------------------------------ extraction
def check_frozen():
    if not FROZEN.exists(): return False
    fz=json.loads(FROZEN.read_text(encoding='utf-8'))
    assert sha(OUT/fz['model_file'])==fz['model_sha256'],'Frozen model changed'
    assert sha(PROTOCOL)==fz['protocol_sha256'],'Protocol changed after freezing'
    return True

def extract_one(args):
    day,folder,dev=args;tc=Path(folder)/'claas'/day[:4]/f'{day}.parquet';tg=Path(folder)/'gridsat'/day[:4]/f'{day}.parquet'
    if tc.exists() and tg.exists(): return day,'existe'
    try:
        frames=radar_day(day)
        if not frames: c=g=None
        else:
            c=None if tc.exists() else claas_table(day,frames,dev)
            g=None if tg.exists() else gridsat_table(day,frames)
    except Exception as e: return day,f'error {type(e).__name__}: {e}'
    msg=[]
    for t,df,name in ((tc,c,'claas'),(tg,g,'gridsat')):
        if t.exists(): msg.append(f'{name}=existe');continue
        if df is None: msg.append(f'{name}=sin datos');continue
        t.parent.mkdir(parents=True,exist_ok=True);df.to_parquet(t);msg.append(f'{name}={len(df)}')
    return day,' '.join(msg)

def extraer(desde,hasta,workers=6):
    if hasta>TRAIN_END and not check_frozen(): raise SystemExit('Años de prueba bloqueados: no hay modelo congelado')
    days=[str(d) for d in np.arange(np.datetime64(desde),np.datetime64(hasta)+1)]
    days=[d for d in days if d<=TEST_END and d not in RESERVED];OUT.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(workers) as ex, open(OUT/'extraccion.log','a',encoding='utf-8') as fh:
        for day,msg in ex.map(extract_one,[(d,str(OUT/'cajas'),False) for d in days],chunksize=4):
            fh.write(f'{day}\t{msg}\n');fh.flush()

def load(kind,years):
    files=[p for y in years for p in sorted((OUT/'cajas'/kind/str(y)).glob('*.parquet'))]
    df=pd.concat([pd.read_parquet(p) for p in files],ignore_index=True) if files else pd.DataFrame()
    if not len(df): return df
    df=df[~df.day.isin(DEV)&~df.day.isin(RESERVED)].copy()
    if kind=='claas': df=df[df.support>=SUPPORT]
    df['season']=pd.to_datetime(df.day).dt.month.map(SEASON);return df

# ------------------------------------------------------------------ training
def guard():
    q=json.loads(v6.QUEUE.read_text(encoding='utf-8'))
    need=[b for b in q['batches'] if '2014'<=b['start'][:4]<='2016']
    missing=[b['key'] for b in need if b['status']!='received']
    if missing: raise SystemExit(f'Entrenamiento bloqueado: bloques CLAAS no recibidos {missing}')
    log={}
    for line in (OUT/'extraccion.log').read_text(encoding='utf-8').splitlines():
        d,m=line.split('\t',1);log[d]=m
    days=[str(d) for d in np.arange(np.datetime64('2014-01-01'),np.datetime64(TRAIN_END)+1) if str(d) not in RESERVED]
    bad=[d for d in days if d not in log or log[d].startswith('error')]
    if bad: raise SystemExit(f'Entrenamiento bloqueado: {len(bad)} días sin extracción o con error, p. ej. {bad[:5]}')
    tr=load('claas',range(2014,2017));cnt=tr.groupby(['region','season']).day.nunique()
    short={f'{r}-{s}':int(cnt.get((r,s),0)) for r in REGIONS for s in ('DJF','MAM','JJA','SON') if cnt.get((r,s),0)<MIN_DAYS}
    if short: raise SystemExit(f'Entrenamiento bloqueado: región x estación con < {MIN_DAYS} días: {short}')
    return dict(days=len(days),days_without_rows=[d for d in days if '=0' in log[d] or 'sin datos' in log[d]])

def daily(df,pred):
    return df.assign(pred=pred).groupby(['region','day'])[['radar_at','pred']].sum().reset_index()

def box_csi(obs,det):
    h=(obs&det).sum();return h/max((obs|det).sum(),1)

def fit_hgb(tr):
    from sklearn.ensemble import HistGradientBoostingRegressor
    m=HistGradientBoostingRegressor(loss='poisson',max_iter=300,learning_rate=0.05,max_leaf_nodes=31,min_samples_leaf=200,random_state=20261010)
    return m.fit(tr[FEATURES],tr.radar_at)

def entrenar():
    if FROZEN.exists(): raise SystemExit('Ya hay un modelo congelado; no se reentrena')
    info=guard();tr=load('claas',range(2014,2017));main=tr.groupby('platform').day.nunique().idxmax()
    backup=sorted(tr[tr.platform!=main].day.unique());tr=tr[tr.platform==main].copy()
    months=pd.to_datetime(tr.day).dt.to_period('M');fold=months.map({m:i for i,m in enumerate(sorted(months.unique()))})%6
    cv={'R0':[],'R1':[],'R2':[]};thr_grid=np.array([0,1,2,5,10,20,50,100]);r2c={t:[] for t in thr_grid}
    for k in range(6):
        a,b=tr[fold!=k],tr[fold==k];obs=b.radar_at>0
        cv['R0'].append(box_csi(obs,b.det_R0>0));cv['R1'].append(box_csi(obs,b.det_R1>0))
        p=fit_hgb(a).predict(b[FEATURES])
        for t in thr_grid: r2c[t].append(box_csi(obs,p>t))
    r2_thr=float(max(thr_grid,key=lambda t:np.mean(r2c[t])));cv['R2']=r2c[r2_thr]
    cvm={k:float(np.mean(v)) for k,v in cv.items()};best=max(cvm,key=cvm.get)
    models={'R0':('scale','det_R0',float(tr.radar_at.sum()/max(tr.det_R0.sum(),1e-9))),
            'R1':('scale','det_R1',float(tr.radar_at.sum()/max(tr.det_R1.sum(),1e-9))),'R2':('hgb',fit_hgb(tr),r2_thr)}
    gs=load('gridsat',range(2014,2017));gs=gs[gs.gs_platform=='Meteosat-10']
    for k in GS_RULES: models[k]=('scale',f'{k}_det',float(gs[f'{k}_echo'].sum()/max(gs[f'{k}_det'].sum(),1e-9)))
    p90={r:float(np.percentile(g.groupby('day').radar_at.sum(),90)) for r,g in tr.groupby('region')}
    mf=OUT/'modelos.pkl';pickle.dump(models,open(mf,'wb'))
    fz=dict(frozen=datetime.now().isoformat(),protocol=PROTOCOL.name,selected_claas_rule=best,cv_box_csi=cvm,cv_box_csi_folds=cv,r2_threshold_km2h=r2_thr,
            extreme_day_p90_km2h=p90,train_platform=main,train_tags=sorted(tr.tags.unique()),backup_days_excluded=backup,completeness=info,
            train_unit_hours=int(len(tr)),gridsat_train_unit_hours=int(len(gs)),r3b='omitida: ERA5 no integrado antes de congelar' ,
            model_file=mf.name,model_sha256=sha(mf),protocol_sha256=sha(PROTOCOL),script_sha256=sha(Path(__file__)))
    FROZEN.write_text(json.dumps(fz,indent=1,ensure_ascii=False),encoding='utf-8');print(json.dumps({k:fz[k] for k in ['selected_claas_rule','cv_box_csi','r2_threshold_km2h']},indent=1))

# ------------------------------------------------------------------ evaluation
def predict(m,df):
    if m[0]=='scale': return df[m[1]].values*m[2]
    return m[1].predict(df[FEATURES])

def detected(rule,m,df):
    if rule=='R2': return predict(m,df)>m[2]
    return df[m[1]].values>0

NB=1000

def day_weights(n,rng):
    """Day-block bootstrap as multinomial day counts: (NB, n_days)."""
    return rng.multinomial(n,np.full(n,1/n),size=NB)

def ratios(T):
    """Metrics from summed columns [echo, cov, det, near, hit, obs, detbox]; works on vectors or bootstrap matrices."""
    E,C,D,N,H,O,P=(T[...,i] for i in range(7))
    with np.errstate(divide='ignore',invalid='ignore'):
        out=dict(pod=H/np.maximum(O,1),far=(P-H)/np.maximum(P,1),csi=H/np.maximum(O+P-H,1))
        if not np.all(np.isnan(C)):
            out['omission']=1-C/np.maximum(E,1e-9);out['commission']=np.where(D>0,1-N/np.maximum(D,1e-9),np.nan)
    return out

def columns(df,rule,kind):
    if kind=='claas':
        e=df.radar_at.values
        if rule=='R2': return e,np.full(len(df),np.nan),np.full(len(df),np.nan),np.full(len(df),np.nan)
        return e,df[f'cov_{rule}'].values,df[f'det_{rule}'].values,df[f'near_{rule}'].values
    return tuple(df[f'{rule}_{n}'].values for n in ('echo','cov','det','near'))

def daily_totals(df,rule,m,kind):
    e,c,d,n=columns(df,rule,kind);obs=e>0;dt=detected(rule,m,df)
    t=pd.DataFrame(dict(day=df.day.values,E=e,C=c,D=d,N=n,H=(obs&dt).astype(float),O=obs.astype(float),P=dt.astype(float)))
    return t.groupby('day')[['E','C','D','N','H','O','P']].sum(min_count=1)

def stratum(df,rule,m,rng,p90=None,kind='claas'):
    """Primary and secondary metrics for one stratum; day-block bootstrap on daily totals."""
    e=columns(df,rule,kind)[0];obs=e>0;days=df.day.values
    act_days=len(np.unique(days[obs]));out=dict(unit_hours=int(len(df)),active_unit_hours=int(obs.sum()),active_days=act_days,days=int(len(np.unique(days))))
    if act_days<MIN_DAYS or obs.sum()<MIN_ACTIVE: out['status']='INCONCLUSO';return out
    dtot=daily_totals(df,rule,m,kind);A=dtot.values.astype(float)
    base=ratios(np.nansum(A,axis=0) if not np.all(np.isnan(A[:,1])) else np.where(np.arange(7)==1,np.nan,np.nansum(A,axis=0)))
    W=day_weights(len(A),rng);B=W@np.nan_to_num(A)
    if np.all(np.isnan(A[:,1])): B[:,1]=np.nan
    boot=ratios(B)
    for k,v in base.items():
        out[k]=float(v);out[k+'_ci95']=np.nanpercentile(boot[k],[2.5,97.5]).tolist()
    est=predict(m,df);obscol='radar_at' if kind=='claas' else f'{rule}_echo'
    dd=df.assign(pred=est).groupby('day')[[obscol,'pred']].sum();dd.columns=['obs','pred']
    out['daily_spearman']=float(spearmanr(dd.obs,dd.pred).statistic) if dd.obs.nunique()>1 else np.nan
    out['log_bias']=float(np.log(dd.pred.sum()/dd.obs.sum())) if dd.obs.sum()>0 and dd.pred.sum()>0 else np.nan
    if p90 is not None and kind=='claas':
        big=dd.index[dd.obs>=p90]
        if len(big):
            Ab=dtot.loc[big].values.astype(float);T=np.nansum(Ab,axis=0)
            if np.all(np.isnan(Ab[:,1])): T[1]=np.nan
            out['extreme_days']=dict(n=int(len(big)),**{k:float(v) for k,v in ratios(T).items()})
    out['M1']='INCONCLUSO' if not np.isfinite(out['daily_spearman']) else ('PASA' if out['daily_spearman']>=.8 and out['csi']>=.5 else 'FALLA')
    return out

def periods(df,fz,platform_col):
    tag0=fz['train_tags'];p0=fz['train_platform']
    if platform_col=='gs_platform':
        return np.where(df.gs_platform=='Meteosat-10','T1',np.where(df.day>='2021-01-01','T3','T2'))
    newplat=df.loc[df.platform!=p0,'platform'].value_counts().idxmax() if (df.platform!=p0).any() else None
    return np.where(df.platform==p0,np.where(df.tags.isin(tag0),'T1','T3'),np.where(df.platform==newplat,np.where(df.tags.isin(tag0),'T2','T3'),'reserva'))

def paired(df,a,b,ma,mb,rng,kind_a='claas',kind_b='claas'):
    """Difference b - a in omission, commission and box CSI on the same unit-hours, day-block bootstrap."""
    TA=daily_totals(df,a,ma,kind_a);TB=daily_totals(df,b,mb,kind_b).reindex(TA.index)
    XA,XB=TA.values.astype(float),TB.values.astype(float);W=day_weights(len(XA),rng)
    def tot(X,w=None):
        T=np.nansum(X,axis=0) if w is None else w@np.nan_to_num(X)
        if np.all(np.isnan(X[:,1])): T[...,1]=np.nan
        return T
    rA,rB=ratios(tot(XA)),ratios(tot(XB));bA,bB=ratios(tot(XA,W)),ratios(tot(XB,W));out={}
    for k in ('csi','omission','commission'):
        if k in rA and k in rB:
            out[k]=dict(diff=float(rB[k]-rA[k]),ci95=np.nanpercentile(bB[k]-bA[k],[2.5,97.5]).tolist())
    return out

def exposure(df):
    g=df.assign(year=df.day.str[:4]).groupby(['region','year','season'])
    return g.apply(lambda x:pd.Series(dict(valid_unit_hours=len(x),days=x.day.nunique(),active_unit_hours=int((x.radar_at>0).sum())))).reset_index().to_dict('records')


REGIME_FILE=BASE/'results/regimenes_era5_v7e/regimenes_diarios.csv'

def capture_mix(df,rule,kind,col,scenarios,rng):
    """v7e trend implications: apparent % change of captured intense echo when class shares change (original detectors)."""
    e,c,_,_=columns(df,rule,kind)
    t=pd.DataFrame(dict(day=df.day.values,cls=df[col].values,e=e,c=c))
    g=t.groupby(['day','cls'])[['e','c']].sum().unstack(fill_value=0.0)
    E,Cv=g['e'].values,g['c'].values;Act=(E>0).astype(float);classes=list(g['e'].columns)
    def calc(Et,Ct,At):
        C=Ct/np.maximum(Et,1e-9);w=At/np.maximum(At.sum(axis=-1,keepdims=True),1e-9);base=(w*C).sum(axis=-1);res={}
        for name,(to,frm) in scenarios.items():
            w2=w.copy();fi=classes.index(frm) if frm in classes else None
            shift=np.minimum(0.10,w2[...,fi]) if fi is not None else 0*base
            for x in to:
                if x in classes: w2[...,classes.index(x)]+=shift/len(to)
            if fi is not None: w2[...,fi]-=shift
            res[name]=100*((w2*C).sum(axis=-1)/np.maximum(base,1e-9)-1)
        return res
    base=calc(E.sum(0),Cv.sum(0),Act.sum(0));W=day_weights(len(E),rng);boot=calc(W@E,W@Cv,W@Act)
    return {k:dict(apparent_change_pct=float(base[k]),ci95=np.nanpercentile(boot[k],[2.5,97.5]).tolist(),classes=classes) for k in base}

def platform_step(df,rule,m,kind,rng):
    """v7e: apparent % change of the calibrated detected area between periods (descriptive)."""
    obs=df.radar_at.values if kind=='claas' else df[f'{rule}_echo'].values
    t=pd.DataFrame(dict(day=df.day.values,per=df.period.values,o=obs,p=predict(m,df)))
    g=t.groupby(['day','per'])[['o','p']].sum().unstack(fill_value=0.0);W=day_weights(len(g),rng);out={}
    for a,b in (('T1','T2'),('T2','T3')):
        if a not in g['o'].columns or b not in g['o'].columns: out[f'{a}->{b}']='periodo ausente';continue
        def L(w,x):
            P=g['p'][x].values;O=g['o'][x].values
            return np.log(np.maximum(w@P if w is not None else P.sum(),1e-9)/np.maximum(w@O if w is not None else O.sum(),1e-9))
        base=L(None,b)-L(None,a);bs=L(W,b)-L(W,a)
        out[f'{a}->{b}']=dict(apparent_change_pct=float(100*(np.exp(base)-1)),ci95=(100*(np.exp(np.nanpercentile(bs,[2.5,97.5]))-1)).tolist())
    return out

def evaluar():
    assert check_frozen(),'Sin modelo congelado';fz=json.loads(FROZEN.read_text(encoding='utf-8'));models=pickle.load(open(OUT/fz['model_file'],'rb'))
    rng=np.random.default_rng(20261011);te=load('claas',range(2017,2023));gs=load('gridsat',range(2017,2023));gs=gs[gs.gs_platform.isin(list(PRIME))]
    te['period']=periods(te,fz,'platform');gs['period']=periods(gs,fz,'gs_platform');te=te[te.period!='reserva']
    report=dict(protocol='v7',selected_claas_rule=fz['selected_claas_rule'],period_days=te.groupby('period').day.nunique().to_dict(),results={})
    def run(df,rules,kind,label):
        res={}
        for rule in rules:
            m=models[rule];r={}
            groups=[('dominio',df)]+[(f'{a}',x) for a,x in df.groupby('region')]+[(f'{a}|{b}',x) for (a,b),x in df.groupby(['region','period'])]
            groups+=[(f'{a}|{b}',x) for (a,b),x in df.groupby(['region','season'])]+[(f'{a}|{b}|{c}',x) for (a,b,c),x in df.groupby(['region','period','season'])]
            for key,g in groups:
                reg=key.split('|')[0];r[key]=stratum(g,rule,m,rng,fz['extreme_day_p90_km2h'].get(reg) if reg in REGIONS and '|' not in key else None,kind)
            regs=[r[k] for k in REGIONS if k in r and r[k].get('status')!='INCONCLUSO']
            r['mediana_regiones']={k:float(np.median([x[k] for x in regs])) for k in ('omission','commission','pod','far','csi','daily_spearman') if regs and k in regs[0]}
            for reg in REGIONS:
                s={x:r.get(f'{reg}|{x}',{}) for x in ('JJA','SON')}
                ok=all(v and v.get('status')!='INCONCLUSO' and np.isfinite(v.get('log_bias',np.nan)) for v in s.values()) and reg in r and np.isfinite(r[reg].get('log_bias',np.nan))
                r[f'{reg}|M3']='INCONCLUSO' if not ok else ('PASA' if all(abs(s[x]['log_bias']-r[reg]['log_bias'])<=.2 for x in s) else 'FALLA')
            res[rule]=r
        report['results'][label]=res
    run(te,('R0','R1','R2'),'claas','claas')
    run(gs,tuple(GS_RULES),'gridsat','gridsat')
    cat22=te[~((te.region=='ES51')&(te.day.str[:4]=='2022'))];run(cat22,('R0','R1','R2'),'claas','claas_sin_ES51_2022')
    common=te.merge(gs[['day','hour','unit']+[c for c in gs.columns if c.startswith('R3')]],on=['day','hour','unit']);run(common,('R0','R1','R2'),'claas','claas_horas_sinopticas')
    report['exposure_test']=exposure(te)
    pr={}
    for key,g in [('dominio',te)]+[(r,x) for r,x in te.groupby('region')]:
        pr[key]={'R1-R0':paired(g,'R0','R1',models['R0'],models['R1'],rng),'R2-R1':{'csi':paired(g,'R1','R2',models['R1'],models['R2'],rng)['csi']}}
    for key,g in [('dominio',common)]+[(r,x) for r,x in common.groupby('region')]:
        pr[key+'|sinoptico']={'R3c-R0':paired(g,'R0','R3c',models['R0'],models['R3c'],rng,'claas','gridsat'),
                              'R3c-R1':paired(g,'R1','R3c',models['R1'],models['R3c'],rng,'claas','gridsat')}
    report['paired_differences']=pr
    # ---- v7e: synoptic regimes and trend implications
    seas_sc={'SON+10_desde_JJA':(['SON'],'JJA'),'JJA+10_desde_SON':(['JJA'],'SON')}
    reg_sc={'L_o_LB+10_desde_O':(['L','LB'],'O'),'T+10_desde_O':(['T'],'O')}
    impl={}
    for rule,kind,df in (('R0','claas',te),('R1','claas',te),('R3c','gridsat',gs)):
        impl[rule]={'season_mix':capture_mix(df,rule,kind,'season',seas_sc,rng),'platform_step':platform_step(df,rule,models[rule],kind,rng)}
    if REGIME_FILE.exists():
        rg=pd.read_csv(REGIME_FILE,index_col='day').regime;res={}
        for rule,kind,df in (('R0','claas',te),('R1','claas',te),('R3c','gridsat',gs)):
            d=df.assign(regime=df.day.map(rg));miss=int(d.regime.isna().sum()+(d.regime=='SIN_ERA5_COMPLETO').sum())
            d=d[d.regime.notna()&(d.regime!='SIN_ERA5_COMPLETO')];r={'unit_hours_without_regime':miss}
            for key,g in [(x,y) for x,y in d.groupby('regime')]+[(f'{a}|{b}',y) for (a,b),y in d.groupby(['region','regime'])]:
                r[key]=stratum(g,rule,models[rule],rng,None,kind)
            res[rule]=r;impl[rule]['regime_mix']=capture_mix(d,rule,kind,'regime',reg_sc,rng)
        report['regimes']=res
    else:
        report['regimes']='No calculado: ERA5 2014-2022 incompleto (declarado; no se sustituye por otra fuente)'
    report['trend_implications']=impl
    (OUT/'evaluacion_ciega.json').write_text(json.dumps(report,indent=1,ensure_ascii=False,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x)),encoding='utf-8')
    print('evaluación escrita')


def evaluar_gridsat():
    """R3 rules only (GridSat + radar), with the same frozen models and functions as evaluar(); CLAAS not needed.
    The full evaluar() repeats these numbers and adds the CLAAS rules and paired comparisons."""
    assert check_frozen(),'Sin modelo congelado';fz=json.loads(FROZEN.read_text(encoding='utf-8'));models=pickle.load(open(OUT/fz['model_file'],'rb'))
    rng=np.random.default_rng(20261011);gs=load('gridsat',range(2017,2023));gs=gs[gs.gs_platform.isin(list(PRIME))].copy()
    gs['period']=periods(gs,fz,'gs_platform');res={}
    for rule in GS_RULES:
        r={}
        groups=[('dominio',gs)]+[(a,x) for a,x in gs.groupby('region')]+[(f'{a}|{b}',x) for (a,b),x in gs.groupby(['region','period'])]
        groups+=[(f'{a}|{b}',x) for (a,b),x in gs.groupby(['region','season'])]+[(f'{a}|{b}|{c}',x) for (a,b,c),x in gs.groupby(['region','period','season'])]
        groups+=[(f'dominio|{b}',x) for b,x in gs.groupby('season')]+[(f'dominio|{b}',x) for b,x in gs.groupby('period')]
        for key,g in groups: r[key]=stratum(g,rule,models[rule],rng,None,'gridsat')
        res[rule]=r
    impl={'season_mix':capture_mix(gs,'R3c','gridsat','season',{'SON+10_desde_JJA':(['SON'],'JJA'),'JJA+10_desde_SON':(['JJA'],'SON')},rng),
          'platform_step':platform_step(gs,'R3c',models['R3c'],'gridsat',rng)}
    if REGIME_FILE.exists():
        rg=pd.read_csv(REGIME_FILE,index_col='day').regime;d=gs.assign(regime=gs.day.map(rg));d=d[d.regime.notna()&(d.regime!='SIN_ERA5_COMPLETO')]
        res['R3c_regimes']={k:stratum(x,'R3c',models['R3c'],rng,None,'gridsat') for k,x in list(d.groupby('regime'))+[(f'{a}|{b}',y) for (a,b),y in d.groupby(['region','regime'])]}
        impl['regime_mix']=capture_mix(d,'R3c','gridsat','regime',{'L_o_LB+10_desde_O':(['L','LB'],'O'),'T+10_desde_O':(['T'],'O')},rng)
    rep=dict(protocol=fz['protocol'],scope='Solo reglas R3 (GridSat); la evaluación completa las repite',days=int(gs.day.nunique()),
             period_days=gs.groupby('period').day.nunique().to_dict(),results=res,trend_implications=impl,exposure=exposure(gs.rename(columns={'R3c_echo':'radar_at'})))
    (OUT/'evaluacion_gridsat.json').write_text(json.dumps(rep,indent=1,ensure_ascii=False,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x)),encoding='utf-8')
    d0=res['R3c']['dominio'];print({k:(round(d0[k],3) if isinstance(d0.get(k),float) else d0.get(k)) for k in ['omission','commission','pod','far','csi','daily_spearman','M1']})

def main():
    ap=argparse.ArgumentParser();sp=ap.add_subparsers(dest='cmd',required=True)
    e=sp.add_parser('extraer');e.add_argument('--desde',required=True);e.add_argument('--hasta',required=True);e.add_argument('--workers',type=int,default=6)
    sp.add_parser('entrenar');sp.add_parser('evaluar');sp.add_parser('evaluar-gridsat')
    t=sp.add_parser('prueba');t.add_argument('--dia',required=True);t.add_argument('--salida',required=True)
    a=ap.parse_args()
    if a.cmd=='extraer': extraer(a.desde,a.hasta,a.workers)
    elif a.cmd=='entrenar': entrenar()
    elif a.cmd=='evaluar': evaluar()
    elif a.cmd=='evaluar-gridsat': evaluar_gridsat()
    else:
        assert a.dia in DEV,'La prueba de código solo usa días de desarrollo ya vistos'
        print(extract_one((a.dia,a.salida,True)))

if __name__=='__main__':
    main()
