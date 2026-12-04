# SUPERSEDED (11 Oct 2026) by validacion_medoc_v7.py for protocol v7. Kept as the source of the verified CLAAS readers;
# its own entrenar/evaluar (CV only, protocol v5) must not be used.
"""Satellite-radar calibration test (protocol prueba_calibracion_satelite_radar_20261010_v3b).

Three steps, run in order:
  extraer  --desde 2014-01-01 --hasta 2016-12-31   radar + CLAAS -> 20 km x 1 h box table, per day
  entrenar                                          rules R0/R1/R2 on 2014-2016, monthly-block CV, freeze
  evaluar                                           blind M1/M2/M3 on T1-T3, reserved episode last

Blinding: 'extraer' refuses any day after 2016 unless modelo_congelado.json exists and its hashes
match. 'entrenar' refuses to overwrite a frozen model. No variable carries year, month or platform.
'prueba' runs extraction on already-seen development days into the scratch folder given, to test code.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from datetime import datetime,timedelta
import argparse,hashlib,io,json,pickle,sys,tarfile
import numpy as np
import pandas as pd
import h5py
import netCDF4
from scipy.ndimage import label
from scipy.stats import spearmanr
from pyproj import Transformer
from shapely import contains_xy

sys.path.insert(0,str(Path(__file__).resolve().parent))
import piloto_validacion_opera_20261009 as pilot
from diagnosticar_paralaje import Geometry

BASE=pilot.BASE
PROTOCOL=BASE/'config/prueba_calibracion_satelite_radar_20261010_v5.json'
OUT=BASE/'results/calibracion_satelite_radar_20261010_v1'
FROZEN=OUT/'modelo_congelado.json'
QUEUE=BASE/'results/fase07_adquisicion_valencia/cola_claas.json'
COMMON=BASE/'results/auditoria_cobertura_radar_20261010_v1/mascara_comun_2014_2022.npy'
GRID='grid_9834313a041d711e';CORE={'esval','esmur','espma'}
TRAIN_END='2016-12-31';TEST_END='2022-12-31'
DEV={'2018-10-11','2018-10-18','2018-10-19','2018-10-20','2018-11-09','2018-11-16','2020-08-01'}
RESERVED={'2019-09-05','2019-09-11','2019-09-12','2019-09-13','2019-09-14'}
BOX_M=20000;MATCH_S=450;SUPPORT=0.8
FEATURES=['at225','at241','at253','f225','f241','f253','ctt_min','ctt_p10','ctt_sd','cth_max','f_ctp400','f_cloudy','cooling30','sza']

def sha(p):
    with open(p,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

# ---------------------------------------------------------------- radar geometry (fixed per process)
@lru_cache(1)
def radar_static():
    g=h5py.File(BASE/'data/processed/radar_opera_integral/2018/2018-10-19.h5','r')[GRID]
    grid=json.loads(g.attrs['grid_json']);a,_,x0,_,e,y0=grid['transform'];nr,nc=grid['shape'][1:]
    rr,cc=np.indices((nr,nc));lon,lat=Transformer.from_crs(grid['crs'],4326,always_xy=True).transform(x0+(cc+.5)*a,y0+(rr+.5)*e)
    incv=contains_xy(pilot.cv_geometry(),lon,lat);common=np.zeros_like(incv);common[incv]=np.load(COMMON)
    bx,by=Transformer.from_crs(4326,3035,always_xy=True).transform(lon,lat)
    box=(np.floor(bx/BOX_M).astype(np.int64)*10000+np.floor(by/BOX_M).astype(np.int64));box[~common]=-1
    ys,xs=np.where(incv);crop=(max(ys.min()-25,0),ys.max()+26,max(xs.min()-25,0),xs.max()+26)
    centre={int(b):(float(lon[box==b].mean()),float(lat[box==b].mean())) for b in np.unique(box[box>=0])}
    return dict(grid=grid,a=a,e=e,x0=x0,y0=y0,shape=(nr,nc),incv=incv,common=common,box=box,crop=crop,centre=centre,
                to_grid=Transformer.from_crs(4326,grid['crs'],always_xy=True),cellarea=abs(a*e)/1e6)

def radar_day(day):
    """Per valid frame: midpoint, window, intense-echo area per box. Valid = core network and >=90 % CV observed."""
    S=radar_static();path=BASE/f'data/processed/radar_opera_integral/{day[:4]}/{day}.h5'
    if not path.exists(): return None
    with h5py.File(path,'r') as f:
        if GRID not in f: return None
        g=f[GRID];nodata=float(g.attrs['nodata']);r0,r1,c0,c1=S['crop']
        vals=g['values'][:,:,r0:r1,c0:c1];meta=[json.loads(m) for m in g['metadata_json'][:]]
    box=S['box'][r0:r1,c0:c1];incv=S['incv'][r0:r1,c0:c1];frames=[]
    for i,m in enumerate(meta):
        t=m['dataset_tags'];s=datetime.strptime(t['startdate']+t['starttime'],'%Y%m%d%H%M%S');en=datetime.strptime(t['enddate']+t['endtime'],'%Y%m%d%H%M%S')
        nodes={k[4:] for k in t.get('nodes','').split(',')};z,q=vals[i]
        obs=np.isfinite(z)&(z!=nodata)
        if t.get('undetect') is not None: obs|=(z==float(t['undetect']))
        if str(m['band_tags'][0].get('undetect','')).lower()=='nan': obs|=np.isnan(z)
        valid=CORE<=nodes and obs[incv].mean()>=.9
        ok=np.isfinite(z)&(z!=nodata)&np.isfinite(q)&(q>=0)&(q<=1);lab,n=label(ok&(z>=35),structure=np.ones((3,3)))
        intense=np.zeros_like(ok)
        if n:
            sizes=np.bincount(lab.ravel());keep=sizes>=4;keep[0]=False;intense=keep[lab]
        sel=intense&(box>=0);area=pd.Series(np.ones(sel.sum())*S['cellarea']).groupby(box[sel]).sum()
        frames.append(dict(mid=s+(en-s)/2,start=s,end=en,valid=bool(valid),area=area))
    return frames

# ---------------------------------------------------------------- CLAAS readers
@lru_cache(1)
def queue_index():
    q=json.loads(QUEUE.read_text(encoding='utf-8'));out=[]
    for b in q['batches']:
        if b['status']=='received' and b.get('order'):
            p=BASE/f"data/raw/valencia_2004_2025/claas/{b['start'][:4]}/{b['order']}.tar"
            if p.exists(): out.append((b['product'],b['start'],b['end'],str(p)))
    return out

@lru_cache(4)
def tar_members(path):
    tf=tarfile.open(path,'r');return tf,{m.name.split('/')[-1]:m for m in tf.getmembers() if m.isfile()}

def tar_for(product,day):
    for p,s,e,path in queue_index():
        if p==product and s<=day<=e: return path
    return None

def nc_from(tf,member):
    return netCDF4.Dataset('mem',memory=tf.extractfile(member).read())

def claas_day_tar(day):
    paths={k:tar_for(k,day) for k in ('CTX','CMA')}
    if None in paths.values(): return None
    token=day.replace('-','');slots={}
    for kind,path in paths.items():
        tf,mem=tar_members(path)
        for name,m in mem.items():
            if name.startswith(kind+'in'+token): slots.setdefault(name[5:19],{})[kind]=(tf,m)
        aux=(tf,mem['CM_SAF_CLAAS3_L2_AUX.nc'])
    keys=sorted(k for k,v in slots.items() if len(v)==2)
    if not keys: return None
    out=dict(nominal=[],ctt=[],cth=[],ctp=[],q_ctx=[],q_cma=[],cma=[],platform=[],georef=[],tags=set())
    skipped=[]
    for k in keys:
        c=nc_from(*slots[k]['CTX']);m=nc_from(*slots[k]['CMA'])
        bad=[np.ma.is_masked(d.variables[v][0]) for d in (c,m) for v in ('platform_flag','georef_offset_corrected')]
        if any(bad) or int(c.variables['record_status'][0])!=0 or int(m.variables['record_status'][0])!=0:
            skipped.append(k);c.close();m.close();continue   # void or bad-quality slot: counted, never filled
        for d in (c,m): d.variables['quality'].set_auto_maskandscale(False)
        out['nominal'].append(np.datetime64(datetime.strptime(k,'%Y%m%d%H%M%S')))
        for name in ('ctt','cth','ctp'): out[name].append(np.ma.filled(c.variables[name][0].astype(float),np.nan))
        out['q_ctx'].append(c.variables['quality'][0]);out['q_cma'].append(m.variables['quality'][0])
        out['cma'].append(np.ma.filled(m.variables['cma'][0].astype(float),np.nan))
        out['platform'].append(int(c.variables['platform_flag'][0]));out['georef'].append(int(c.variables['georef_offset_corrected'][0]))
        out['tags'].add((c.product_version,c.CMSAF_reprocessing_software,c.CMSAF_L2_processor))
        if 'proj' not in out: out['proj']={a:c.variables['projection'].getncattr(a) for a in c.variables['projection'].ncattrs()}
        c.close();m.close()
    out['skipped_slots']=skipped
    if not out['nominal']: return None
    assert len(set(out['georef']))==1,'georef flag changes within a day'
    a=nc_from(*aux);gi=list(a.variables['georef_offset_corrected'][:]).index(out['georef'][0])
    for name,key in (('lat','lat'),('lon','lon'),('pixel_area','pixel_area'),('acq_time','acq')):
        out[key]=np.ma.filled(a.variables[name][gi].astype(float),np.nan)
    a.close()
    for k in ('ctt','cth','ctp','q_ctx','q_cma','cma'): out[k]=np.array(out[k])
    out['nominal']=np.array(out['nominal']);out['tags']=sorted(out['tags']);return out

def claas_day_dev(day):
    ctx,thermal,known=pilot.cloud(day);mp=pilot.paths(day)[1]
    import xarray as xr
    with xr.open_dataset(mp,decode_timedelta=False) as d: cma=d.cma.values
    return dict(nominal=ctx.time.values.astype('datetime64[s]'),ctt=ctx.ctt.values,cth=ctx.cth.values,ctp=ctx.ctp.values,cma=cma,
                thermal=thermal,known=known,lat=ctx.latitude.values,lon=ctx.longitude.values,pixel_area=ctx.pixel_area.values,
                acq=ctx.acquisition_offset_seconds.values,proj=dict(ctx.projection.attrs),platform=[ctx.attrs.get('platform')]*ctx.sizes['time'],
                tags=[(ctx.attrs.get('product_version'),ctx.attrs.get('processing_version'),'dev')])

def masks(c):
    if 'thermal' in c: return c['thermal'],c['known']
    good=lambda q:((q&56)==8)&((q&1)==0)
    mg=good(c['q_cma']);cg=good(c['q_ctx']);cloudy=c['cma']==1
    thermal=mg&cg&cloudy&np.isfinite(c['ctt'])&np.isfinite(c['cth'])&(c['cth']>=0)&(c['cth']<=30000)
    return thermal,thermal|(mg&(c['cma']==0))

# ---------------------------------------------------------------- box-hour table
def sza(lon,lat,t):
    doy=t.timetuple().tm_yday;h=t.hour+t.minute/60;decl=np.deg2rad(23.44)*np.sin(2*np.pi*(284+doy)/365)
    ha=np.deg2rad(15*(h-12)+lon);la=np.deg2rad(lat)
    return float(np.rad2deg(np.arccos(np.clip(np.sin(la)*np.sin(decl)+np.cos(la)*np.cos(decl)*np.cos(ha),-1,1))))

def day_table(day,dev=False):
    frames=radar_day(day);c=claas_day_dev(day) if dev else claas_day_tar(day)
    if frames is None or c is None: return None
    S=radar_static();thermal,known=masks(c);geo=Geometry(c['proj'])
    near=np.isfinite(c['lat'])&(c['lat']>=37.5)&(c['lat']<=41.5)&(c['lon']>=-2.5)&(c['lon']<=1.5)
    yy,xx=np.where(near);lat0,lon0,area0,acq0=c['lat'][yy,xx],c['lon'][yy,xx],c['pixel_area'][yy,xx],c['acq'][yy,xx]
    nominal=c['nominal'].astype('datetime64[s]').astype('int64');px=[]
    for s in range(len(nominal)):
        th=thermal[s][yy,xx];kn=known[s][yy,xx];h=np.where(th,c['cth'][s][yy,xx],0.0)
        lo,la,_=geo.correct(lon0,lat0,h);gx,gy=S['to_grid'].transform(lo,la)
        col=np.floor((gx-S['x0'])/S['a']).astype(int);row=np.floor((gy-S['y0'])/S['e']).astype(int)
        inside=(row>=0)&(row<S['shape'][0])&(col>=0)&(col<S['shape'][1]);b=np.full(len(row),-1)
        b[inside]=S['box'][row[inside],col[inside]];use=b>=0
        px.append(pd.DataFrame(dict(slot=s,box=b[use],t=nominal[s]+acq0[use],known=kn[use],thermal=th[use],area=area0[use],
            ctt=c['ctt'][s][yy,xx][use],cth=c['cth'][s][yy,xx][use],ctp=c['ctp'][s][yy,xx][use],cloudy=(c['cma'][s][yy,xx]==1)[use])))
    px=pd.concat(px);px.loc[~px.thermal,['ctt','cth','ctp']]=np.nan
    minctt=px[px.thermal].groupby(['box','slot']).ctt.min().unstack().reindex(columns=range(len(nominal)))
    cooling=(minctt.shift(2,axis=1)-minctt)   # slot s minus 30 min earlier
    rows=[];hours={}
    for f in frames: hours.setdefault(f['mid'].replace(minute=0,second=0,microsecond=0),[]).append(f)
    for hstart,fs in hours.items():
        if len(fs)!=4 or not all(f['valid'] for f in fs): continue
        radar=pd.concat([f['area'] for f in fs]).groupby(level=0).sum()*0.25   # hour 23 UTC always lacks its 4th frame (next file): excluded every day
        parts=[]
        for f in fs:
            mid=np.datetime64(f['mid']).astype('datetime64[s]').astype('int64');lo=np.datetime64(f['start']).astype('datetime64[s]').astype('int64');hi=np.datetime64(f['end']).astype('datetime64[s]').astype('int64')
            s=int(np.argmin(np.abs(nominal+np.nanmedian(acq0)-mid)))
            p=px[(px.slot==s)&(np.abs(px.t-mid)<=MATCH_S)&(px.t>=lo)&(px.t<=hi)];parts.append(p)
        p=pd.concat(parts)
        if p.empty: continue
        for bid,g in p.groupby('box'):
            tot=g.area.sum();kn=g[g.known];kno=kn.area.sum();th=kn[kn.thermal]
            r=dict(day=day,hour=hstart.hour,box=int(bid),radar_at=float(radar.get(bid,0.0)),support=float(kno/tot) if tot else 0.0,
                   n_slots=int(g.slot.nunique()),platform=str(c['platform'][int(g.slot.iloc[0])]))
            for thr in (225,241,253):
                a=th.area[th.ctt<thr].sum();r[f'at{thr}']=float(a*0.25);r[f'f{thr}']=float(a/kno) if kno else np.nan
            r.update(ctt_min=float(th.ctt.min()) if len(th) else np.nan,ctt_p10=float(th.ctt.quantile(.1)) if len(th) else np.nan,
                     ctt_sd=float(th.ctt.std()) if len(th)>1 else np.nan,cth_max=float(th.cth.max()) if len(th) else np.nan,
                     f_ctp400=float(th.area[th.ctp<400].sum()/kno) if kno else np.nan,f_cloudy=float(kn.area[kn.cloudy].sum()/kno) if kno else np.nan)
            sl=sorted(g.slot.unique());cl=cooling.loc[bid].reindex(sl) if bid in cooling.index else pd.Series(dtype=float)
            r['cooling30']=float(np.nanmax(cl.values)) if len(cl) and np.isfinite(cl.values).any() else np.nan
            lon,lat=S['centre'][int(bid)];r['sza']=sza(lon,lat,hstart+timedelta(minutes=30));rows.append(r)
    df=pd.DataFrame(rows)
    if len(df): df['tags']=json.dumps(c['tags']);df['claas_slots_skipped']=len(c.get('skipped_slots',[]))
    return df

# ---------------------------------------------------------------- GridSat-B1 (rule R3, protocol v4b)
GRIDSAT=BASE/'data/raw/gridsat_b1_cv';PRIME={'Meteosat-10','Meteosat-11'};BTD_K={'gs_at_btd_p25':2.5,'gs_at_btd_m25':-2.5}   # R3a sensitivity, R3c primary (v5)

def radar_hours(frames):
    """Box-hour intense-echo area-time for hours with four valid frames (same rule as day_table)."""
    hours={}
    for f in frames: hours.setdefault(f['mid'].replace(minute=0,second=0,microsecond=0),[]).append(f)
    return {h:pd.concat([f['area'] for f in fs]).groupby(level=0).sum()*0.25 for h,fs in hours.items()
            if len(fs)==4 and all(f['valid'] for f in fs)}

def gridsat_day(day):
    """One row per box and synoptic hour: radar area-time and GridSat BTD>2.5 K area (x 1 h)."""
    frames=radar_day(day)
    if frames is None: return None
    S=radar_static();rh=radar_hours(frames);boxes=sorted(S['centre']);rows=[];skipped=[]
    for hh in range(0,24,3):
        p=GRIDSAT/day[:4]/f"gridsat_cv_{day.replace('-','')}{hh:02d}.npz"
        hstart=datetime.strptime(day,'%Y-%m-%d')+timedelta(hours=hh)
        if not p.exists() or hstart not in rh: continue
        z=np.load(p);meta=json.loads(p.with_suffix('.json').read_text(encoding='utf-8'))
        raw=meta['satname_raw'];n=len(meta['satlon']);w=len(raw)//n;names=[raw[k*w:(k+1)*w].strip('\x00 ') for k in range(n)]
        sid=z['satid_ir'].astype(int);sid=np.where(sid<0,sid+256,sid)//15
        sat=np.array([names[s] if s<n else 'missing' for s in sid.ravel()]).reshape(sid.shape)
        ir,wv=z['irwin_cdr'],z['irwvp'];lat,lon=np.meshgrid(z['lat'],z['lon'],indexing='ij')
        if np.isnan(ir).mean()>.5 or np.isnan(wv).mean()>.5: skipped.append(hh);continue
        gx,gy=S['to_grid'].transform(lon,lat);col=np.floor((gx-S['x0'])/S['a']).astype(int);row=np.floor((gy-S['y0'])/S['e']).astype(int)
        inside=(row>=0)&(row<S['shape'][0])&(col>=0)&(col<S['shape'][1]);box=np.full(lat.shape,-1)
        box[inside]=S['box'][row[inside],col[inside]]
        area=(0.07*111.32)**2*np.cos(np.deg2rad(lat))   # km2 per 0.07-degree cell
        use=(box>=0)&np.isin(sat,list(PRIME))&np.isfinite(ir)&np.isfinite(wv)
        cols={k:area[use]*((wv-ir)>t)[use] for k,t in BTD_K.items()}
        gs=pd.DataFrame(dict(box=box[use],a=area[use],**cols))
        agg=gs.groupby('box').agg(gs_cells=('a','size'),gs_area=('a','sum'),**{k:(k,'sum') for k in BTD_K})
        plat=pd.Series(sat[use]).mode()
        for b in boxes:
            if b not in agg.index: continue
            rows.append(dict(day=day,hour=hh,box=int(b),radar_at=float(rh[hstart].get(b,0.0)),**{k:float(agg.loc[b,k]) for k in BTD_K},
                             gs_cells=int(agg.loc[b,'gs_cells']),gs_area=float(agg.loc[b,'gs_area']),gs_platform=str(plat.iloc[0]) if len(plat) else ''))
    df=pd.DataFrame(rows)
    if len(df): df['gs_images_skipped']=len(skipped)
    return df

def extract_gs_one(args):
    day,folder=args;target=Path(folder)/day[:4]/f'{day}.parquet'
    if target.exists(): return day,'existe'
    try: df=gridsat_day(day)
    except Exception as e: return day,f'error {type(e).__name__}: {e}'
    if df is None: return day,'sin radar'
    target.parent.mkdir(parents=True,exist_ok=True);df.to_parquet(target);return day,f'{len(df)} cajas-hora'

def extraer_gridsat(desde,hasta,workers=6):
    if hasta>TRAIN_END and not check_frozen(): raise SystemExit('Años de prueba bloqueados: no hay modelo congelado')
    days=[str(d) for d in np.arange(np.datetime64(desde),np.datetime64(hasta)+1)]
    days=[d for d in days if d<=TEST_END and d not in RESERVED]
    OUT.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(workers) as ex, open(OUT/'extraccion_gridsat.log','a',encoding='utf-8') as fh:
        for day,msg in ex.map(extract_gs_one,[(d,str(OUT/'cajas_gridsat')) for d in days],chunksize=8):
            fh.write(f'{day}\t{msg}\n');fh.flush()
    print('ok',len(days))

def load_gs(years):
    files=[p for y in years for p in sorted((OUT/'cajas_gridsat'/str(y)).glob('*.parquet'))]
    df=pd.concat([pd.read_parquet(p) for p in files]) if files else pd.DataFrame()
    return df[(~df.day.isin(DEV))&(~df.day.isin(RESERVED))&(df.gs_cells>0)].copy() if len(df) else df

# ---------------------------------------------------------------- steps
def check_frozen():
    if not FROZEN.exists(): return False
    fz=json.loads(FROZEN.read_text(encoding='utf-8'))
    assert sha(OUT/fz['model_file'])==fz['model_sha256'],'Frozen model changed'
    assert sha(PROTOCOL)==fz['protocol_sha256'],'Protocol changed after freezing'
    return True

def extract_one(args):
    day,folder,dev=args;target=Path(folder)/day[:4]/f'{day}.parquet'
    if target.exists(): return day,'existe'
    try: df=day_table(day,dev)
    except Exception as e: return day,f'error {type(e).__name__}: {e}'
    if df is None: return day,'sin datos'
    target.parent.mkdir(parents=True,exist_ok=True);df.to_parquet(target);return day,f'{len(df)} cajas-hora'

def extraer(desde,hasta,workers=6):
    days=[str(d) for d in np.arange(np.datetime64(desde),np.datetime64(hasta)+1)]
    if hasta>TRAIN_END and not check_frozen(): raise SystemExit('Años de prueba bloqueados: no hay modelo congelado')
    days=[d for d in days if d<=TEST_END and d not in RESERVED]
    OUT.mkdir(parents=True,exist_ok=True);log=OUT/'extraccion.log'
    with ProcessPoolExecutor(workers) as ex, open(log,'a',encoding='utf-8') as fh:
        for day,msg in ex.map(extract_one,[(d,str(OUT/'cajas'),False) for d in days],chunksize=8):
            fh.write(f'{day}\t{msg}\n');fh.flush();print(day,msg,flush=True)

def load(years):
    files=[p for y in years for p in sorted((OUT/'cajas'/str(y)).glob('*.parquet'))]
    df=pd.concat([pd.read_parquet(p) for p in files]) if files else pd.DataFrame()
    return df[(df.support>=SUPPORT)&(~df.day.isin(DEV))&(~df.day.isin(RESERVED))].copy() if len(df) else df

def daily(df,pred):
    d=df.assign(pred=pred).groupby('day')[['radar_at','pred']].sum();return d

def fit_rule(rule,tr):
    if rule in ('R0','R1'):
        col='at225' if rule=='R0' else 'at241';k=tr.radar_at.sum()/max(tr[col].sum(),1e-9);return ('scale',col,k)
    from sklearn.ensemble import HistGradientBoostingRegressor
    m=HistGradientBoostingRegressor(loss='poisson',max_iter=300,learning_rate=0.05,max_leaf_nodes=31,min_samples_leaf=200,random_state=20261010)
    m.fit(tr[FEATURES],tr.radar_at);return ('hgb',m)

def fit_rule_gs(tr,col='gs_at_btd_m25'):
    return ('scale',col,tr.radar_at.sum()/max(tr[col].sum(),1e-9))

def predict(model,df):
    if model[0]=='scale': return df[model[1]].values*model[2]
    return model[1].predict(df[FEATURES])

def entrenar():
    if FROZEN.exists(): raise SystemExit('Ya hay un modelo congelado; no se reentrena')
    tr=load(range(2014,2017));assert len(tr),'Sin cajas de entrenamiento'
    main_platform=tr.groupby('platform').day.nunique().idxmax()
    backup=tr[tr.platform!=main_platform].groupby('platform').day.unique().apply(list).to_dict()
    tr=tr[tr.platform==main_platform].copy()   # protocol: training = Meteosat-10 only; backup-satellite days reported, not used
    months=pd.to_datetime(tr.day).dt.to_period('M');order={m:i for i,m in enumerate(sorted(months.unique()))};fold=months.map(order)%6
    cv={}
    for rule in ('R0','R1','R2'):
        rhos=[]
        for k in range(6):
            m=fit_rule(rule,tr[fold!=k]);te=tr[fold==k];d=daily(te,predict(m,te))
            rhos.append(float(spearmanr(d.radar_at,d.pred).statistic))
        cv[rule]={'spearman_folds':rhos,'spearman_mean':float(np.mean(rhos))}
    best=max(cv,key=lambda r:cv[r]['spearman_mean']);models={r:fit_rule(r,tr) for r in ('R0','R1','R2')}
    dtr=daily(tr,predict(models[best],tr));thr=float(np.percentile(dtr.radar_at,90))
    # R3a: external reference detector (protocol v4b); single factor on GridSat Meteosat-10 box-hours, not in the selection
    gs=load_gs(range(2014,2017));assert len(gs),'Sin cajas GridSat de entrenamiento'
    gs=gs[gs.gs_platform=='Meteosat-10']
    models['R3c']=fit_rule_gs(gs,'gs_at_btd_m25');models['R3a']=fit_rule_gs(gs,'gs_at_btd_p25')
    gmonths=pd.to_datetime(gs.day).dt.to_period('M');gfold=gmonths.map({m:i for i,m in enumerate(sorted(gmonths.unique()))})%6;rhos=[]
    for k in range(6):
        m=fit_rule_gs(gs[gfold!=k]);te=gs[gfold==k];d=daily(te,predict(m,te));rhos.append(float(spearmanr(d.radar_at,d.pred).statistic))
    cv['R3c_informativo']={'spearman_folds':rhos,'spearman_mean':float(np.mean(rhos))}
    thr_gs=float(np.percentile(daily(gs,predict(models['R3c'],gs)).radar_at,90))
    mf=OUT/'modelos.pkl';pickle.dump(models,open(mf,'wb'))
    platforms=sorted(tr.platform.unique());tags=sorted(tr.tags.unique())
    fz=dict(frozen=datetime.now().isoformat(),selected_rule=best,cv=cv,active_day_threshold_km2h=thr,features=FEATURES,
            active_day_threshold_gridsat_km2h=thr_gs,gridsat_train_box_hours=int(len(gs)),
            train_days=int(tr.day.nunique()),train_box_hours=int(len(tr)),train_platforms=platforms,train_tags=tags,
            backup_platform_days_excluded=backup,quality_note='CLAAS-3 marca good todos los píxeles CV en las pruebas: el umbral de soporte no excluye nada',
            model_file=mf.name,model_sha256=sha(mf),protocol_sha256=sha(PROTOCOL),script_sha256=sha(Path(__file__)))
    FROZEN.write_text(json.dumps(fz,indent=1,ensure_ascii=False),encoding='utf-8');print(json.dumps(fz,indent=1,ensure_ascii=False))

def block_L(d,rng,n=2000):
    wk=pd.to_datetime(d.index).to_period('W');groups=[d[wk==w] for w in wk.unique()]
    base=np.log(d.pred.sum()/d.radar_at.sum())
    boot=[];
    for _ in range(n):
        s=pd.concat([groups[i] for i in rng.integers(0,len(groups),len(groups))]);boot.append(np.log(s.pred.sum()/s.radar_at.sum()))
    return float(base),np.array(boot)

SEASON={12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'}

def skill(dt,thr):
    """M1 and M3 on daily sums; dt has columns day, radar_at, pred."""
    rho=float(spearmanr(dt.radar_at,dt.pred).statistic);obs=dt.radar_at>=thr;prd=dt.pred>=thr
    csi=float((obs&prd).sum()/max((obs|prd).sum(),1))
    s=dt.assign(s=pd.to_datetime(dt.day).dt.month.map(SEASON));Ltot=float(np.log(dt.pred.sum()/dt.radar_at.sum()))
    ls={k:float(np.log(g.pred.sum()/g.radar_at.sum())) for k,g in s.groupby('s')}
    return {'M1':{'spearman_daily':rho,'csi_active':csi,'pass':rho>=.8 and csi>=.5},
            'M3':{'L_total':Ltot,'L_season':ls,'pass':all(abs(ls[k]-Ltot)<=.2 for k in ('JJA','SON') if k in ls)}}

def evaluate_gridsat(models,fz,tr,te,rng):
    """R3a on all prime-satellite GridSat box-hours of the test years, and R0/R1/R3a on the common synoptic subset."""
    gs=load_gs(range(2017,2023));gs=gs[gs.gs_platform.isin(list(PRIME))].copy();thr=fz['active_day_threshold_gridsat_km2h']
    out={r+'_all_synoptic':skill(gs.assign(pred=predict(models[r],gs)).groupby('day')[['radar_at','pred']].sum().reset_index(),thr) for r in ('R3c','R3a')}
    gs['pred']=predict(models['R3c'],gs);out.update({
        'n_box_hours':int(len(gs)),'platforms':gs.gs_platform.value_counts().to_dict()})
    common=te.merge(gs[['day','hour','box']+list(BTD_K)],on=['day','hour','box'],how='inner')
    out['common_subset']={'n_box_hours':int(len(common))}
    for rule in ('R0','R1','R2','R3c','R3a'):
        c=common.assign(pred=predict(models[rule],common));out['common_subset'][rule]=skill(c.groupby('day')[['radar_at','pred']].sum().reset_index(),thr)
    perm=[float(spearmanr(rng.permutation(gs.groupby('day').radar_at.sum().values),gs.groupby('day').pred.sum().values).statistic) for _ in range(200)]
    out['control_negativo_permutacion_R3c']=float(np.percentile(np.abs(perm),95))
    return out

def evaluar():
    assert check_frozen(),'Sin modelo congelado';fz=json.loads(FROZEN.read_text(encoding='utf-8'));models=pickle.load(open(OUT/fz['model_file'],'rb'))
    tr=load(range(2014,2017));te=load(range(2017,2023));rng=np.random.default_rng(20261010)
    tag0=fz['train_tags'];plat0=fz['train_platforms'];tr=tr[tr.platform.isin(plat0)]
    newplat=te[~te.platform.isin(plat0)].groupby('platform').day.nunique().idxmax() if (~te.platform.isin(plat0)).any() else None
    def period(r):
        if r.platform not in plat0 and r.platform!=newplat: return 'reserva'   # backup satellite: reported apart
        if r.tags not in tag0: return 'T3'
        return 'T1' if r.platform in plat0 else 'T2'
    te['period']=[period(r) for r in te[['tags','platform']].itertuples()];tr['period']='train'
    report={'selected_rule':fz['selected_rule'],'period_definition':'T1 = plataforma y versión del entrenamiento; T2 = otra plataforma, misma versión; T3 = otra versión (CDR/ICDR) según metadatos',
            'period_days':te.groupby('period').day.nunique().to_dict(),'period_platforms':te.groupby('period').platform.unique().apply(list).to_dict(),
            'period_tags':te.groupby('period').tags.unique().apply(list).to_dict(),'rules':{}}
    report['R3_gridsat']=evaluate_gridsat(models,fz,tr,te,rng)
    for rule,m in models.items():
        if rule.startswith('R3'): continue
        out={};both=pd.concat([tr,te]);both['pred']=predict(m,both)
        d=both.groupby(['period','day'])[['radar_at','pred']].sum().reset_index()
        dt=d[~d.period.isin(['train','reserva'])];rho=float(spearmanr(dt.radar_at,dt.pred).statistic);thr=fz['active_day_threshold_km2h']
        obs=dt.radar_at>=thr;prd=dt.pred>=thr;csi=float((obs&prd).sum()/max((obs|prd).sum(),1))
        out['M1']={'spearman_daily':rho,'csi_active':csi,'pod':float((obs&prd).sum()/max(obs.sum(),1)),'far':float((~obs&prd).sum()/max(prd.sum(),1)),
                   'by_period':{p:float(spearmanr(g.radar_at,g.pred).statistic) for p,g in dt.groupby('period')}}
        L={};B={}
        for p,g in d.groupby('period'): L[p],B[p]=block_L(g.set_index('day')[['radar_at','pred']],rng)
        def step(a,b):
            s=L[b]-L[a];n=min(len(B[a]),len(B[b]));bs=B[b][:n]-B[a][:n];return {'delta':s,'ci95':np.percentile(bs,[2.5,97.5]).tolist()}
        steps={'T1-train':step('train','T1')} if 'T1' in L else {}
        if 'T2' in L and 'T1' in L: steps['T2-T1']=step('T1','T2')
        if 'T3' in L and 'T2' in L: steps['T3-T2']=step('T2','T3')
        yr=dt.assign(y=pd.to_datetime(dt.day).dt.year).groupby('y')[['radar_at','pred']].sum();ly=np.log(yr.pred/yr.radar_at)
        slope=float(np.polyfit(ly.index.values,ly.values,1)[0]) if len(ly)>2 else np.nan
        out['M2_informativo']={'L':L,'steps':steps,'annual_L':ly.to_dict(),'slope_per_year':slope,
                               'would_pass':all(abs(v['delta'])<=.10 and -.2<=v['ci95'][0] and v['ci95'][1]<=.2 for v in steps.values()) and abs(slope)<=.02}
        seas=dt.assign(s=pd.to_datetime(dt.day).dt.month.map({12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'}))
        Ltot=float(np.log(dt.pred.sum()/dt.radar_at.sum()));ls={s:float(np.log(g.pred.sum()/g.radar_at.sum())) for s,g in seas.groupby('s')}
        out['M3']={'L_total':Ltot,'L_season':ls,'pass':all(abs(ls[s]-Ltot)<=.2 for s in ('JJA','SON') if s in ls)}
        out['M1']['pass']=rho>=.8 and csi>=.5
        perm=[float(spearmanr(rng.permutation(dt.radar_at.values),dt.pred).statistic) for _ in range(200)]
        out['control_negativo_permutacion']={'spearman_p95_abs':float(np.percentile(np.abs(perm),95)),'ok':float(np.percentile(np.abs(perm),95))<0.15}
        report['rules'][rule]=out
    sel=report['rules'][fz['selected_rule']];rho=sel['M1']['spearman_daily']
    if rho<.5: decision='SOLO_RADAR'
    elif sel['M1']['pass'] and sel['M3']['pass']: decision='ARTICULO_VALIDACION: el satélite sigue el eco intenso y su sesgo estacional está acotado; extensión histórica condicionada a homogeneidad radar (G1c inconcluso)'
    elif sel['M1']['pass']: decision='ARTICULO_VALIDACION: buena habilidad diaria, sesgo dependiente de la estación'
    else: decision='ARTICULO_VALIDACION: habilidad limitada (0,5 <= Spearman < 0,8)'
    report['decision']=decision
    (OUT/'evaluacion_ciega.json').write_text(json.dumps(report,indent=1,ensure_ascii=False,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x)),encoding='utf-8')
    print(json.dumps({'decision':decision,'M1':sel['M1'],'M3':sel['M3']},indent=1,ensure_ascii=False))

def main():
    ap=argparse.ArgumentParser();sp=ap.add_subparsers(dest='cmd',required=True)
    e=sp.add_parser('extraer');e.add_argument('--desde',required=True);e.add_argument('--hasta',required=True);e.add_argument('--workers',type=int,default=6)
    g=sp.add_parser('extraer-gridsat');g.add_argument('--desde',required=True);g.add_argument('--hasta',required=True);g.add_argument('--workers',type=int,default=6)
    sp.add_parser('entrenar');sp.add_parser('evaluar')
    t=sp.add_parser('prueba');t.add_argument('--dia',required=True);t.add_argument('--salida',required=True)
    a=ap.parse_args()
    if a.cmd=='extraer': extraer(a.desde,a.hasta,a.workers)
    elif a.cmd=='extraer-gridsat': extraer_gridsat(a.desde,a.hasta,a.workers)
    elif a.cmd=='entrenar': entrenar()
    elif a.cmd=='evaluar': evaluar()
    else:
        assert a.dia in DEV,'La prueba de código solo usa días de desarrollo ya vistos'
        print(extract_one((a.dia,a.salida,True)))

if __name__=='__main__':
    main()
