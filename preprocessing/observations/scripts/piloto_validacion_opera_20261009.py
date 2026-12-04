"""Full-day development comparison: CLAAS, OPERA and existing AVAMET.

Writes a new output folder only. No downloads, trends, or held-out field reads.
Echo-support fractions are diagnostic, not accuracy against convective truth.
"""
from pathlib import Path
import calendar
import hashlib
import json
from collections import defaultdict
from datetime import datetime, timezone

import duckdb
import h5py
import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import label, binary_erosion
from scipy.spatial import cKDTree
from pyproj import Transformer
from shapely import contains_xy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from diagnosticar_paralaje import Geometry
from analizar_validacion_episodios import cv_geometry

BASE=Path(__file__).resolve().parents[1]
CFG=BASE/'config/piloto_validacion_opera_20261009_v1.json'
OUT=BASE/'results/piloto_validacion_opera_20261009_v1'
SOURCES={}


def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def source(path):
    path=Path(path)
    if str(path) not in SOURCES:
        SOURCES[str(path)]={'path':str(path),'bytes':path.stat().st_size,'sha256':sha(path)}


def write_json(path,value):
    def encode(x):
        if isinstance(x,np.ndarray):return x.tolist()
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,default=encode,allow_nan=False),encoding='utf-8')


def paths(day):
    token=day.replace('-','')
    suffix='ampliado' if day=='2018-10-19' else ('margen' if day=='2020-08-01' else 'otono')
    return [BASE/f'data/processed/claas/{kind}_{token}_valencia_{suffix}.nc' for kind in ['ctx','cma']]


def cloud(day):
    cp,mp=paths(day)
    for p in [cp,mp]:source(p)
    with xr.open_dataset(cp,decode_timedelta=False) as d:ctx=d.load()
    with xr.open_dataset(mp,decode_timedelta=False) as d:cma=d.load()
    for axis in ['time','x','y']:
        assert np.array_equal(ctx[axis],cma[axis]),'CTX/CMA support mismatch'
    assert ctx.sizes['time']==96
    q=np.nan_to_num(ctx.quality_packed.values,nan=65535).astype('uint16')
    mq=np.nan_to_num(cma.quality_packed.values,nan=65535).astype('uint16')
    maskgood=((mq&56)==8)&((mq&1)==0)
    ctxgood=((q&56)==8)&((q&1)==0)
    cloudy=cma.cma.values==1
    thermal=maskgood&ctxgood&cloudy&np.isfinite(ctx.ctt.values)&np.isfinite(ctx.cth.values)&(ctx.cth.values>=0)&(ctx.cth.values<=30000)
    known=thermal|(maskgood&(cma.cma.values==0))
    roi=ctx.inside_roi.values.astype(bool)
    thermal&=roi;known&=roi
    return ctx,thermal,known


def cold_families(ctx,valid,cfg):
    area=ctx.pixel_area.values;temp=ctx.ctt.values;times=ctx.time.values
    border=ctx.inside_roi.values.astype(bool)&~binary_erosion(ctx.inside_roi.values.astype(bool),structure=np.ones((3,3)))
    labs=np.zeros(temp.shape,dtype=np.int32);objects=[];parent=[]
    def root(a):
        while parent[a]!=a:parent[a]=parent[parent[a]];a=parent[a]
        return a
    def join(a,b):
        a,b=root(a),root(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    for i in range(len(times)):
        labels,n=label(valid[i]&(temp[i]<cfg['shield_K']),np.ones((3,3)))
        for k in range(1,n+1):
            m=labels==k;ar=float(area[m].sum())
            if ar<cfg['minimum_shield_area_km2']:continue
            oid=len(objects);parent.append(oid);labs[i,m]=oid+1
            objects.append({'id':oid+1,'scan':i,'area_km2':ar,'core_area_km2':float(area[m&(temp[i]<cfg['core_K'])].sum()),'spatial_edge':bool((m&border).any())})
            if i:
                prev=np.unique(labs[i-1,m]);prev=prev[prev>0]
                for p in prev:
                    overlap=float(area[m&(labs[i-1]==p)].sum())/min(ar,objects[p-1]['area_km2'])
                    if overlap>=cfg['minimum_overlap_fraction_smaller']:join(oid,p-1)
    groups=defaultdict(list)
    for i in range(len(objects)):groups[root(i)].append(i)
    selected=np.zeros(temp.shape,bool);records=[]
    for fid,idx in groups.items():
        rows=[objects[i] for i in idx];scans=sorted({r['scan'] for r in rows})
        span=float((times[scans[-1]]-times[scans[0]])/np.timedelta64(1,'m'))
        candidate=span>=cfg['minimum_observed_span_minutes'] and max(r['core_area_km2'] for r in rows)>=cfg['minimum_core_area_km2']
        for r in rows:r['family']=fid;r['candidate']=candidate
        if candidate:selected|=np.isin(labs,[objects[i]['id'] for i in idx])
        records.append({'family':fid,'candidate':candidate,'n_scans':len(scans),'span_minutes':span,
            'spatial_edge':any(r['spatial_edge'] for r in rows),'day_edge':scans[0]==0 or scans[-1]==95,
            'split_merge_family':any(sum(r['scan']==i for r in rows)>1 for i in scans),
            'object_ids':[r['id'] for r in rows],'peak_core_area_km2':max(r['core_area_km2'] for r in rows)})
    return labs,selected,objects,records


class Radar:
    def __init__(self,day):
        self.path=BASE/f'data/processed/radar_opera_integral/{day[:4]}/{day}.h5';source(self.path)
        self.file=h5py.File(self.path,'r');assert self.file.attrs['complete']
        assert len(self.file)==1,'Pilot expects one native grid within each selected day'
        self.g=self.file[list(self.file)[0]];self.grid=json.loads(self.g.attrs['grid_json'])
        assert self.grid['bands']==['DBZH','QIND']
        assert np.array_equal(self.g.attrs['scales'],[1,1]) and np.array_equal(self.g.attrs['offsets'],[0,0])
        self.proj=Transformer.from_crs(4326,self.grid['crs'],always_xy=True)
        self.inverse=Transformer.from_crs(self.grid['crs'],4326,always_xy=True)
        self.metadata=[json.loads(x) for x in self.g['metadata_json'][:]]
        self.start=[];self.end=[]
        for m in self.metadata:
            tags=m['dataset_tags']
            def stamp(prefix):
                return np.datetime64(datetime.strptime(tags[prefix+'date']+tags[prefix+'time'],'%Y%m%d%H%M%S'),'ns').astype('int64')/1e9
            self.start.append(stamp('start'));self.end.append(stamp('end'))
        self.start=np.array(self.start);self.end=np.array(self.end);self.middle=(self.start+self.end)/2
        assert len(self.middle)==self.g.attrs['committed_frames']
        assert len(np.unique(self.middle))==len(self.middle)
        self.cache={}

    def coords(self,lon,lat):
        x,y=self.proj.transform(lon,lat);a,b,c,d,e,f=self.grid['transform']
        assert b==d==0 and a>0 and e<0
        col=np.floor((x-c)/a).astype(int);row=np.floor((y-f)/e).astype(int)
        inside=(row>=0)&(row<self.grid['shape'][1])&(col>=0)&(col<self.grid['shape'][2])
        row=np.clip(row,0,self.grid['shape'][1]-1);col=np.clip(col,0,self.grid['shape'][2]-1)
        return row,col,inside

    def field(self,i):
        if i not in self.cache:
            values=self.g['values'][i];m=self.metadata[i];tag=m['dataset_tags'];nodata=float(self.g.attrs['nodata'])
            undetect=float(tag.get('undetect',-8888000))
            z,q=values[0],values[1]
            valid=np.isfinite(z)&(z!=nodata)&np.isfinite(q)&(q>=0)&(q<=1)
            explicit_undetect=z==undetect
            # Explicit undetect remains valid absence of detectable echo, unlike nodata.
            z=np.where(explicit_undetect,-np.inf,z)
            self.cache={i:(z,q,valid)}
        return self.cache[i]

    def match(self,lon,lat,seconds,index=None):
        if index is None:index=int(np.argmin(abs(self.middle-float(np.median(seconds)))))
        z,q,valid=self.field(index);r,c,spatial=self.coords(lon,lat)
        temporal=(seconds>=self.start[index])&(seconds<=self.end[index])&(abs(seconds-self.middle[index])<=450)
        eligible=spatial&temporal&valid[r,c]
        return z[r,c],q[r,c],eligible,index,r,c

    def close(self):self.file.close()


def run_day(day,cfg):
    ctx,thermal,known=cloud(day);geo=Geometry(ctx.projection.attrs);geometry_check=geo.checks()
    labs,candidate,objects,families=cold_families(ctx,thermal,cfg['cloud']);radar=Radar(day);cv=cv_geometry()
    temp=ctx.ctt.values;area=ctx.pixel_area.values;lat=ctx.latitude.values;lon=ctx.longitude.values;offset=ctx.acquisition_offset_seconds.values
    frames=[];object_rows=[];weighted=defaultdict(float);best=None
    saved={'cloud':ctx,'known':known,'thermal':thermal,'candidate':candidate,'radar_path':radar.path}
    for i,t in enumerate(ctx.time.values):
        yy,xx=np.where(known[i]);h=np.where(thermal[i,yy,xx],ctx.cth.values[i,yy,xx],0)
        lo,la,_=geo.correct(lon[yy,xx],lat[yy,xx],h);inside=contains_xy(cv,lo,la)
        yy,xx,lo,la=yy[inside],xx[inside],lo[inside],la[inside]
        seconds=t.astype('datetime64[ns]').astype('int64')/1e9+offset[yy,xx]
        if not len(seconds):continue
        z,q,ok,ri,rr,cc=radar.match(lo,la,seconds);w=area[yy,xx]
        shield=thermal[i,yy,xx]&(temp[i,yy,xx]<cfg['cloud']['shield_K'])
        core=thermal[i,yy,xx]&(temp[i,yy,xx]<cfg['cloud']['core_K'])
        selected=candidate[i,yy,xx];highq=ok&(q>=cfg['radar']['sensitivity_minimum_QIND'])
        row={'date':day,'scan':i,'nominal_cloud_utc':str(t),'radar_middle_utc':str(np.datetime64(round(radar.middle[ri]*1e9),'ns')),
             'cloud_known_apparent_area_km2':float(w.sum()),'matched_apparent_area_km2':float(w[ok].sum()),
             'cloud_to_radar_max_middle_residual_s':float(abs(seconds[ok]-radar.middle[ri]).max()) if ok.any() else None,
             'unique_matched_radar_cells':len(set(zip(rr[ok].tolist(),cc[ok].tolist()))),
             'shield_area_km2':float(w[shield].sum()),'core_area_km2':float(w[core].sum()),'candidate_area_km2':float(w[selected].sum())}
        # Echo association uses known clear/cloud samples on the SAME common support.
        for quality,base in [('native',ok),('QIND_ge0p5',highq)]:
            for maskname,pred in [('shield',shield),('core',core),('candidate',selected)]:
                for threshold in cfg['radar']['thresholds_dBZ']:
                    echo=z>=threshold;tag=f'{quality}_{maskname}_echo{threshold}'
                    for key,mask in [('joint',pred&echo),('cloud',pred),('echo',echo),('neither',~pred&~echo)]:
                        value=float(w[base&mask].sum());row[f'{tag}_{key}_area']=value;weighted[f'{tag}_{key}_area_time']+=value*15
                    p=row[f'{tag}_cloud_area'];e=row[f'{tag}_echo_area'];j=row[f'{tag}_joint_area']
                    row[f'{tag}_echo_fraction_within_cloud']=j/p if p else None
                    row[f'{tag}_cloud_fraction_of_echo']=j/e if e else None
        frame_ids=labs[i,yy,xx]
        for ob in [o for o in objects if o['scan']==i]:
            m=frame_ids==ob['id'];eligible=m&ok
            if not m.any():continue
            ar=float(w[m].sum());validar=float(w[eligible].sum());support={str(th):float(w[eligible&(z>=th)].sum()) for th in [20,35]}
            object_rows.append({'date':day,**ob,'cv_apparent_area_km2':ar,'cv_matched_area_km2':validar,
                'radar_coverage_fraction':validar/ar,'echo20_area_km2':support['20'],'echo35_area_km2':support['35']})
        frames.append(row)
        # Visual snapshot selected by radar strong-echo area, not by agreement.
        score=row['native_core_echo35_echo_area']
        if best is None or score>best[0]:best=(score,i,ri,lo.copy(),la.copy(),z.copy(),ok.copy(),core.copy(),shield.copy())
    for fam in families:
        obs=[r for r in object_rows if r['family']==fam['family'] and r['radar_coverage_fraction']>=.8]
        fam['cv_evaluable_scans']=len({r['scan'] for r in obs})
        for threshold in [20,35]:
            fam[f'cv_supported_scans_echo{threshold}']=len({r['scan'] for r in obs if r[f'echo{threshold}_area_km2']>=cfg['radar']['minimum_supported_apparent_area_km2']})
    selected=[f for f in families if f['candidate']];evaluable=[f for f in selected if f['cv_evaluable_scans']>=2]
    metrics={}
    for quality in ['native','QIND_ge0p5']:
        for maskname in ['shield','core','candidate']:
            for threshold in [20,35]:
                tag=f'{quality}_{maskname}_echo{threshold}';p=weighted[f'{tag}_cloud_area_time'];e=weighted[f'{tag}_echo_area_time'];j=weighted[f'{tag}_joint_area_time']
                metrics[tag]={'echo_fraction_within_cloud':j/p if p else None,'cloud_fraction_of_echo':j/e if e else None,
                    'cloud_apparent_area_minutes':p,'echo_apparent_area_minutes':e,'joint_apparent_area_minutes':j}
    report={'date':day,'frames_evaluated':len(frames),'cloud_native_grid':dict(ctx.sizes),'radar_frames':len(radar.middle),
        'radar_grid_resolution_m':radar.grid['transform'][0],'geometry_checks':geometry_check,
        'candidate_families':len(selected),'candidate_families_with_spatial_edge':sum(x['spatial_edge'] for x in selected),
        'candidate_families_with_day_edge':sum(x['day_edge'] for x in selected),
        'cv_evaluable_candidate_families':len(evaluable),
        'cv_evaluable_candidates_with_echo20_support_two_scans':sum(x['cv_supported_scans_echo20']>=2 for x in evaluable),
        'cv_evaluable_candidates_with_echo35_support_two_scans':sum(x['cv_supported_scans_echo35']>=2 for x in evaluable),
        'echo_association':metrics,'mean_known_to_radar_coverage_fraction':float(np.mean([r['matched_apparent_area_km2']/r['cloud_known_apparent_area_km2'] for r in frames])),
        'thermal_candidate_is_not_convective_truth':True}
    pd.DataFrame(frames).to_csv(OUT/f'coincidencias_15min_{day}.csv',index=False)
    pd.DataFrame(object_rows).to_csv(OUT/f'objetos_apoyo_radar_{day}.csv',index=False)
    write_json(OUT/f'familias_{day}.json',families)
    # Pixel-space figure does not pretend to show a complete radar rain volume.
    score,i,ri,lo,la,z,ok,core,shield=best
    fig,axes=plt.subplots(1,2,figsize=(10,5),constrained_layout=True)
    for ax in axes:ax.set(xlim=(-2,1.5),ylim=(37.5,41),xlabel='Longitud',ylabel='Latitud');
    for ax in axes:
        for poly in (list(cv.geoms) if hasattr(cv,'geoms') else [cv]):
            x,y=poly.exterior.xy;ax.plot(x,y,color='black',lw=.6)
    scat=axes[0].scatter(lo[ok],la[ok],c=np.clip(z[ok],0,55),s=9,cmap='viridis',vmin=0,vmax=55)
    fig.colorbar(scat,ax=axes[0],label='Máxima reflectividad OPERA (dBZ)')
    axes[0].set_title('Radar en centros de píxeles CLAAS')
    axes[1].scatter(lo[shield],la[shield],s=9,color='#56B4E9',label='CTT <241 K')
    axes[1].scatter(lo[core],la[core],s=10,color='#D55E00',label='CTT <225 K');axes[1].legend(fontsize=8)
    axes[1].set_title('Nube fría, corregida con CTH')
    fig.suptitle(f'{day} · scan {i:02d} · selección por máximo apoyo radar ≥35 dBZ')
    fig.savefig(OUT/f'mapa_{day}.png',dpi=140);plt.close(fig)
    radar.close()
    return report,frames,saved


def surface(cfg,saved):
    archive=BASE.parents[1]/'downbursts-cv-pilot/data/processed/avamet/archive/development'
    files=[archive/f'year=2020/month={m}/data_0.parquet' for m in [7,8]]
    assert all('locked' not in str(p) for p in files)
    for p in files:source(p)
    con=duckdb.connect();con.execute("SET memory_limit='512MB'");con.execute('SET threads=2')
    data=con.execute('''SELECT station_id,observed_local,observed_utc,latitude,longitude,
        precipitation_interval_mm,precipitation_accumulated_mm FROM read_parquet(?)
        WHERE observed_utc >= TIMESTAMPTZ '2020-07-31 23:30:00+00'
        AND observed_utc < TIMESTAMPTZ '2020-08-02 00:30:00+00'
        ORDER BY station_id,observed_utc''',[list(map(str,files))]).df();con.close()
    initial=len(data);cv=cv_geometry();data=data[contains_xy(cv,data.longitude.values,data.latitude.values)].copy()
    keys=['station_id','observed_utc'];dup=data.groupby(keys).agg(n=('precipitation_interval_mm','size'),unique_rain=('precipitation_interval_mm','nunique'),unique_lat=('latitude','nunique'),unique_lon=('longitude','nunique'))
    conflict=dup[(dup.unique_rain>1)|(dup.unique_lat>1)|(dup.unique_lon>1)].index
    bad=pd.MultiIndex.from_frame(data[keys]).isin(conflict);conflicting_rows=int(bad.sum());data=data[~bad].drop_duplicates(keys).copy()
    station_rows=[];retained=[]
    for station,x in data.groupby('station_id'):
        delta=x.observed_utc.diff().dt.total_seconds()/60;positive=delta[delta>0]
        mode=float(positive.mode().iloc[0]) if len(positive) else None
        fraction=float((positive==mode).mean()) if mode is not None else 0
        stable_position=float(x.latitude.max()-x.latitude.min())<.001 and float(x.longitude.max()-x.longitude.min())<.001
        accepted=mode in cfg['cadences_minutes'] and fraction>=cfg['minimum_station_cadence_fraction'] and stable_position
        station_rows.append({'station':station,'rows':len(x),'modal_cadence_min':mode,'cadence_fraction':fraction,'stable_position_in_pilot':stable_position,'accepted_for_binary_rain_support':accepted})
        if accepted:
            x=x.copy();x['cadence_min']=mode;retained.append(x)
    pd.DataFrame(station_rows).to_csv(OUT/'avamet_control_cadencia_20200801.csv',index=False)
    base=pd.concat(retained,ignore_index=True) if retained else pd.DataFrame()
    ctx=saved['cloud'];geo=Geometry(ctx.projection.attrs);known=saved['known'];thermal=saved['thermal'];candidate=saved['candidate'];radar=Radar('2020-08-01')
    proj=Transformer.from_crs(4326,3035,always_xy=True)
    outputs=[]
    for variant in cfg['timing_variants']:
        x=base.copy()
        if x.empty:continue
        sign=1 if variant.endswith('start') else -1
        x['midtime']=x.observed_utc+pd.to_timedelta(sign*x.cadence_min/2,unit='m')
        x=x[(x.midtime>=pd.Timestamp('2020-08-01',tz='UTC'))&(x.midtime<pd.Timestamp('2020-08-02',tz='UTC'))].copy()
        valid=np.isfinite(x.precipitation_interval_mm)&(x.precipitation_interval_mm>=0)
        x=x[valid].copy();x['bin']=x.midtime.dt.floor('30min')
        agg=x.groupby(['station_id','bin']).agg(n=('midtime','size'),cadence_min=('cadence_min','first'),positive_rain=('precipitation_interval_mm',lambda a:bool((a>0).any())),max_original_field=('precipitation_interval_mm','max'),latitude=('latitude','median'),longitude=('longitude','median')).reset_index()
        agg=agg[agg.n==30/agg.cadence_min].copy();agg['variant']=variant
        agg['midtime']=agg.bin+pd.Timedelta(minutes=15);agg['cloud_known']=False;agg['core']=False;agg['candidate']=False
        agg['radar_known']=False;agg['radar_echo20']=False;agg['radar_echo35']=False;agg['cloud_distance_m']=np.nan
        nominal=ctx.time.values.astype('datetime64[ns]').astype('int64')/1e9
        offset=ctx.acquisition_offset_seconds.values
        sec=agg.midtime.astype('datetime64[ns, UTC]').astype('int64').to_numpy()/1e9
        representative=nominal+float(np.median(offset[ctx.inside_roi.values.astype(bool)]))
        frame=np.abs(sec[:,None]-representative[None,:]).argmin(axis=1)
        for i in np.unique(frame):
            ids=np.flatnonzero(frame==i);yy,xx=np.where(known[i])
            h=np.where(thermal[i,yy,xx],ctx.cth.values[i,yy,xx],0)
            lo,la,_=geo.correct(ctx.longitude.values[yy,xx],ctx.latitude.values[yy,xx],h)
            px,py=proj.transform(lo,la);tree=cKDTree(np.column_stack([px,py]))
            sub=agg.iloc[ids];sx,sy=proj.transform(sub.longitude.values,sub.latitude.values);dist,j=tree.query(np.column_stack([sx,sy]))
            ty,tx=yy[j],xx[j];actual=nominal[i]+offset[ty,tx]
            good=(dist<=cfg['cloud_search_radius_m'])&(abs(actual-sec[ids])<=450)
            index=agg.index[ids];agg.loc[index,'cloud_known']=good;agg.loc[index,'cloud_distance_m']=dist
            agg.loc[index,'core']=good&thermal[i,ty,tx]&(ctx.ctt.values[i,ty,tx]<225)
            agg.loc[index,'candidate']=good&candidate[i,ty,tx]
        for bin,sub in agg.groupby('bin'):
            ids=sub.index;seconds=sub.midtime.astype('datetime64[ns, UTC]').astype('int64').to_numpy()/1e9
            z,q,ok,*_=radar.match(sub.longitude.values,sub.latitude.values,seconds)
            agg.loc[ids,'radar_known']=ok;agg.loc[ids,'radar_echo20']=ok&(z>=20);agg.loc[ids,'radar_echo35']=ok&(z>=35)
        agg.drop(columns=['midtime']).to_csv(OUT/f'avamet_bins_{variant}.csv',index=False)
        matched=agg[agg.cloud_known&agg.radar_known];wet=matched[matched.positive_rain]
        outputs.append({'variant':variant,'complete_station_halfhours':len(agg),'stations_with_complete_bins':int(agg.station_id.nunique()),
            'common_cloud_radar_station_halfhours':len(matched),'positive_precipitation_field_halfhours':len(wet),
            'positive_rain_with_echo20':int(wet.radar_echo20.sum()),'positive_rain_with_echo35':int(wet.radar_echo35.sum()),
            'positive_rain_with_cold_core':int(wet.core.sum()),'positive_rain_with_candidate_family':int(wet.candidate.sum()),
            'cold_core_halfhours':int(matched.core.sum()),'cold_core_with_positive_rain':int((matched.core&matched.positive_rain).sum()),
            'candidate_halfhours':int(matched.candidate.sum()),'candidate_with_positive_rain':int((matched.candidate&matched.positive_rain).sum())})
    radar.close();ctx.close()
    report={'day':'2020-08-01','initial_rows_in_UTC_window':initial,'rows_with_conflicting_duplicates_removed':conflicting_rows,
        'CV_stations_seen':len(station_rows),'stations_accepted_for_binary_rain_support':sum(r['accepted_for_binary_rain_support'] for r in station_rows),
        'timing_sensitivity':outputs,'units_not_converted_to_mm_h':True,'beta_not_computed':True,
        'limitations':['One technical day, previously explored; not event-validation sample.','Surface field and interval timestamp semantics remain to be confirmed.','30-minute positive-rain support is compared with a radar composite near bin midpoint, not integrated radar rain.','Five and ten minute records kept separate by cadence; complete 30-minute bins required.','Point matches use a bounded nearest cloud centre, not exact corrected pixel footprints.','No sensor-homogeneity guarantee from this pilot.']}
    write_json(OUT/'validacion_superficie_20200801.json',report)
    return report


def main():
    if OUT.exists():raise SystemExit('Refusing to overwrite a prior pilot. Use a new version after an explicit correction.')
    OUT.mkdir();cfg=json.loads(CFG.read_text());source(CFG)
    assert not set(cfg['dates'])&set(cfg['held_out_excluded'])
    days=[];all_frames=[];summer=None
    for day in cfg['dates']:
        report,frames,saved=run_day(day,cfg);days.append(report);all_frames+=frames
        write_json(OUT/f'resumen_{day}.json',report)
        if day=='2020-08-01':summer=saved
        else:saved['cloud'].close()
        print(json.dumps({'date':day,'frames':report['frames_evaluated'],'candidate_families':report['candidate_families'],'radar_coverage':report['mean_known_to_radar_coverage_fraction']}),flush=True)
    station=surface(cfg['surface'],summer)
    fig,axes=plt.subplots(len(days),1,figsize=(11,12),constrained_layout=True)
    for ax,report in zip(axes,days):
        frame=pd.DataFrame([r for r in all_frames if r['date']==report['date']]);hours=frame.scan/4
        ax.plot(hours,frame.native_core_echo20_echo_fraction_within_cloud,label='Núcleo frío con eco ≥20 dBZ',color='#0072B2')
        ax.plot(hours,frame.native_core_echo35_echo_fraction_within_cloud,label='Núcleo frío con eco ≥35 dBZ',color='#D55E00')
        ax.set(title=report['date'],ylim=(0,1),xlim=(0,24),ylabel='Fracción de área');ax.grid(alpha=.2)
    axes[0].legend(fontsize=8);axes[-1].set_xlabel('Hora nominal UTC');fig.suptitle('Piloto de desarrollo: apoyo radar dentro del núcleo frío; no precisión convectiva')
    fig.savefig(OUT/'apoyo_radar_cinco_dias.png',dpi=140);plt.close(fig)
    final={'created_utc':datetime.now(timezone.utc).isoformat(),'status':'Development feasibility pilot completed; independent event validation pending',
        'days':days,'surface':station,'held_out_fields_inspected':False,'new_download_bytes':0,'advance_to_trends':False,
        'inputs':list(SOURCES.values()),'script_sha256':sha(Path(__file__)),'config_sha256':sha(CFG),
        'independent_episodes':3,'episodes_note':'Three consecutive October 2018 days are one episode; November 2018 and the technical summer day are separate. These selected cases are not representative controls.',
        'pixel_fractions_are_not_event_precision_or_recall':True}
    write_json(OUT/'resultado_piloto.json',final)
    print('Pilot complete',str(OUT),flush=True)


if __name__=='__main__':main()
