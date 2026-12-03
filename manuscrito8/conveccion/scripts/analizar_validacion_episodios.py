"""Objetos Tb, lluvia asociada y contraste DPR por paso/episodio; solo caché local.

No estima tendencias ni sensibilidad/especificidad de tormentas. No abre reserva.
"""
import json
import sys
from pathlib import Path
import h5py
import numpy as np
import xarray as xr
from scipy.ndimage import label
from pyproj import Geod
from shapely.geometry import shape
from shapely import contains_xy
from probar_acceso import BASE, now, sha, write_json


GEOD=Geod(ellps='WGS84')


def cv_geometry(scale='01M'):
    p=BASE/f'data/raw/geografia/ES52_NUTS2021_{scale}.geojson'
    return shape(json.loads(p.read_text(encoding='utf-8'))['features'][0]['geometry'])


def nearest_index(coords, values):
    p=np.searchsorted(coords,values);p=np.clip(p,1,len(coords)-1)
    return np.where(np.abs(coords[p]-values)<np.abs(coords[p-1]-values),p,p-1)


def grid_area(lat,lon):
    dy=float(np.median(np.diff(lat)));dx=float(np.median(np.diff(lon)))
    a=[]
    for y in lat:
        area,_=GEOD.polygon_area_perimeter([lon[0]-.5*dx,lon[0]+.5*dx,lon[0]+.5*dx,lon[0]-.5*dx],[y-.5*dy,y-.5*dy,y+.5*dy,y+.5*dy])
        a.append(abs(area)/1e6)
    return np.broadcast_to(np.array(a)[:,None],(len(lat),len(lon))).copy()


def segment(date,tb,rain,cfg):
    temperature=tb.Tb.values;lat=tb.lat.values;lon=tb.lon.values
    area=grid_area(lat,lon);xx,yy=np.meshgrid(lon,lat);cv=contains_xy(cv_geometry(),xx,yy);cv_coarse=contains_xy(cv_geometry('20M'),xx,yy)
    rain_y=nearest_index(rain.latitude.values,lat);rain_x=nearest_index(rain.longitude.values,lon)
    rain_on_tb=rain.precipitation.values[:,rain_y[:,None],rain_x[None,:]]
    labels=np.zeros(temperature.shape,dtype='int32');core=(temperature<cfg['core_K'])&np.isfinite(temperature)
    snapshots=[];parent={};previous=None;previous_areas={};offset=0
    def find(a):
        while parent[a]!=a:parent[a]=parent[parent[a]];a=parent[a]
        return a
    def union(a,b):
        a=find(a);b=find(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    for i,t in enumerate(tb.time.values):
        raw,n=label((temperature[i]<cfg['shield_K'])&np.isfinite(temperature[i]),structure=np.ones((3,3)))
        object_area=np.bincount(raw.ravel(),weights=area.ravel(),minlength=n+1)
        keep=np.flatnonzero(object_area>=cfg['minimum_shield_area_km2']);keep=keep[keep!=0]
        remap=np.zeros(n+1,dtype='int32')
        for j in keep:
            offset+=1;remap[j]=offset;parent[offset]=offset
            mask=raw==j;cm=mask&core[i];core_area=float(area[cm].sum())
            yyj,xxj=np.where(mask);candidates=rain_on_tb[i][cm&np.isfinite(rain_on_tb[i])]
            core_cv=cm&cv
            rain_cv=rain_on_tb[i][core_cv&np.isfinite(rain_on_tb[i])]
            snapshots.append(dict(id=offset,slot=i,time=str(t),area_km2=float(object_area[j]),core_area_km2=core_area,
                                  core_area_cv_km2=float(area[core_cv].sum()),minimum_Tb_K=float(temperature[i][mask].min()),
                                  maximum_core_rain_mm_h=float(candidates.max()) if candidates.size else None,
                                  maximum_cv_core_rain_mm_h=float(rain_cv.max()) if rain_cv.size else None,
                                  touches_cv=bool((mask&cv).any()),core_touches_cv=bool(core_cv.any()),
                                  boundary=bool((yyj==0).any()or(yyj==len(lat)-1).any()or(xxj==0).any()or(xxj==len(lon)-1).any()or i in [0,len(temperature)-1])))
        current=remap[raw];labels[i]=current
        current_areas={int(remap[j]):float(object_area[j]) for j in keep}
        if previous is not None:
            pairs=np.c_[previous.ravel(),current.ravel()];valid=(pairs[:,0]>0)&(pairs[:,1]>0)
            pairs=pairs[valid];weights=area.ravel()[valid]
            if pairs.size:
                unique,inverse=np.unique(pairs,axis=0,return_inverse=True);overlap=np.bincount(inverse,weights=weights)
                for (a,b),v in zip(unique,overlap):
                    if v/min(previous_areas[a],current_areas[b])>=cfg['link_overlap_fraction_of_smaller']:union(int(a),int(b))
        previous=current;previous_areas=current_areas
    groups={}
    for s in snapshots:groups.setdefault(find(s['id']),[]).append(s)
    candidate_ids=set();rows=[]
    for gid,objects in groups.items():
        slots=sorted({o['slot'] for o in objects});span=(slots[-1]-slots[0])*30
        candidate=span>=cfg['minimum_observed_span_minutes'] and max(o['core_area_km2'] for o in objects)>=cfg['minimum_core_area_km2']
        if candidate:candidate_ids.update(o['id'] for o in objects)
        rains=[o['maximum_core_rain_mm_h'] for o in objects if o['maximum_core_rain_mm_h'] is not None]
        cv_rains=[o['maximum_cv_core_rain_mm_h'] for o in objects if o['maximum_cv_core_rain_mm_h'] is not None]
        rows.append(dict(id=gid,candidate=bool(candidate),span_minutes=span,first_slot=slots[0],last_slot=slots[-1],first_time=objects[0]['time'],last_time=objects[-1]['time'],
                         touches_cv=any(o['touches_cv'] for o in objects),core_touches_cv=any(o['core_touches_cv'] for o in objects),boundary=any(o['boundary'] for o in objects),
                         maximum_core_rain_mm_h=max(rains) if rains else None,maximum_cv_core_rain_mm_h=max(cv_rains) if cv_rains else None,
                         maximum_core_area_km2=max(o['core_area_km2'] for o in objects),minimum_Tb_K=min(o['minimum_Tb_K'] for o in objects),object_ids=[o['id'] for o in objects]))
    footprint=np.isin(labels,list(candidate_ids));selected=[r for r in rows if r['candidate']];selected_cv=[r for r in selected if r['core_touches_cv']]
    source=BASE/f'data/processed/mergir/mergir_{date.replace("-", "")}_valencia_margen.nc'
    result=xr.Dataset(dict(object_id=(('time','lat','lon'),labels),cold_group_footprint=(('time','lat','lon'),footprint.astype('uint8')),core=(('time','lat','lon'),core.astype('uint8')),tb_observed=(('time','lat','lon'),np.isfinite(temperature).astype('uint8')),inside_cv=(('lat','lon'),cv.astype('uint8')),pixel_area_km2=(('lat','lon'),area)),coords=dict(time=tb.time.values,lat=lat,lon=lon))
    result.attrs.update(construct='Objeto de nube fría; no clasificación validada de toda convección',tb_source=str(source.relative_to(BASE)),tb_source_sha256=sha(source),geometry='MERGIR ya corregido por proveedor; no aplicar otro paralaje',config_sha256=sha(BASE/'config/diagnostico_tb_lluvia_v1.json'))
    target=BASE/f'data/processed/mergir/objetos_tb_{date.replace("-", "")}.nc'
    result.to_netcdf(target,encoding={k:dict(zlib=True,complevel=4) for k in result.data_vars})
    summary=dict(date=date,candidate_groups_box=len(selected),candidate_groups_with_core_in_cv=len(selected_cv),
                 groups_box_with_core_rain_ge1=sum((r['maximum_core_rain_mm_h'] or 0)>=1 for r in selected),
                 groups_cv_with_core_rain_ge1=sum((r['maximum_cv_core_rain_mm_h'] or 0)>=1 for r in selected_cv),
                 groups_cv_with_core_rain_ge10=sum((r['maximum_cv_core_rain_mm_h'] or 0)>=10 for r in selected_cv),
                 candidate_groups_touching_boundary=sum(r['boundary'] for r in selected),minimum_tb_cv_K=float(np.nanmin(temperature[:,cv])),maximum_rain_cv_mm_h=float(np.nanmax(rain_on_tb[:,cv])),
                 cv_grid_pixels=int(cv.sum()),cv_boundary_scale_changed_pixels=int((cv!=cv_coarse).sum()),
                 missing_tb_box_pixel_slots=int((~np.isfinite(temperature)).sum()),valid_tb_cv_fraction_per_slot=np.isfinite(temperature[:,cv]).mean(axis=1).tolist(),
                 area_cv_cold_core_km2_per_slot=[float(area[cv&core[i]].sum()) for i in range(len(core))],
                 area_cv_cold_group_km2_per_slot=[float(area[cv&footprint[i]].sum()) for i in range(len(core))],
                 precipitation_cv_peak_mm_h_per_slot=[float(np.nanmax(rain_on_tb[i][cv])) for i in range(len(core))],
                 object_product=str(target.relative_to(BASE)),groups=rows,objects=snapshots)
    return summary,footprint


def radar_points(date,paths,tb,rain,footprint,cfg):
    rows=[];passes=[];token=date.replace('-','');region=cfg['box']
    for rel in paths:
        p=BASE/rel['path']
        with h5py.File(p) as f:
            la=f['FS/Latitude'][:];lo=f['FS/Longitude'][:];year=f['FS/ScanTime/Year'][:];month=f['FS/ScanTime/Month'][:];day=f['FS/ScanTime/DayOfMonth'][:]
            same=(year==int(date[:4]))&(month==int(date[5:7]))&(day==int(date[8:10]))
            mask=(la>=region['south'])&(la<=region['north'])&(lo>=region['west'])&(lo<=region['east'])&same[:,None]
            typ=f['FS/CSF/typePrecip'][:];major=np.where(typ>0,typ//10000000,0)
            q=f['FS/FLG/qualityFlag'][:];dq=f['FS/scanStatus/dataQuality'][:]
            good=(q==0).all(axis=-1)&(dq==0).all(axis=-1)[:,None]
            if 'FS/PRE/heightStormTop' in f:
                height=f['FS/PRE/heightStormTop'][:]
            else:
                with h5py.File(BASE/'data/raw/dpr_altura_20200801'/p.name) as hf:height=hf['FS/PRE/heightStormTop'][:]
            rate=f['FS/SLV/precipRateNearSurface'][:];seconds=f['FS/ScanTime/SecondOfDay'][:]
            cv=contains_xy(cv_geometry(),lo,la);coarse=contains_xy(cv_geometry('20M'),lo,la)
            deep=(major==2)&(height>=8000)&mask&good
            deep_labels,n=label(deep,structure=np.ones((3,3)))
            cv_clusters=len(set(deep_labels[deep&cv]))
            passes.append(dict(date=date,orbit=p.name,regional_pixels=int(mask.sum()),quality_good_pixels=int((mask&good).sum()),
                               cv_pixels=int((mask&cv).sum()),cv_convective_pixels=int((mask&cv&good&(major==2)).sum()),cv_deep_convective_pixels=int((deep&cv).sum()),
                               box_deep_convective_clusters=n,cv_deep_convective_clusters=cv_clusters,cv_boundary_scale_changed_pixels=int((mask&(cv!=coarse)).sum())))
            scan,beam=np.where(mask);lat=la[mask];lon=lo[mask];sec=seconds[scan]
            yi=nearest_index(tb.lat.values,lat);xi=nearest_index(tb.lon.values,lon)
            _,_,distance=GEOD.inv(lon,lat,tb.lon.values[xi],tb.lat.values[yi])
            nominal=(tb.time.values-np.datetime64(date))/np.timedelta64(1,'s')
            delta=abs(nominal[:,None]-sec[None,:]);ti=delta.argmin(axis=0);dt=delta[ti,np.arange(len(ti))]
            ry=nearest_index(rain.latitude.values,lat);rx=nearest_index(rain.longitude.values,lon);ri=np.floor(sec/1800).astype(int)
            for k in range(len(sec)):
                i=int(scan[k]);j=int(beam[k]);temp=float(tb.Tb.values[ti[k],yi[k],xi[k]])
                match=bool(distance[k]<=6000 and dt[k]<=900 and np.isfinite(temp) and good[i,j])
                code=int(typ[i,j]);category={1:'estratiforme',2:'convectiva',3:'otros'}.get(int(major[i,j]),'sin_lluvia' if code==-1111 else 'sin_clasificar')
                r=float(rain.precipitation.values[ri[k],ry[k],rx[k]]) if 0<=ri[k]<48 else None
                rows.append(dict(date=date,orbit=p.name,scan=i,beam=j,lat=float(lat[k]),lon=float(lon[k]),inside_cv=bool(cv[i,j]),
                                 radar_class=category,echo_top_m=float(height[i,j]),radar_rain_mm_h=float(rate[i,j]) if rate[i,j]>=0 else None,
                                 deep_cluster_id=int(deep_labels[i,j]),radar_seconds_of_day=float(sec[k]),matched_nominal=match,
                                 nominal_time_residual_seconds=float(dt[k]),distance_m=float(distance[k]),radar_quality_codes=q[i,j].tolist(),scan_quality_codes=dq[i].tolist(),
                                 tb_time=str(tb.time.values[ti[k]]),tb_K=temp if np.isfinite(temp) else None,
                                 cold_group_footprint=bool(footprint[ti[k],yi[k],xi[k]]),imerg_rain_mm_h=r if r is not None and np.isfinite(r) else None))
    counts=[]
    for scope in ['box','cv']:
        for category in ['convectiva','estratiforme','otros','sin_lluvia','sin_clasificar']:
            a=[r for r in rows if r['matched_nominal'] and r['radar_class']==category and (scope=='box' or r['inside_cv'])]
            deep=[r for r in a if r['radar_class']=='convectiva' and r['echo_top_m']>=8000]
            counts.append(dict(date=date,scope=scope,radar_class=category,matched_points=len(a),points_tb_lt225=sum(r['tb_K']<225 for r in a),points_tb_lt241=sum(r['tb_K']<241 for r in a),
                               points_in_cold_group=sum(r['cold_group_footprint'] for r in a),deep_convective_points=len(deep),deep_points_in_cold_group=sum(r['cold_group_footprint'] for r in deep),
                               deep_points_tb_lt225=sum(r['tb_K']<225 for r in deep),deep_points_tb_lt241=sum(r['tb_K']<241 for r in deep),
                               points_imerg_ge1=sum((r['imerg_rain_mm_h'] or 0)>=1 for r in a),
                               points_tb_eq225=sum(r['tb_K']==225 for r in a),deep_points_tb_eq225=sum(r['tb_K']==225 for r in deep),
                               points_positive_surface_radar_rain=sum((r['radar_rain_mm_h'] or 0)>0 for r in a),
                               points_surface_radar_rain_ge1=sum((r['radar_rain_mm_h'] or 0)>=1 for r in a),
                               deep_points_positive_surface_radar_rain=sum((r['radar_rain_mm_h'] or 0)>0 for r in deep)))
    return rows,passes,counts


def external_window(tb,rain,footprint,rows):
    """Contextualización exploratoria de un episodio documentado por AEMET."""
    config_path=BASE/'config/comprobacion_externa_noviembre_v1.json'
    cfg=json.loads(config_path.read_text(encoding='utf-8'));city=cfg['city_reference']
    xx,yy=np.meshgrid(tb.lon.values,tb.lat.values)
    _,_,distance=GEOD.inv(np.full_like(xx,city['longitude']),np.full_like(yy,city['latitude']),xx,yy)
    nearby=(distance<=cfg['diagnostic_radius_m'])&contains_xy(cv_geometry(),xx,yy)
    ry,rx=np.meshgrid(rain.latitude.values,rain.longitude.values,indexing='ij')
    _,_,rd=GEOD.inv(np.full_like(rx,city['longitude']),np.full_like(ry,city['latitude']),rx,ry)
    rain_near=(rd<=cfg['diagnostic_radius_m'])&contains_xy(cv_geometry(),rx,ry)
    ti=np.flatnonzero((tb.time.values>=np.datetime64(cfg['window_utc_begin']))&(tb.time.values<np.datetime64(cfg['window_utc_end_exclusive'])))
    assert len(ti)==12 and nearby.any() and rain_near.any()
    slots=[]
    for i in ti:
        slots.append(dict(time_utc=str(tb.time.values[i]),minimum_tb_near_city_K=float(np.nanmin(tb.Tb.values[i][nearby])),
                          very_cold_pixels_near_city=int((tb.Tb.values[i][nearby]<225).sum()),
                          cold_group_pixels_near_city=int(footprint[i][nearby].sum()),
                          maximum_imerg_near_city_mm_h=float(np.nanmax(rain.precipitation.values[i][rain_near]))))
    return dict(config=cfg,config_sha256=sha(config_path),tb_pixels_in_buffer=int(nearby.sum()),imerg_pixels_in_buffer=int(rain_near.sum()),
                slots=slots,slots_with_very_cold_pixels=sum(s['very_cold_pixels_near_city']>0 for s in slots),
                slots_with_group_footprint=sum(s['cold_group_pixels_near_city']>0 for s in slots),
                minimum_tb_K=min(s['minimum_tb_near_city_K'] for s in slots),
                maximum_imerg_mm_h=max(s['maximum_imerg_near_city_mm_h'] for s in slots),
                cv_radar_points_in_window=sum(r['inside_cv'] and 43200<=r['radar_seconds_of_day']<64800 for r in rows),
                interpretation='La presencia de un grupo en otra hora del día no demuestra que se haya captado esta fase del episodio.')


def run():
    spec=json.loads((BASE/'config/validacion_episodios_v1.json').read_text(encoding='utf-8'));cfg=json.loads((BASE/'config/diagnostico_tb_lluvia_v1.json').read_text(encoding='utf-8'));cfg['box']=spec['box']
    received=json.loads((BASE/'results/fase03_geometria/adquisicion_episodios.json').read_text(encoding='utf-8'))
    expected={x['date'] for x in spec['development']};available={x['date'] for x in received['days']}
    if expected!=available:raise ValueError('La adquisición de desarrollo no está completa')
    all_rows=[];all_passes=[];summaries=[];counts=[];sources=[]
    for day in received['days']:
        date=day['date'];token=date.replace('-','')
        tp=BASE/f'data/processed/mergir/mergir_{token}_valencia_margen.nc';rp=BASE/f'data/processed/imerg/imerg_final_v07b_{token}_valencia_margen.nc'
        sources.extend([dict(path=str(p.relative_to(BASE)),sha256=sha(p)) for p in [tp,rp]])
        sources.extend(day['radar_files'])
        with xr.open_dataset(tp) as tb,xr.open_dataset(rp) as rain:
            tb.load();rain.load()
            summary,footprint=segment(date,tb,rain,cfg)
            row,passes,count=radar_points(date,day['radar_files'],tb,rain,footprint,cfg)
            if date=='2018-11-16':write_json(BASE/'results/fase03_geometria/comprobacion_noviembre.json',external_window(tb,rain,footprint,row))
        summary.update(episode=day['episode'],role=day['role']);summaries.append(summary);all_rows.extend(row);all_passes.extend(passes);counts.extend(count)
        print(json.dumps({k:summary[k] for k in ['date','candidate_groups_box','candidate_groups_with_core_in_cv','groups_cv_with_core_rain_ge1','minimum_tb_cv_K','maximum_rain_cv_mm_h']}),flush=True)
    out=BASE/'results/fase03_geometria'
    write_json(out/'objetos_tb_episodios.json',summaries);write_json(out/'radar_tb_coincidencias.json',all_rows)
    report=dict(updated=now(),status='desarrollo exploratorio ejecutado; validación reservada pendiente',days=len(summaries),sources=sources,script_sha256=sha(Path(__file__)),
                config_sha256=sha(BASE/'config/diagnostico_tb_lluvia_v1.json'),passes=all_passes,counts=counts,
                held_out_fields_inspected=False,advance_to_trends=False,
                limitations=['Los días pertenecen a dos episodios de otoño, un técnico y dos comparaciones de calendario; no son siete eventos independientes.','Tb/IMERG comparten IR; el contraste independiente es DPR y está limitado por cobertura orbital y tiempo nominal.','La huella fría es un constructo distinto de cualquier clase convectiva radar; no convertir frecuencias puntuales en precisión/exhaustividad de tormentas.','Los controles de calendario no son ausencia de convección etiquetada.','No se mide advección ni enfriamiento rápido y no se valida aún la clasificación de convección menos profunda.','Los objetos que tocan límites de caja/día están truncados.','La reserva septiembre 2019 no se usa para desarrollo.'])
    write_json(out/'validacion_tb_lluvia_radar.json',report)
    print(json.dumps(dict(days=report['days'],passes=len(all_passes),radar_points=len(all_rows),cv_convective_points=sum(r['inside_cv'] and r['radar_class']=='convectiva' for r in all_rows),cv_deep_convective_points=sum(r['inside_cv'] and r['radar_class']=='convectiva' and r['echo_top_m']>=8000 for r in all_rows)),ensure_ascii=False))


if __name__=='__main__':
    if hasattr(sys.stdout,'reconfigure'):sys.stdout.reconfigure(encoding='utf-8')
    run()
