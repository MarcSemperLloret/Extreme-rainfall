"""Geometría de nube: rayos en el elipsoide MSG y huellas de píxel, sin ajuste de umbrales.

La intersección se resuelve a altura geodésica constante. Cada píxel se representa
por sus cuatro esquinas a la altura recuperada en su centro. Ante superposición
se conserva la cima más alta: un píxel claro no desplaza una nube alta.
"""
from pathlib import Path
import json
import sys
import numpy as np
import xarray as xr
from pyproj import CRS, Transformer, Geod
from scipy.spatial import cKDTree
from matplotlib.path import Path as Polygon
from probar_acceso import BASE, now, sha, write_json


class Geometry:
    def __init__(self, attrs):
        self.attrs = attrs
        self.a = attrs['semi_major_axis']; self.b = attrs['semi_minor_axis']
        geo = CRS.from_proj4(f'+proj=longlat +a={self.a} +b={self.b} +no_defs')
        xyz = CRS.from_proj4(f'+proj=geocent +a={self.a} +b={self.b} +units=m +no_defs')
        self.to_xyz = Transformer.from_crs(geo, xyz, always_xy=True)
        self.to_geo = Transformer.from_crs(xyz, geo, always_xy=True)
        self.project = Transformer.from_crs(geo, CRS.from_cf(attrs), always_xy=True)
        self.inverse = Transformer.from_crs(CRS.from_cf(attrs), geo, always_xy=True)
        self.sat = np.array(self.to_xyz.transform(attrs['longitude_of_projection_origin'], 0, attrs['perspective_point_height']))
        self.geod = Geod(a=self.a, b=self.b)

    def correct(self, lon, lat, height):
        lon, lat, height = np.broadcast_arrays(lon, lat, height)
        ground = np.stack(self.to_xyz.transform(lon, lat, np.zeros_like(height)),axis=-1)
        vector = ground - self.sat
        # Raised ellipsoid supplies the start; Newton resolves exact geodetic height.
        radii = np.stack([self.a+height, self.a+height, self.b+height], axis=-1)
        vv = vector/radii; ss = self.sat/radii
        aa = np.sum(vv*vv, axis=-1); bb=2*np.sum(vv*ss, axis=-1); cc=np.sum(ss*ss, axis=-1)-1
        t=(-bb-np.sqrt(bb*bb-4*aa*cc))/(2*aa)
        for _ in range(4):
            point=self.sat+t[...,None]*vector
            ll,la,hh=self.to_geo.transform(*np.moveaxis(point,-1,0))
            normal=np.stack([np.cos(np.deg2rad(la))*np.cos(np.deg2rad(ll)),np.cos(np.deg2rad(la))*np.sin(np.deg2rad(ll)),np.sin(np.deg2rad(la))],axis=-1)
            derivative=np.sum(normal*vector,axis=-1)
            t=t-(hh-height)/derivative
        point=self.sat+t[...,None]*vector
        ll,la,hh=self.to_geo.transform(*np.moveaxis(point,-1,0))
        return np.asarray(ll),np.asarray(la),np.asarray(hh)-height

    def checks(self):
        # Independent construction: known elevated point -> Earth intersection -> recovery.
        lon=np.array([-2.,0.,2.,9.]);lat=np.array([39.,0.,43.,60.]);h=np.array([12000.,0.,16000.,10000.])
        top=np.array(self.to_xyz.transform(lon,lat,h)).T; v=top-self.sat
        scale=np.array([self.a,self.a,self.b]);sv=self.sat/scale;vv=v/scale
        aa=np.sum(vv*vv,axis=1);bb=2*np.sum(vv*sv,axis=1);cc=np.sum(sv*sv)-1
        t=(-bb-np.sqrt(bb*bb-4*aa*cc))/(2*aa)
        ground=self.sat+t[:,None]*v
        apparent_lon,apparent_lat,_=self.to_geo.transform(*ground.T)
        recovered_lon,recovered_lat,residual=self.correct(apparent_lon,apparent_lat,h)
        _,_,error=self.geod.inv(lon,lat,recovered_lon,recovered_lat)
        zero_lon,zero_lat,zr=self.correct(lon,lat,np.zeros(4))
        _,_,zero_error=self.geod.inv(lon,lat,zero_lon,zero_lat)
        if np.max(error)>.02 or np.max(np.abs(residual))>.02 or np.max(zero_error)>.02:
            raise ValueError('Falla la recuperación geométrica / identidad de altura cero')
        return dict(inverse_construction_max_error_m=float(np.max(error)),height_residual_max_m=float(np.max(np.abs(residual))),zero_height_max_error_m=float(np.max(zero_error)))


def run():
    folder=BASE/'results/fase03_geometria';folder.mkdir(exist_ok=True)
    original=json.loads((BASE/'results/fase02_clasificacion/coincidencias_radar_20200801.json').read_text(encoding='utf-8'))
    paths=[BASE/'data/processed/claas'/n for n in ['ctx_20200801_valencia_margen.nc','cma_20200801_valencia_margen.nc','objetos_frios_20200801.nc']]
    paths.append(BASE/'results/fase02_clasificacion/coincidencias_radar_20200801.json')
    out=[];diagnostics=[]
    with xr.open_dataset(paths[0]) as ctx,xr.open_dataset(paths[1]) as cma,xr.open_dataset(paths[2]) as obj:
        ctx.load();cma.load();obj.load()
        geometry=Geometry(dict(ctx.projection.attrs));checks=geometry.checks()
        proj=Transformer.from_crs('EPSG:4326','EPSG:3035',always_xy=True)
        lon=ctx.longitude.values;lat=ctx.latitude.values;roi=ctx.inside_roi.values.astype(bool)
        gridx=ctx.x.values*geometry.attrs['perspective_point_height'];gridy=ctx.y.values*geometry.attrs['perspective_point_height']
        dx=abs(float(np.median(np.diff(gridx))));dy=abs(float(np.median(np.diff(gridy))))
        frames=sorted({r['cloud_time'] for r in original})
        for frame in frames:
            i=int(np.where(ctx.time.values==np.datetime64(frame))[0][0]);selection=[r for r in original if r['cloud_time']==frame]
            cq=np.nan_to_num(cma.quality_packed.values[i],nan=65535).astype('uint16');q=np.nan_to_num(ctx.quality_packed.values[i],nan=65535).astype('uint16')
            cloudy=(cma.cma.values[i]==1);good=((q&56)==8)&((q&1)==0)&((cq&56)==8)&((cq&1)==0)
            ctt=ctx.ctt.values[i];cth=ctx.cth.values[i];unc=ctx.cth_unc.values[i]
            known=roi&good&cloudy&np.isfinite(ctt)&np.isfinite(cth)&(cth>=0)&(cth<=30000)
            cy,cx=np.where(known);nominal=float((ctx.time.values[i]-np.datetime64('2020-08-01'))/np.timedelta64(1,'s'))
            actual=nominal+ctx.acquisition_offset_seconds.values[cy,cx]
            baseline_x,baseline_y=proj.transform(lon[known],lat[known])
            rx,ry=proj.transform([r['lon'] for r in selection],[r['lat'] for r in selection])
            variants={}
            for variant in ['zero','cth','cth_minus_unc','cth_plus_unc']:
                height=cth[known].copy()
                if variant=='zero':height[:]=0
                if variant in ['cth_minus_unc','cth_plus_unc']:
                    height=height+(-1 if variant=='cth_minus_unc' else 1)*unc[known]
                valid=np.isfinite(height)&(height>=0)&(height<=30000)
                height=np.clip(np.nan_to_num(height,nan=0),0,30000)
                ll,la,resid=geometry.correct(lon[known],lat[known],height)
                gx,gy=proj.transform(ll,la);tree=cKDTree(np.c_[gx,gy])
                # Pixel footprint corners at the centre's retrieved height.
                corners=[]
                for ox,oy in [(-.5,-.5),(.5,-.5),(.5,.5),(-.5,.5)]:
                    alon,alat=geometry.inverse.transform(gridx[cx]+ox*dx,gridy[cy]+oy*dy)
                    llc,lac,_=geometry.correct(alon,alat,height)
                    xx,yy=proj.transform(llc,lac);corners.append(np.c_[xx,yy])
                polygons=np.stack(corners,axis=1)
                variants[variant]=[]
                for k,row in enumerate(selection):
                    near=tree.query_ball_point([rx[k],ry[k]],6000)
                    covers=[j for j in near if valid[j] and abs(actual[j]-row['radar_seconds_of_day'])<=450 and Polygon(polygons[j]).contains_point((rx[k],ry[k]),radius=.05)]
                    if covers:
                        j=max(covers,key=lambda j:height[j])
                        item=dict(known_cloud=True,covering_cloud_pixels=len(covers),ctt_K=float(ctt[cy[j],cx[j]]),cth_m=float(cth[cy[j],cx[j]]),height_applied_m=float(height[j]),
                                  candidate=bool(obj.primary_candidate_footprint.values[i,cy[j],cx[j]]),time_residual_seconds=abs(float(actual[j]-row['radar_seconds_of_day'])),
                                  cloud_pixel_y=int(cy[j]),cloud_pixel_x=int(cx[j]))
                    else:item=dict(known_cloud=False,covering_cloud_pixels=0,ctt_K=None,cth_m=None,candidate=None)
                    variants[variant].append(item)
                _,_,shift=geometry.geod.inv(lon[known],lat[known],ll,la)
                diagnostics.append(dict(frame=frame,variant=variant,cloud_pixels=len(cy),eligible_cloud_pixels=int(valid.sum()),height_residual_max_m=float(np.max(np.abs(resid[valid]))) if valid.any() else None,shift_km_quantiles=np.quantile(shift[valid],[0,.5,.9,1]).tolist() if valid.any() else []))
                diagnostics[-1]['shift_km_quantiles']=[v/1000 for v in diagnostics[-1]['shift_km_quantiles']]
            for k,row in enumerate(selection):
                item={key:row[key] for key in ['lon','lat','radar_class','radar_seconds_of_day','echo_top_m','rain_rate_mm_h','orbit','scan','beam']}
                item.update(original_nearest_ctt_K=row['ctt_K'],original_nearest_candidate=row['cold_candidate_footprint'],variants={v:variants[v][k] for v in variants})
                out.append(item)
    counts=[]
    for variant in ['zero','cth','cth_minus_unc','cth_plus_unc']:
        for category in ['convectiva','estratiforme','otros','sin_lluvia']:
            rows=[r for r in out if r['radar_class']==category];deep=[r for r in rows if r['echo_top_m']>=8000]
            counts.append(dict(variant=variant,radar_class=category,total=len(rows),cloud_footprint_covers=sum(r['variants'][variant]['known_cloud'] for r in rows),
                               cold_candidate_covers=sum(bool(r['variants'][variant]['candidate']) for r in rows),deep_points=len(deep),
                               deep_cloud_covers=sum(r['variants'][variant]['known_cloud'] for r in deep),deep_candidate_covers=sum(bool(r['variants'][variant]['candidate']) for r in deep),
                               deep_ctt_lt225=sum(r['variants'][variant]['ctt_K'] is not None and r['variants'][variant]['ctt_K']<225 for r in deep)))
    report=dict(created=now(),status='corrección geométrica exploratoria ejecutada',checks=checks,projection=geometry.attrs,counts=counts,diagnostics=diagnostics,
                sources=[dict(path=str(p.relative_to(BASE)),sha256=sha(p)) for p in paths],script_sha256=sha(Path(__file__)),
                config_sha256=sha(BASE/'config/paralaje_v1.json'),
                limitations=['Altura constante dentro de cada píxel; altura recuperada, no medida independiente.','Geometría nominal rectificada a 0°; no efemérides de cada adquisición.','No movimiento ni interpolación temporal; mismo scan del emparejamiento anterior y límite de 450 s por píxel.','Ante huellas superpuestas se conserva la cima más alta; no usar vecino claro para ocultar nube.','CTH±incertidumbre es sensibilidad marginal, sin modelo de errores correlacionados. Fuera de rango no se extrapola.','Ausencia de huella nubosa corregida no equivale a cielo despejado ni a ausencia de convección.','Los umbrales térmicos originales permanecen sin ajustar; no se estiman tasas de acierto de eventos.'],
                method_reference='https://satpy.readthedocs.io/en/stable/api/satpy.modifiers.parallax.html')
    write_json(folder/'paralaje_20200801.json',report);write_json(folder/'coincidencias_paralaje_20200801.json',out)
    print(json.dumps(dict(checks=checks,counts=[c for c in counts if c['radar_class']=='convectiva']),ensure_ascii=False,indent=2))


if __name__=='__main__':
    if hasattr(sys.stdout,'reconfigure'):sys.stdout.reconfigure(encoding='utf-8')
    run()
