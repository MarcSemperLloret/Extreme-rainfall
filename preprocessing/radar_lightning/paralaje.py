"""D2: parallax correction of MTG-LI L2 flash positions (sensitivity analysis).

Spherical Earth (R = 6378.137 km), geostationary satellite at 0 deg longitude (r = 42164 km). The L2 position P is
taken as the ground intersection of the line of sight; the emission point is where the same line of sight crosses
the sphere of radius R + H, and the corrected position is its vertical projection to the ground.
Writes corrected daily flash files to b_rayos/destellos_paralaje_H{H}km/.

usage: python paralaje.py 8 [6 10]
"""
from pathlib import Path
import glob,sys
import numpy as np
import pandas as pd
CONV=Path(__file__).resolve().parents[2]/'preprocessing/observations';FL=CONV/'results/art9_escalado/b_rayos/destellos'
RE,RS=6378.137,42164.0

def correct(lat,lon,H):
    la,lo=np.radians(lat),np.radians(lon);P=RE*np.stack([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
    S=np.array([RS,0,0])[:,None];D=P-S                                  # line of sight satellite -> ground point
    a=(D*D).sum(0);b=2*(S*D).sum(0);c=(S*S).sum(0)-(RE+H)**2
    t=(-b-np.sqrt(b*b-4*a*c))/(2*a)                                      # first crossing (nearer the satellite)
    X=S+t*D;X=X/np.linalg.norm(X,axis=0)
    return np.degrees(np.arcsin(X[2])),np.degrees(np.arctan2(X[1],X[0]))

def main(H):
    out=FL.parent/f'destellos_paralaje_H{H:g}km';out.mkdir(exist_ok=True)
    for f in sorted(glob.glob(str(FL/'*.parquet'))):
        d=pd.read_parquet(f)
        if len(d): d['lat'],d['lon']=correct(d.lat.values.astype(float),d.lon.values.astype(float),H)
        d.to_parquet(out/Path(f).name,index=False)
    print('ok',out)

if __name__=='__main__':
    lat,lon=correct(np.array([41.0,39.5]),np.array([1.0,-0.4]),8.0);print('check shift (km):',[(round((41.0-lat[0])*111.2,2),round((1.0-lon[0])*111.2*np.cos(np.radians(41)),2)),(round((39.5-lat[1])*111.2,2),round((-0.4-lon[1])*111.2*np.cos(np.radians(39.5)),2))])
    for h in sys.argv[1:]: main(float(h))
