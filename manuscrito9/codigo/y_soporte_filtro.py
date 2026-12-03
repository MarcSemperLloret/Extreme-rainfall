"""D20: (A) support of the class P99s per common dewpoint bin; (B) sensitivity to the >= 20 mm neighbour-corroboration filter.
Plan: PLAN_D20_SOPORTE_Y_FILTRO_20261025.md. Output: resultados/soporte_filtro_D20/results.json

usage: python y_soporte_filtro.py [--replicates 1000]
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,glob,hashlib,json,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
import c_tabla as ct
import f_clasificadores as f
import m_contraste_clasificadores as m

OUT=Path(__file__).resolve().parents[1]/'resultados/soporte_filtro_D20';_D={}

def dropped():
    """the >= 20 mm intervals removed by the neighbour filter, rebuilt with the c_tabla logic."""
    import b_radar as br
    G=br.gauges();parts=[]
    for net in ('xema','avamet'):
        cc=ct.completeness(net);years=cc[cc.ok].groupby('station').year.apply(set)
        st=pd.read_csv(ct.A/net/'estaciones.csv',dtype={'station':str}).dropna(subset=['lat','lon']).set_index('station')
        keep=[s for s,ys in years.items() if len(ys)>=ct.MINY[net] and (net,s) in G and s in st.index]
        x,y=ct.TO.transform(st.loc[keep,'lon'].values,st.loc[keep,'lat'].values);xy=dict(zip(keep,zip(x,y)))
        tr=cKDTree(np.column_stack([x,y]));drop=set()
        for i,j in tr.query_pairs(1000):
            a,b=keep[i],keep[j];drop.add(b if len(years[a])>=len(years[b]) else a)
        keep=[s for s in keep if s not in drop]
        w=pd.concat([pd.read_parquet(fn) for fn in sorted(glob.glob(str(ct.A/net/'humedos_*.parquet')))]);w['station']=w.station.astype(str)
        w=w[w.station.isin(keep)];w=w[[y_ in years[s] for s,y_ in zip(w.station,w.bin_start.dt.year)]];w=w[w.p30<=120]
        kx=np.array([xy[s] for s in keep]);tr=cKDTree(kx);neigh={keep[i]:{keep[j] for j in tr.query_ball_point(kx[i],25000)}-{keep[i]} for i in range(len(keep))}
        wet1=w[w.p30>=1].groupby('bin_start').station.apply(set).to_dict()
        heavy=w.p30>=20;okh=np.array([bool(neigh[s]&wet1.get(b,set())) for s,b in zip(w.station[heavy],w.bin_start[heavy])],bool)
        bad=w[heavy][~okh];bad=bad[bad.td_prev3h.notna()].copy();bad['net']=net;bad['region']={'xema':'ES51','avamet':'ES52'}[net];parts.append(bad)
    D=pd.concat(parts,ignore_index=True);D['month']=D.bin_start.dt.month;D['day']=D.bin_start.dt.floor('D')
    D['season']=D.month.map({12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'})
    return D

def support(T):
    out={}
    for reg in ('ES51','ES52'):
        S=T[T.region==reg];td=S.td_prev3h.to_numpy();p=S.p30.to_numpy();day=S.day.to_numpy();E=c.edges_of(td);n=len(E)-1
        b=np.clip(np.searchsorted(E,td,side='right')-1,0,n-1)
        for k in ('lightning','lightning_px','radar','combined'):
            for t in ('convective','stratiform'):
                mk=(S[k]==t).to_numpy();rows=[]
                for j in range(n):
                    sel=mk&(b==j)
                    if sel.sum()<300: continue
                    q=np.quantile(p[sel],0.99);ex=sel&(p>=q);rows.append((int(sel.sum()),int(ex.sum()),int(len(np.unique(day[ex])))))
                a=np.array(rows)
                out[f'{reg}|{k}|{t}']=dict(bins=int(len(a)),n_min=int(a[:,0].min()),n_median=float(np.median(a[:,0])),exceed_min=int(a[:,1].min()),days_min=int(a[:,2].min()),days_median=float(np.median(a[:,2])))
    return out

def qstats(td,p,lab):
    s=m.stats(td,p,lab)
    return {k:s[k] for k in ('pooled','lightning|convective','lightning|stratiform','radar|convective','radar|stratiform','radar-lightning|stratiform','radar-lightning|convective','lightning|reduction','radar|reduction')}

def _init():
    T=c.load();D=dropped();keep_cols=[x for x in T.columns if x in D.columns];A=pd.concat([T,D[keep_cols]],ignore_index=True)
    _D['full']={'filtered':T,'unfiltered':A}
    orig=c.load
    c.load=lambda:A;U,_=f.build();c.load=orig;F,_=f.build()
    _D['common']={'filtered':F,'unfiltered':U};_D['n_dropped']=D.groupby('region').size().to_dict()

def job(args):
    reg,seed,nb=args;res={}
    Ff=_D['full']['filtered'];Fu=_D['full']['unfiltered']
    Cf=_D['common']['filtered'];Cu=_D['common']['unfiltered']
    Ff=Ff[Ff.region==reg];Fu=Fu[Fu.region==reg];Cf=Cf[Cf.region==reg].reset_index(drop=True);Cu=Cu[Cu.region==reg].reset_index(drop=True)
    g=np.random.default_rng(seed)
    def draw_days(days,pick):
        idx=pd.Index(days)
        return None
    # full record pooled slope, paired by days
    df,du=Ff.day.to_numpy(),Fu.day.to_numpy();alld=np.unique(np.r_[df,du])
    gf={d:i for d,i in pd.Series(np.arange(len(df))).groupby(df)};gu={d:i for d,i in pd.Series(np.arange(len(du))).groupby(du)}
    cf={d:i for d,i in pd.Series(np.arange(len(Cf))).groupby(Cf.day.to_numpy())};cu={d:i for d,i in pd.Series(np.arange(len(Cu))).groupby(Cu.day.to_numpy())}
    tdf,pf=Ff.td_prev3h.to_numpy(),Ff.p30.to_numpy();tdu,pu=Fu.td_prev3h.to_numpy(),Fu.p30.to_numpy()
    labf={k:Cf[k].to_numpy() for k in m.CLS};labu={k:Cu[k].to_numpy() for k in m.CLS}
    est=dict(full_pooled_filtered=c.rate(tdf,pf)[0],full_pooled_unfiltered=c.rate(tdu,pu)[0])
    sf=qstats(Cf.td_prev3h.to_numpy(),Cf.p30.to_numpy(),labf);su=qstats(Cu.td_prev3h.to_numpy(),Cu.p30.to_numpy(),labu)
    for k in sf: est[f'{k}|filtered']=sf[k];est[f'{k}|unfiltered']=su[k];est[f'{k}|change']=su[k]-sf[k]
    est['full_pooled|change']=est['full_pooled_unfiltered']-est['full_pooled_filtered']
    cdays=np.unique(np.r_[Cf.day.to_numpy(),Cu.day.to_numpy()]);reps=[]
    for _ in range(nb):
        pk=g.choice(alld,len(alld));i_f=np.concatenate([gf[d].values for d in pk if d in gf]);i_u=np.concatenate([gu[d].values for d in pk if d in gu])
        r=dict(full_pooled_filtered=c.rate(tdf[i_f],pf[i_f])[0],full_pooled_unfiltered=c.rate(tdu[i_u],pu[i_u])[0])
        pk=g.choice(cdays,len(cdays));j_f=np.concatenate([cf[d].values for d in pk if d in cf]);j_u=np.concatenate([cu[d].values for d in pk if d in cu])
        a=qstats(Cf.td_prev3h.to_numpy()[j_f],Cf.p30.to_numpy()[j_f],{k:v[j_f] for k,v in labf.items()});bb=qstats(Cu.td_prev3h.to_numpy()[j_u],Cu.p30.to_numpy()[j_u],{k:v[j_u] for k,v in labu.items()})
        for k in a: r[f'{k}|filtered']=a[k];r[f'{k}|unfiltered']=bb[k];r[f'{k}|change']=bb[k]-a[k]
        r['full_pooled|change']=r['full_pooled_unfiltered']-r['full_pooled_filtered'];reps.append(r)
    summ={k:dict(estimate=float(v),ci95=c.ci([x[k] for x in reps],False)) for k,v in est.items()}
    return reg,dict(n_full=dict(filtered=int(len(Ff)),unfiltered=int(len(Fu))),n_common=dict(filtered=int(len(Cf)),unfiltered=int(len(Cu))),summary=summ)

def main():
    a=argparse.ArgumentParser();a.add_argument('--replicates',type=int,default=1000);a=a.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    F,_=f.build();res={'plan':'PLAN_D20_SOPORTE_Y_FILTRO_20261025.md','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'support':support(F)}
    with ProcessPoolExecutor(2,initializer=_init) as ex:
        res['filter']={reg:o for reg,o in ex.map(job,[(r,20261824+100*j,a.replicates) for j,r in enumerate(('ES51','ES52'))])}
    crit={}
    for reg,o in res['filter'].items():
        s=o['summary'];big=[k for k in s if k.endswith('|change') and abs(s[k]['estimate'])>1]
        f0=s['radar-lightning|stratiform|filtered'];u0=s['radar-lightning|stratiform|unfiltered']
        lost=(f0['ci95'][1]<0) and not (u0['ci95'][1]<0)
        crit[reg]=dict(changes_over_1=big,stratiform_sign_or_ci_lost=bool(lost or np.sign(f0['estimate'])!=np.sign(u0['estimate'])),robust=bool(not big and not lost))
    res['criterion']=crit
    (OUT/'results.json').write_text(json.dumps(res,indent=1,default=float),encoding='utf-8')
    for k,v in res['support'].items(): print(k,v)
    for reg,o in res['filter'].items():
        print(reg,o['n_full'],o['n_common'])
        for k,v in o['summary'].items():
            if k.endswith('change') or 'stratiform' in k: print('  ',k,round(v['estimate'],2),[round(x,2) for x in v['ci95']])
    print(json.dumps(crit,indent=1))

if __name__=='__main__': main()
