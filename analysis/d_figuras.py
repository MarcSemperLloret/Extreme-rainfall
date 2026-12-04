"""Article 9 figures at the elsarticle text width (5.40 in), house style (scientific-figures/figstyle).

fig0_mapa              study area, gauges by network, MTG-LI flash density
fig1_escalado_tipos    binned P99 vs preceding dewpoint, pooled / convective / stratiform, region x classifier
fig_atribucion         where the pooled rate comes from (climatological nulls, station-normalised rates)
fig2_fraccion_convectiva  convective fraction vs dewpoint
fig5_descomposicion_Q2 observed vs fixed-convective-fraction P99
fig3_tasas (S1)        rates by season and classifier
fig4_duraciones (S2)   rate vs accumulation duration
figS_sintetico (S3)    synthetic classifier test

usage: python d_figuras.py [names ...]
"""
from pathlib import Path
import json,sys,glob
import numpy as np
import pandas as pd
import figstyle as fs
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c
ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / 'generated/figures'
OUTPUTS = ROOT / 'outputs'
PRIMARY = c.OUT if (c.OUT / 'resultados.json').is_file() else OUTPUTS / 'primary-analysis'
FIG.mkdir(parents=True, exist_ok=True)
W = 5.40
RES=json.loads((PRIMARY/'resultados.json').read_text(encoding='utf-8'))
COL={'pooled':fs.C.black,'convective':fs.C.vermillion,'stratiform':fs.C.blue}
REG={'ES51':'Catalonia','ES52':'Valencia region'};CLS={'radar':'radar','rayos':'lightning'}

def curve(td,p,edges,q=0.99):
    n=len(edges)-1;b=np.clip(np.searchsorted(edges,td,side='right')-1,0,n-1)
    s=pd.DataFrame({'b':b,'td':td,'v':p}).groupby('b');cnt=s.size();k=cnt.index[cnt>=300]
    return s.td.median().loc[k].values,s.v.quantile(q).loc[k].values

def q2_curves(td,p,typ):
    m=np.isin(typ,['convective','stratiform']);td,p,typ=td[m],p[m],typ[m];n=c.nbins(len(td))
    e=np.quantile(td,np.linspace(0,1,n+1));b=np.clip(np.searchsorted(e,td,side='right')-1,0,n-1);fbar=(typ=='convective').mean();xs=[];obs=[];fix=[]
    for k in range(n):
        mk=b==k;v=p[mk];cv=typ[mk]=='convective';f=cv.mean()
        if f in (0,1): continue
        w=np.where(cv,fbar/f,(1-fbar)/(1-f));o=np.argsort(v);cw=np.cumsum(w[o])/w.sum()
        fix.append(v[o][np.searchsorted(cw,0.99)]);obs.append(np.quantile(v,0.99));xs.append(np.median(td[mk]))
    return np.array(xs),np.array(obs),np.array(fix)

def fig_curves(T):
    f1,a1=fs.figure(W,5.0,nrows=2,ncols=2,sharex=True,sharey=True);f2,a2=fs.figure(W,2.6,ncols=2,sharey=True);f5,a5=fs.figure(W,5.0,nrows=2,ncols=2,sharex=True,sharey=True)
    for i,reg in enumerate(('ES51','ES52')):
        for j,cls in enumerate(('radar','rayos')):
            S=c.period(T[T.region==reg],cls);td=S.td_prev3h.values;p=S.p30.values;typ=S.type.values;E=c.edges_of(td);ax=a1[i,j]
            for k in ('stratiform','convective','pooled'):
                m=np.ones(len(td),bool) if k=='pooled' else typ==k;x,y=curve(td[m],p[m],E);ax.plot(x,y,'o-',ms=2.5,lw=1.1,color=COL[k],label=k)
            x,y=curve(td,p,E);x0=np.median(x);y0=np.interp(x0,x,y);xx=np.array([x.min(),x.max()])
            ax.plot(xx,y0*1.07**(xx-x0),'--',color=fs.C.grey,lw=0.9,label='7 % per °C',zorder=0)
            ax.set_yscale('log');ax.set_title(f'{REG[reg]}, {CLS[cls]}',loc='right',fontsize=8)
            cs=np.isin(typ,['convective','stratiform']);n=c.nbins(cs.sum());e=np.quantile(td[cs],np.linspace(0,1,n+1))
            b=np.clip(np.searchsorted(e,td[cs],side='right')-1,0,n-1);g=pd.DataFrame({'b':b,'td':td[cs],'c':typ[cs]=='convective'}).groupby('b')
            a2[i].plot(g.td.median(),g.c.mean(),'o-' if cls=='rayos' else 's--',ms=2.5,lw=1.1,color=fs.C.black if cls=='rayos' else fs.C.grey,label=CLS[cls])
            x,obs,fix=q2_curves(td,p,typ);ax=a5[i,j]
            ax.plot(x,obs,'o-',ms=2.5,lw=1.1,color=fs.C.black,label='observed');ax.plot(x,fix,'o-',ms=2.5,lw=1.1,color=fs.C.purple,label='convective fraction fixed')
            ax.set_yscale('log');ax.set_title(f'{REG[reg]}, {CLS[cls]}',loc='right',fontsize=8)
        a2[i].set_title(REG[reg],loc='right',fontsize=8)
    for a in list(a1.flat)+list(a5.flat):
        a.set_yticks([2,5,10,20,50]);a.set_yticklabels(['2','5','10','20','50']);a.minorticks_off()
    for f,a in ((f1,a1),(f5,a5)):
        f.supxlabel('Dewpoint, preceding 3 h (°C)');f.supylabel('P99 of 30-min rainfall (mm)');fs.label_panels(a);fs.shared_legend(f,ncols=4)
    a2[0].set_ylabel('Convective fraction');f2.supxlabel('Dewpoint, preceding 3 h (°C)');fs.label_panels(a2);fs.shared_legend(f2,ncols=2)
    fs.save(f1,FIG/'fig1_escalado_tipos');fs.save(f2,FIG/'fig2_fraccion_convectiva');fs.save(f5,FIG/'fig5_descomposicion_Q2')

def _pt(ax,y,d,color,mk='o',mfc=None):
    if not d or not np.isfinite(d['rate']): return
    lo,hi=d['ci95'];ax.errorbar(d['rate'],y,xerr=[[d['rate']-lo],[hi-d['rate']]],fmt=mk,color=color,ms=3.5,lw=1.0,mfc=mfc or color,mec=color,mew=1.0)

def fig_atribucion():
    C=json.loads((PRIMARY/'controles.json').read_text(encoding='utf-8'));S=RES['secondary'];RB=json.loads((PRIMARY/'robustez.json').read_text(encoding='utf-8'))['espacial']
    AS=json.loads((PRIMARY/'anomalias_D12_station.json').read_text(encoding='utf-8'));AM=json.loads((PRIMARY/'anomalias_D11.json').read_text(encoding='utf-8'))
    f,ax=fs.figure(W,3.3,ncols=2,sharey=True);labels=None
    for i,reg in enumerate(('ES51','ES52')):
        a=ax[i];rows=[('pooled',S[f'{reg}|all_years|pooled'],fs.C.black,'o',None)]
        m=C[f'{reg}|dewpoint_permuted_within_month_DIAGNOSTIC'];rows.append(('null, within month',dict(rate=m['mean_rate'],ci95=[m['p2_5'],m['p97_5']]),fs.C.grey,'o','white'))
        m=RB[f'perm|{reg}|station_month'];rows.append(('null, within station-month',dict(rate=m['mean_rate'],ci95=[m['p2_5'],m['p97_5']]),fs.C.grey,'o','white'))
        rows.append(('centred on station',AS[f'{reg}|all']['pooled'],fs.C.black,'s','white'))
        rows.append(('centred on station-month',AM[f'{reg}|all']['pooled'],fs.C.black,'s',None))
        for t in ('pooled','convective','stratiform'): rows.append((f'station-month, lightning {t}',AM[f'{reg}|rayos'][t],COL[t],'D',None))
        for y,(l,d,col,mk,mfc) in enumerate(rows): _pt(a,y,d,col,mk,mfc)
        a.axvspan(6.5,7.5,color=fs.C.light,zorder=0,lw=0);a.axvline(0,color=fs.C.grey,lw=0.5);a.set_xlim(-1,14);a.set_title(REG[reg],loc='right',fontsize=8)
        labels=[r[0] for r in rows]
    ax[0].set_yticks(range(len(labels)));ax[0].set_yticklabels(labels);ax[0].invert_yaxis()
    f.supxlabel('Scaling rate of P99 30-min rainfall (% per °C)');fs.label_panels(ax);fs.save(f,FIG/'fig_atribucion')

def fig3():
    P=RES['primary'];S=RES['secondary'];f,ax=fs.figure(W,4.6,ncols=2,sharey=True)
    rows=[('all',None)]+[(s,s) for s in ('MAM','JJA','SON','DJF')];ticks=[]
    for i,reg in enumerate(('ES51','ES52')):
        a=ax[i];y=0;ticks=[]
        for lab,se in rows:
            for cls,mk in (('rayos','o'),('radar','s')):
                for k,dy in (('pooled',-0.22),('convective',0),('stratiform',0.22)):
                    d=P[f'{reg}|{cls}'][k] if se is None else S.get(f'{reg}|{cls}|{se}|{k}');_pt(a,y+dy,d,COL[k],mk)
                ticks.append((y,f'{lab}, {CLS[cls]}'));y+=1
            d=S[f'{reg}|all_years|pooled'] if se is None else S[f'{reg}|all_years|{se}|pooled'];_pt(a,y,d,fs.C.grey,'D');ticks.append((y,f'{lab}, pooled all years'));y+=1.5
        a.axvspan(6.5,7.5,color=fs.C.light,zorder=0,lw=0);a.axvline(0,color=fs.C.grey,lw=0.5);a.set_xlim(-8,22);a.set_title(REG[reg],loc='right',fontsize=8)
    ax[0].set_yticks([t for t,_ in ticks]);ax[0].set_yticklabels([l for _,l in ticks]);ax[0].invert_yaxis()
    f.supxlabel('Scaling rate of P99 30-min rainfall (% per °C)');fs.label_panels(ax)
    fs.shared_legend(f,handles=[Line2D([],[],color=COL[k],marker='o',ls='',ms=4) for k in COL]+[Line2D([],[],color=fs.C.grey,marker='D',ls='',ms=4)],labels=list(COL)+['pooled, all years'],ncols=4)
    fs.save(f,FIG/'fig3_tasas')

def fig4():
    S=RES['secondary'];P=RES['primary'];f,ax=fs.figure(W,2.8,ncols=2,sharey=True)
    for i,reg in enumerate(('ES51','ES52')):
        short='p1max' if reg=='ES51' else 'p10max';dur=[(short,1 if reg=='ES51' else 10),('p30',30),('p60',60),('p180',180)]
        for cls,ls in (('radar','-'),('rayos',':')):
            for k in ('pooled','convective','stratiform'):
                xs=[];ys=[]
                for d,mins in dur:
                    r=P[f'{reg}|{cls}'][k] if d=='p30' else S.get(f'{reg}|{cls}|{d}|{k}')
                    if r and np.isfinite(r['rate']): xs.append(mins);ys.append(r['rate'])
                ax[i].plot(xs,ys,ls,marker='o',ms=2.5,lw=1.1,color=COL[k])
        ax[i].axhspan(6.5,7.5,color=fs.C.light,zorder=0,lw=0);ax[i].set_xscale('log');ax[i].set_xticks([1,10,30,60,180]);ax[i].set_xticklabels(['1','10','30','60','180']);ax[i].set_title(REG[reg],loc='right',fontsize=8)
    ax[0].set_ylabel('Scaling rate (% per °C)');f.supxlabel('Accumulation duration (min)');fs.label_panels(ax)
    h=[Line2D([],[],color=COL[k],lw=1.2) for k in COL]+[Line2D([],[],color=fs.C.grey,ls='-',lw=1.1),Line2D([],[],color=fs.C.grey,ls=':',lw=1.1)]
    fs.shared_legend(f,handles=h,labels=list(COL)+['radar','lightning'],ncols=5);fs.save(f,FIG/'fig4_duraciones')

def fig0(T):
    import geopandas as gpd
    from matplotlib.colors import LogNorm
    geo=c.CONV/'data/raw/geografia';fl=pd.concat([pd.read_parquet(f,columns=['t','lat','lon']) for f in sorted(glob.glob(str(c.R/'b_rayos/destellos/*.parquet')))])
    fl=fl[(fl.t>='2024-07-04')&(fl.t<'2026-10-16')];yrs=(pd.Timestamp('2026-10-16')-pd.Timestamp('2024-07-04')).days/365.25
    ex=(-1.9,3.5,37.7,42.95);xb=np.arange(ex[0],ex[1]+0.1,0.1);yb=np.arange(ex[2],ex[3]+0.1,0.1)
    H,_,_=np.histogram2d(fl.lon,fl.lat,bins=[xb,yb]);area=(0.1*111.32*np.cos(np.deg2rad((yb[:-1]+yb[1:])/2)))*(0.1*110.57);dens=H/area[None,:]/yrs;dens[dens==0]=np.nan
    f,ax=fs.figure(W,5.25)
    m=ax.pcolormesh(xb,yb,dens.T,cmap='cividis',norm=LogNorm(vmin=0.5,vmax=30),rasterized=True,zorder=0)
    for code in ('ES51','ES52','ES53','ES62'):
        gpd.read_file(geo/f'{code}_NUTS2021_01M.geojson').boundary.plot(ax=ax,color='white',lw=0.9 if code in ('ES51','ES52') else 0.5,zorder=2)
    for net,col,lab in (('xema',fs.C.sky,'XEMA'),('avamet',fs.C.orange,'AVAMET')):
        st=pd.read_csv(c.R/'a_intervalos'/net/'estaciones.csv',dtype={'station':str}).drop_duplicates('station').set_index('station');used=T[T.net==net].station.astype(str).unique()
        s=st.loc[[u for u in used if u in st.index]];ax.scatter(s.lon,s.lat,s=7,color=col,edgecolor=fs.C.black,lw=0.3,zorder=3,label=f'{lab} ({len(s)} gauges)')
    ax.set_xlim(ex[0],ex[1]);ax.set_ylim(ex[2],ex[3]);ax.set_aspect(1/np.cos(np.deg2rad(40.3)));ax.set_xlabel('Longitude (°E)');ax.set_ylabel('Latitude (°N)')
    cb=f.colorbar(m,ax=ax,shrink=0.8,pad=0.02);cb.set_label('Flash density (km$^{-2}$ yr$^{-1}$)');fs.shared_legend(f,ncols=2);fs.save(f,FIG/'fig0_mapa')

def fig_sintetico():
    RB=json.loads((PRIMARY/'robustez.json').read_text(encoding='utf-8'))['sintetico']['results'];P=RES['primary']
    labs=[('true','true\nlabels'),('radar','reflectivity\nrule'),('lightning','lightning-like\n(asymmetric)'),('lightning_symmetric','lightning-like\n(symmetric)')]
    f,ax=fs.figure(W,2.9);x=np.arange(len(labs))
    for t,dx in (('convective',-0.15),('stratiform',0.15)):
        m=np.array([RB[f'{k}|{t}']['mean'] for k,_ in labs]);lo=np.array([RB[f'{k}|{t}']['p2_5'] for k,_ in labs]);hi=np.array([RB[f'{k}|{t}']['p97_5'] for k,_ in labs])
        ax.errorbar(x+dx,m,yerr=[m-lo,hi-m],fmt='o',color=COL[t],ms=4,lw=1.1)
    for reg,mk in (('ES51','^'),('ES52','v')):
        for t,dx in (('convective',-0.15),('stratiform',0.15)):
            for xi,cls in ((1,'radar'),(2,'rayos')): ax.plot(xi+dx+0.08,P[f'{reg}|{cls}'][t]['rate'],mk,color=COL[t],mfc='white',mew=1.0,ms=4.5)
    ax.axhspan(6.5,7.5,color=fs.C.light,zorder=0,lw=0);ax.set_xticks(x);ax.set_xticklabels([l for _,l in labs]);ax.set_ylabel('Recovered scaling rate (% per °C)')
    h=[Line2D([],[],color=COL['convective'],marker='o',ls='',ms=4),Line2D([],[],color=COL['stratiform'],marker='o',ls='',ms=4),Line2D([],[],color=fs.C.dark,marker='^',mfc='white',mew=1.0,ls='',ms=4.5),Line2D([],[],color=fs.C.dark,marker='v',mfc='white',mew=1.0,ls='',ms=4.5)]
    fs.shared_legend(f,handles=h,labels=['convective','stratiform','observed, Catalonia','observed, Valencia'],ncols=4);fs.save(f,FIG/'figS_sintetico')

def fig_clasificadores():
    """D17: class slopes and mixture reduction under published-type classifiers of the same intervals."""
    D=json.loads((OUTPUTS/'published-rule-sensitivities/results.json').read_text(encoding='utf-8'))
    ks=[('dasilva300','Storm-scale\nlightning'),('lightning','LI,\nthis study'),('radar','Radar'),('molnar','Event-level\nlightning')];x=np.arange(len(ks))
    f,ax=fs.figure(W,4.0,nrows=2,ncols=2,sharex=True,sharey='row',height_ratios=[1.6,1])
    for j,reg in enumerate(('ES51','ES52')):
        s=D['cells'][reg]['summary']
        def pts(a,key,dx,color,lab):
            m=np.array([s[f'{k}|{key}']['estimate'] for k,_ in ks]);ci=np.array([s[f'{k}|{key}']['ci95'] for k,_ in ks])
            a.errorbar(x+dx,m,yerr=[m-ci[:,0],ci[:,1]-m],fmt='o',color=color,ms=4,elinewidth=1.0,label=lab)
        a=ax[0,j];a.axhspan(6.9,7.0,color=fs.C.light,zorder=0,lw=3)
        pts(a,'convective',-0.08,COL['convective'],'convective');pts(a,'stratiform',0.08,COL['stratiform'],'stratiform')
        a.set_title(REG[reg],loc='right',fontsize=8)
        pts(ax[1,j],'reduction',0,fs.C.purple,'mixture reduction');ax[1,j].set_ylim(0,12);ax[1,j].set_yticks([0,4,8,12]);a.set_ylim(0,14)
    ax[0,0].set_ylabel('Class slope\n(% per °C)');ax[1,0].set_ylabel('Mixture reduction\n(points per °C)')
    for a in ax[1]: a.set_xticks(x);a.set_xticklabels([l for _,l in ks])
    fs.label_panels(ax);fs.shared_legend(f,ncols=3);fs.save(f,FIG/'fig_clasificadores')

def fig0b(T):
    """Study area for this article: (A) gauge networks on a neutral background; (B) share of heavy intervals (>= 10 mm in 30 min)
    without a flash within 30 km, per 0.25 deg cell with at least 20 such intervals (D18, common 2024-2026 sample)."""
    import geopandas as gpd
    from matplotlib.colors import BoundaryNorm
    geo=c.CONV/'data/raw/geografia';ex=(-1.6,3.45,37.75,42.9)
    H=pd.read_parquet(OUTPUTS/'heavy-rain-without-lightning/intensos.parquet');X=H[H.p30>=10].copy()
    X['cx']=np.floor(X.lon/0.25)*0.25;X['cy']=np.floor(X.lat/0.25)*0.25
    g=X.groupby(['cx','cy']).agg(n=('p30','size'),sh=('n30w30',lambda v:100*(v==0).mean())).reset_index();g=g[g.n>=20]
    f,ax=fs.figure(W,3.4,ncols=2,sharey=True)
    for a in ax:
        for code in ('ES51','ES52','ES53','ES62'):
            r=gpd.read_file(geo/f'{code}_NUTS2021_01M.geojson')
            r.plot(ax=a,color=fs.C.light if code in ('ES51','ES52') else '#EFEFEF',edgecolor=fs.C.dark if code in ('ES51','ES52') else fs.C.grey,lw=0.5,zorder=1)
        a.set_xlim(ex[0],ex[1]);a.set_ylim(ex[2],ex[3]);a.set_aspect(1/np.cos(np.deg2rad(40.3)))
    for net,col,mk,lab in (('xema',fs.C.sky,'^','XEMA'),('avamet',fs.C.orange,'o','AVAMET')):
        st=pd.read_csv(c.R/'a_intervalos'/net/'estaciones.csv',dtype={'station':str}).drop_duplicates('station').set_index('station');used=T[T.net==net].station.astype(str).unique()
        s=st.loc[[u for u in used if u in st.index]];ax[0].scatter(s.lon,s.lat,s=8,marker=mk,color=col,edgecolor=fs.C.dark,lw=0.3,zorder=3,label=f'{lab} ({len(s)})')
    ax[0].set_ylabel('Latitude (°N)');ax[0].legend(loc='lower right',frameon=False,handletextpad=0.2)
    cmap=plt.get_cmap('YlGnBu');norm=BoundaryNorm([0,5,10,20,30,45,60],cmap.N)
    for r in g.itertuples(): ax[1].add_patch(plt.Rectangle((r.cx,r.cy),0.25,0.25,facecolor=cmap(norm(r.sh)),edgecolor='white',lw=0.4,zorder=2))
    sm=plt.cm.ScalarMappable(norm=norm,cmap=cmap);cb=f.colorbar(sm,ax=ax[1],shrink=0.75,pad=0.03)
    cb.set_label('Heavy intervals without\nlightning within 30 km (%)')
    f.supxlabel('Longitude (°E)');fs.label_panels(ax);fs.save(f,FIG/'fig0_mapa_art9')

def fig_resumen():
    """Key results: stratiform radar-minus-LI difference (D15, D16), mixing reduction on the common population (D19),
    heavy rain without lightning (D18). Regions coloured as the networks in the map."""
    def load_output(path):
        return json.loads((OUTPUTS / path).read_text(encoding='utf-8'))
    D15 = load_output('classifier-comparison/results.json')
    D16 = load_output('seasonal-standardisation/results.json')
    D18 = load_output('heavy-rain-without-lightning/results.json')
    D19 = load_output('common-sample-mixture/results.json')
    RC={'ES51':fs.C.sky,'ES52':fs.C.orange};RM={'ES51':'o','ES52':'s'};dx={'ES51':-0.1,'ES52':0.1}
    f,ax=fs.figure(W,2.7,ncols=3)
    def pt(a,x,d,reg,scale=1):
        e=scale*d['estimate'];lo,hi=[scale*v for v in d['ci95']]
        a.errorbar(x+dx[reg],e,yerr=[[e-lo],[hi-e]],fmt=RM[reg],color=RC[reg],ms=4,elinewidth=1.0,mec=RC[reg],label=REG[reg])
    for reg in ('ES51','ES52'):
        for x,d in enumerate((D15['cells'][f'{reg}|block1']['summary']['radar-lightning|stratiform'],D16['cells'][f'{reg}|son']['summary']['radar-lightning|stratiform'],D16['cells'][f'{reg}|centred']['summary']['radar-lightning|stratiform'])): pt(ax[0],x,d,reg)
        for x,k in enumerate(('lightning','radar','molnar')): pt(ax[1],x,D19['cells'][reg]['summary'][k],reg)
        for x,k in enumerate((f'{reg}|10|30|no_lightning',f'{reg}|10|30|screened')): pt(ax[2],x,D18['P1'][k],reg,100)
    ax[0].axhline(0,color=fs.C.grey,lw=0.8,zorder=0);ax[0].set_xticks(range(3));ax[0].set_xticklabels(['All\nmonths','Autumn','Station–\nmonth'])
    ax[0].set_ylabel('Radar − LI stratiform\nslope (points per °C)')
    ax[1].set_xticks(range(3));ax[1].set_xticklabels(['Lightning','Radar','Event-level\nlightning']);ax[1].set_ylabel('Mixture reduction,\ncommon intervals (points per °C)');ax[1].set_ylim(0,12.5)
    ax[2].set_xticks(range(2));ax[2].set_xticklabels(['All','Available\nLI only']);ax[2].set_ylabel('Heavy intervals without\nlightning within 30 km (%)');ax[2].set_ylim(0,40);ax[2].set_xlim(-0.6,1.6)
    h=[Line2D([],[],color=RC[r],marker=RM[r],ls='',ms=4) for r in ('ES51','ES52')];fs.label_panels(ax);fs.shared_legend(f,handles=h,labels=[REG['ES51'],REG['ES52']],ncols=2);fs.save(f,FIG/'fig_resumen')

if __name__=='__main__':
    which=sys.argv[1:] or ['curves','atribucion','3','4','0','sintetico','clasificadores']
    T=c.load() if ('curves' in which or '0' in which or '0b' in which) else None
    for k in which:
        {'curves':lambda:fig_curves(T),'atribucion':fig_atribucion,'3':fig3,'4':fig4,'0':lambda:fig0(T),'sintetico':fig_sintetico,'clasificadores':fig_clasificadores,'resumen':fig_resumen,'0b':lambda:fig0b(T)}[k]()
