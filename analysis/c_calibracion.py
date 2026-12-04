"""DESVIACIONES_v2 D6: null-calibrated intervals for the dewpoint scaling rate, and the repeated gate.

Per region: (1) 100 independent full permutations of dewpoint -> SD of null slope estimates; bootstrap SE (100
day-bootstrap replicates) on 20 of them -> k = max(1, SD_null / mean SE_boot).
(2) 200 NEW permutations (different seeds), each with a 100-replicate bootstrap; calibrated interval = centre of the
percentile interval +- k * its half-width; coverage of 0 must be >= 0.92. Updates controles.json.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).parent))
import c_escalado as c

def job(args):
    reg,seed,boot=args;g=np.random.default_rng(seed);d=c._D[reg];td=g.permutation(d['td']);est=c.rate(td,d['p'])[0]
    if not boot: return reg,est,np.nan,np.nan,np.nan
    b=c.DayBoot(d['days']);bs=np.array([c.rate(td[x],d['p'][x])[0] for x in [c._draw(b,g) for _ in range(100)]])
    lo,hi=np.percentile(bs,[2.5,97.5]);return reg,est,float(np.std(bs)),float(lo),float(hi)

def main():
    regs=('ES51','ES52');calib={}
    with ProcessPoolExecutor(6,initializer=c._init,initargs=(str(c.TAB),)) as ex:
        A=list(ex.map(job,[(r,500000+10000*j+i,i<20) for j,r in enumerate(regs) for i in range(100)]))
        for r in regs:
            est=[a[1] for a in A if a[0]==r];se=[a[2] for a in A if a[0]==r and np.isfinite(a[2])]
            calib[r]=dict(sd_null=float(np.std(est)),mean_null=float(np.mean(est)),se_boot=float(np.mean(se)),k=float(max(1.0,np.std(est)/np.mean(se))))
        print(calib,flush=True)
        B=list(ex.map(job,[(r,700000+10000*j+i,True) for j,r in enumerate(regs) for i in range(200)]))
    ctl=json.loads((c.OUT/'controles.json').read_text(encoding='utf-8'));ctl['D6_calibration']=calib
    for r in regs:
        k=calib[r]['k'];cov=[]
        for a in B:
            if a[0]!=r: continue
            m=(a[3]+a[4])/2;h=(a[4]-a[3])/2*k;cov.append(m-h<=0<=m+h)
        ctl[f'{r}|dewpoint_permuted_full_calibrated_D6']=dict(share_ci_includes_0=float(np.mean(cov)),n_permutations=len(cov),passed=bool(np.mean(cov)>=0.92))
    gates=[f'{r}|dewpoint_permuted_full_calibrated_D6' for r in regs]+[f'{r}|type_permuted_H1' for r in regs]
    ctl['all_passed']=bool(all(ctl[g]['passed'] for g in gates));ctl['gates_D6']=gates
    (c.OUT/'controles.json').write_text(json.dumps(ctl,indent=1),encoding='utf-8');print(json.dumps({g:ctl[g] for g in gates},indent=1),ctl['all_passed'])

if __name__=='__main__': main()
