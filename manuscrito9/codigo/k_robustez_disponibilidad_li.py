"""D14: LI coverage sensitivity and paired day/3-day/7-day bootstrap.

Run after j_auditoria_li.py: python codigo/k_robustez_disponibilidad_li.py
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
import argparse
import hashlib
import json
import time

import numpy as np
import pandas as pd
import c_escalado as c
import g_robustez_temporal as g

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'resultados/disponibilidad_LI_D14_20261024'
TABLE = None
COMBINATIONS = (('full', 1), ('available', 1), ('quality', 1), ('quality', 3), ('quality', 7))


def covered(times, spans):
    a = np.array([p[0] for p in spans], dtype='datetime64[s]').astype('int64')
    b = np.array([p[1] for p in spans], dtype='datetime64[s]').astype('int64')
    if len(a) == 0:
        return np.zeros(len(times), dtype=bool)
    t = times.to_numpy(dtype='datetime64[s]').astype('int64')
    left, right = t - 1800, t + 3600
    ix = np.searchsorted(a, left, side='right') - 1
    safe = np.maximum(ix, 0)
    return (ix >= 0) & (b[safe] >= right)


def initialise():
    global TABLE
    TABLE = pd.read_parquet(OUT / 'tabla_LI_con_disponibilidad.parquet')


def calendar_blocks(S, length):
    start, end = pd.Timestamp('2024-07-04'), pd.Timestamp('2026-10-16')
    n_days = (end - start).days
    code = ((S.bin_start.dt.normalize() - start).dt.days).to_numpy()
    order = np.argsort(code, kind='stable')
    bounds = np.searchsorted(code[order], np.arange(n_days + 1))
    parts = [order[bounds[d]:bounds[d + 1]] for d in range(n_days)]

    def draw(rng):
        starts = rng.integers(0, n_days - length + 1, int(np.ceil(n_days / length)))
        days = (starts[:, None] + np.arange(length)).reshape(-1)[:n_days]
        return np.concatenate([parts[d] for d in days])
    return draw


def job(args):
    region, selection, length, seed, n_boot, k, signature = args
    S = TABLE[TABLE.region == region]
    if selection != 'full':
        S = S[S[selection]]
    S = S.reset_index(drop=True)
    td, rain, typ = S.td_prev3h.to_numpy(), S.p30.to_numpy(), S.type.to_numpy()
    point = g.estimate(td, rain, typ)
    boot = c.DayBoot(S.day.to_numpy())
    draw = (lambda rng: c._draw(boot, rng)) if length == 1 else calendar_blocks(S, length)
    rng = np.random.default_rng(seed)
    rows = []
    start = time.monotonic()
    for j in range(n_boot):
        ix = draw(rng)
        rows.append(g.estimate(td[ix], rain[ix], typ[ix]))
        if (j + 1) % 100 == 0:
            print(region, selection, length, j + 1, '/', n_boot, f'{time.monotonic()-start:.1f}s', flush=True)
    metrics = g.summarise(point, rows, k)
    # D14 applies the existing D6 multiplier to every slope and slope difference;
    # the Q2 ratio itself retains its descriptive percentile interval.
    for key in ('q2_observed', 'q2_fixed', 'q2_difference', 'q2_type_mean', 'q2_denominator'):
        lo, hi = metrics[key]['ci95']
        if lo is not None and hi is not None:
            middle = (lo + hi) / 2
            metrics[key]['ci95'] = [middle + (lo-middle)*k, middle + (hi-middle)*k]
    lo, hi = metrics['q2_denominator']['ci95']
    metrics['ratio_diagnostics']['denominator_ci_includes_zero'] = bool(lo <= 0 <= hi)
    return dict(region=region, selection=selection, block_days=length,
                bootstrap='paired wet-day' if length == 1 else 'paired moving blocks of calendar days',
                seed=seed, replicates=n_boot, signature=signature,
                wet_intervals=len(S), wet_days=S.day.nunique(),
                first_interval=str(S.bin_start.min()), last_interval=str(S.bin_start.max()),
                classes={str(a): int(b) for a, b in S.type.value_counts().items()},
                calibration_factor=k, metrics=metrics, draws=rows,
                elapsed_seconds=time.monotonic()-start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--replicates', type=int, default=1000)
    args = parser.parse_args()
    assert args.replicates >= 1000
    ctl = json.loads((c.OUT / 'controles.json').read_text(encoding='utf-8'))
    assert ctl['all_passed']
    paths = [c.TAB, c.OUT / 'controles.json', Path(c.__file__), Path(g.__file__), Path(__file__),
             ROOT / 'PLAN_D14_DISPONIBILIDAD_LI_20261024.md', OUT / 'cobertura_union.json', OUT / 'auditoria.json']
    hashes = {str(p): g.sha(p) for p in paths}
    signature = hashlib.sha256(json.dumps(dict(hashes=hashes, replicates=args.replicates), sort_keys=True).encode()).hexdigest()
    g.save(OUT / 'manifest_calculo.json', dict(signature=signature, hashes=hashes,
           created_utc=datetime.now(timezone.utc).isoformat(), replicates=args.replicates,
           inference='Exploratory D14, no new confirmatory tests', numpy=np.__version__, pandas=pd.__version__))
    T = c.period(c.load(), 'rayos').reset_index(drop=True)
    spans = json.loads((OUT / 'cobertura_union.json').read_text(encoding='utf-8'))
    for mode in ('available', 'quality'):
        T[mode] = covered(T.bin_start, spans[mode])
    T.to_parquet(OUT / 'tabla_LI_con_disponibilidad.parquet', index=False)
    for key, cols in [('mensual', ['region', 'month']), ('por_clase', ['region', 'type'])]:
        V = T.assign(month=T.bin_start.dt.strftime('%Y-%m'))
        rows = V.groupby(cols).agg(n=('type', 'size'), available=('available', 'sum'), quality=('quality', 'sum')).reset_index()
        rows.to_json(OUT / f'cobertura_{key}.json', orient='records', indent=1)
    print(T.groupby('region')[['available', 'quality']].agg(['size', 'sum']).to_string(), flush=True)
    tasks = []
    cells = {}
    for ri, region in enumerate(('ES51', 'ES52')):
        k = float(ctl.get('D6_calibration', {}).get(region, {}).get('k', 1.0))
        for si, (selection, length) in enumerate(COMBINATIONS):
            tasks.append((region, selection, length, 2026102400 + ri * 100 + si, args.replicates, k, signature))
    with ProcessPoolExecutor(args.workers, initializer=initialise) as ex:
        for future in as_completed([ex.submit(job, task) for task in tasks]):
            v = future.result()
            key = f"{v['region']}|{v['selection']}|{v['block_days']}"
            if v['selection'] == 'full':
                old = json.loads((ROOT / 'resultados/robustez_temporal_D13_20261020' / f"{v['region']}_full.json").read_text(encoding='utf-8'))
                for metric in g.METRICS:
                    a, b = v['metrics'][metric]['estimate'], old['metrics'][metric]['estimate']
                    assert abs(a-b) < 1e-9, (key, metric, a, b)
                v['reproduces_D13_point_estimates'] = True
            g.save(OUT / (key.replace('|', '_') + '.json'), v)
            cells[key] = {a: b for a, b in v.items() if a != 'draws'}
            print('SAVED', key, flush=True)
    g.save(OUT / 'results.json', dict(signature=signature, cells=dict(sorted(cells.items()))))
    print('COMPLETE D14', flush=True)


if __name__ == '__main__':
    main()
