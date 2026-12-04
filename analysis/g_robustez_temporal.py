"""D13: exploratory LI temporal influence; see PLAN_D13_ROBUSTEZ_TEMPORAL_20261020.md.

Reuses D5 and its original Q2, preserves earlier results, and never accesses ERA5.
Run: python codigo/g_robustez_temporal.py [--workers 2] [--replicates 200]
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import c_escalado as c

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs' / 'temporal-sensitivity'
SCENARIOS = ('full', 'omit_2024', 'omit_2025', 'omit_2026',
             'omit_flood_2024', 'operational', 'common_calendar')
METRICS = ('pooled', 'convective', 'stratiform', 'pooled_minus_convective',
           'pooled_minus_stratiform', 'q2_observed', 'q2_fixed', 'q2_difference',
           'q2_type_mean', 'q2_denominator', 'q2_share')
TABLE = None


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def clean(obj):
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, np.ndarray)):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, np.bool_):
        return bool(obj)
    return obj


def save(path, obj):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(clean(obj), indent=2, allow_nan=False), encoding='utf-8')
    tmp.replace(path)


def initialise():
    global TABLE
    TABLE = c.load()
    TABLE = c.period(TABLE, 'rayos').reset_index(drop=True)


def select(region, scenario):
    S = TABLE[TABLE.region == region]
    if scenario.startswith('omit_20'):
        S = S[S.bin_start.dt.year != int(scenario[-4:])]
    elif scenario == 'omit_flood_2024':
        S = S[~S.day.between('2024-10-28', '2024-11-01')]
    elif scenario == 'operational':
        S = S[S.bin_start >= '2025-04-01']
    elif scenario == 'common_calendar':
        md = S.bin_start.dt.strftime('%m-%d')
        S = S[md.between('07-04', '10-15')]
    return S.reset_index(drop=True)


def estimate(td, rain, typ):
    edges = c.edges_of(td)
    out = {name: c.rate(td[mask], rain[mask], edges=edges)[0]
           for name, mask in (('pooled', np.ones(len(td), bool)),
                              ('convective', typ == 'convective'),
                              ('stratiform', typ == 'stratiform'))}
    out['pooled_minus_convective'] = out['pooled'] - out['convective']
    out['pooled_minus_stratiform'] = out['pooled'] - out['stratiform']
    cs = np.isin(typ, ['convective', 'stratiform'])
    if min((typ == 'convective').sum(), (typ == 'stratiform').sum()) < 1500:
        out.update({key: np.nan for key in METRICS if key.startswith('q2_')})
        return out
    q = c.q2(td, rain, typ)
    # Q2 uses its own common bin edges on the non-ambiguous sample.
    e_cs = c.edges_of(td[cs])
    rc = c.rate(td[typ == 'convective'], rain[typ == 'convective'], edges=e_cs)[0]
    rs = c.rate(td[typ == 'stratiform'], rain[typ == 'stratiform'], edges=e_cs)[0]
    mean_type = float(np.nanmean([rc, rs]))
    out.update(q2_observed=q['rate_observed_conv_strat'],
               q2_fixed=q['rate_fixed_fraction'],
               q2_difference=q['rate_observed_conv_strat'] - q['rate_fixed_fraction'],
               q2_type_mean=mean_type,
               q2_denominator=q['rate_observed_conv_strat'] - mean_type,
               q2_share=q['share_explained'])
    return out


def summarise(point, draws, k):
    out = {}
    for metric in METRICS:
        vals = np.asarray([d[metric] for d in draws], float)
        vals = vals[np.isfinite(vals)]
        ci = np.percentile(vals, [2.5, 97.5]) if len(vals) > 20 else np.array([np.nan, np.nan])
        if not metric.startswith('q2_'):
            middle = ci.mean()
            ci = middle + (ci - middle) * k
        out[metric] = dict(estimate=point[metric], ci95=ci.tolist(), finite_replicates=len(vals))
    den = np.asarray([d['q2_denominator'] for d in draws], float)
    den = den[np.isfinite(den)]
    lo, hi = out['q2_denominator']['ci95']
    out['ratio_diagnostics'] = dict(
        denominator_ci_includes_zero=bool(lo <= 0 <= hi),
        denominator_nonpositive_fraction=float(np.mean(den <= 0)) if len(den) else None,
        note='Percentile ratio interval is descriptive and unreliable if its denominator crosses zero; never clipped to [0,1].')
    return clean(out)


def job(args):
    region, scenario, seed, replicates, k, signature = args
    start = time.monotonic()
    S = select(region, scenario)
    td, rain, typ = S.td_prev3h.to_numpy(), S.p30.to_numpy(), S.type.to_numpy()
    point = estimate(td, rain, typ)
    boot = c.DayBoot(S.day.to_numpy())
    rng = np.random.default_rng(seed)
    draws = []
    for j in range(replicates):
        ix = c._draw(boot, rng)
        draws.append(estimate(td[ix], rain[ix], typ[ix]))
        if (j + 1) % 25 == 0:
            print(region, scenario, j + 1, '/', replicates,
                  f'{time.monotonic() - start:.1f}s', flush=True)
    return dict(region=region, scenario=scenario, seed=seed, replicates=replicates,
                signature=signature, calibration_factor=k,
                first_interval=str(S.bin_start.min()), last_interval=str(S.bin_start.max()),
                wet_intervals=len(S), wet_days=S.day.nunique(),
                stations=S[['net', 'station']].drop_duplicates().shape[0],
                classes={str(key): int(value) for key, value in S.type.value_counts().items()},
                intervals_by_month={str(key): int(value) for key, value in S.groupby(S.bin_start.dt.strftime('%Y-%m')).size().items()},
                dewpoint_p01_p99=np.percentile(td, [1, 99]).tolist(),
                metrics=summarise(point, draws, k), draws=draws,
                elapsed_seconds=time.monotonic() - start)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--replicates', type=int, default=200)
    args = p.parse_args()
    if not 1 <= args.workers <= 2 or args.replicates < 200:
        raise SystemExit('D13 requires one or two workers and at least 200 replicates.')
    controls = json.loads((c.OUT / 'controles.json').read_text(encoding='utf-8'))
    if not controls['all_passed']:
        raise SystemExit('Negative-control gate has not passed.')
    source_files = [c.TAB, Path(__file__), Path(c.__file__), c.OUT / 'controles.json',
                    ROOT / 'protocol/PLAN_D13_ROBUSTEZ_TEMPORAL_20261020.md',
                    ROOT / 'outputs/primary-analysis/resultados.json']
    hashes = {str(f.resolve()): sha(f) for f in source_files}
    signature = hashlib.sha256(json.dumps(dict(hashes=hashes, replicates=args.replicates), sort_keys=True).encode()).hexdigest()
    OUT.mkdir(parents=True, exist_ok=True)
    manifest_path = OUT / 'manifest.json'
    if manifest_path.exists():
        old = json.loads(manifest_path.read_text(encoding='utf-8'))
        if old['signature'] != signature:
            raise SystemExit('Existing output has different inputs/configuration. Preserve it and choose a new directory.')
    else:
        save(manifest_path, dict(signature=signature, hashes=hashes, replicates=args.replicates,
             python=sys.version, numpy=np.__version__, pandas=pd.__version__, workers=args.workers,
             created_utc=datetime.now(timezone.utc).isoformat(), scenarios=list(SCENARIOS),
             inference='Exploratory influence analysis after observing primary results; no additional hypothesis tests.'))
    original = json.loads((ROOT / 'outputs/primary-analysis/resultados.json').read_text(encoding='utf-8'))
    jobs = []
    cells = {}
    for ri, region in enumerate(('ES51', 'ES52')):
        k = float(controls.get('D6_calibration', {}).get(region, {}).get('k', 1.0))
        for si, scenario in enumerate(SCENARIOS):
            path = OUT / f'{region}_{scenario}.json'
            if path.exists():
                cell = json.loads(path.read_text(encoding='utf-8'))
                if cell['signature'] != signature:
                    raise SystemExit(f'Input mismatch: {path}')
                cells[f'{region}|{scenario}'] = cell
            else:
                jobs.append((region, scenario, 2026102000 + ri * 100 + si, args.replicates, k, signature))
    print('D13', len(jobs), 'remaining cells;', args.workers, 'workers; PID', os.getpid(), flush=True)
    with ProcessPoolExecutor(args.workers, initializer=initialise) as ex:
        futures = [ex.submit(job, task) for task in jobs]
        for future in as_completed(futures):
            result = future.result()
            region, scenario = result['region'], result['scenario']
            if scenario == 'full':
                ref = original['primary'][f'{region}|rayos']
                for name in ('pooled', 'convective', 'stratiform'):
                    assert abs(result['metrics'][name]['estimate'] - ref[name]['rate']) < 1e-9, (region, name)
                assert abs(result['metrics']['q2_share']['estimate'] - ref['Q2']['share_explained']) < 1e-9
                result['baseline_reproduces_original_point_estimates'] = True
            save(OUT / f'{region}_{scenario}.json', result)
            cells[f'{region}|{scenario}'] = result
            print('SAVED', region, scenario, 'n=', result['wet_intervals'], flush=True)
    save(OUT / 'results.json', dict(signature=signature, cells={k: {a: b for a, b in v.items() if a != 'draws'} for k, v in sorted(cells.items())}))
    print('COMPLETE', OUT, flush=True)


if __name__ == '__main__':
    main()
