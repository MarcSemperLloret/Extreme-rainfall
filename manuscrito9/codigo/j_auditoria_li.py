"""D14: audit LI availability from raw product metadata, independently of flashes/rain.

Run: python codigo/j_auditoria_li.py [--workers 6]
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
import argparse
import hashlib
import io
import json
import sys
import tarfile
import time
import zipfile

import netCDF4
import numpy as np
import pandas as pd
import c_escalado as c

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'resultados/disponibilidad_LI_D14_20261024'
RAW = c.CONV / 'data/raw/valencia_2004_2025/li'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save(path, obj):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj, indent=1, allow_nan=False), encoding='utf-8')
    tmp.replace(path)


def warning(d, name):
    if name not in d.variables:
        return None
    v = np.ma.asarray(d[name][:])
    if np.ma.getmaskarray(v).any() or v.size == 0:
        return None
    return np.asarray(v).astype(int).reshape(-1).tolist()


def stamp(s):
    return datetime.strptime(s, '%Y%m%d%H%M%S').strftime('%Y-%m-%dT%H:%M:%S')


def audit_day(path):
    p = Path(path)
    receipt = json.loads(p.with_suffix('.provenance.json').read_text(encoding='utf-8'))
    digest = sha(p)
    assert digest == receipt['sha256'], f'Archive checksum mismatch: {p}'
    result = dict(date=receipt['date'], path=str(p), sha256=digest,
                  receipt_status=receipt['status'], products=[], errors=[])
    with tarfile.open(p) as tar:
        for member in tar.getmembers():
            if not member.name.endswith('.zip'):
                continue
            try:
                with zipfile.ZipFile(io.BytesIO(tar.extractfile(member).read())) as z:
                    names = z.namelist()
                    bodies = [n for n in names if n.endswith('.nc') and 'CHK-BODY' in n]
                    trailers = [n for n in names if n.endswith('.nc') and 'CHK-TRAIL' in n]
                    declared = set()
                    trailer_windows = []
                    for n in trailers:
                        with netCDF4.Dataset('mem', memory=z.read(n)) as d:
                            trailer_windows.append((stamp(d.time_coverage_start), stamp(d.time_coverage_end)))
                            if 'available_body_chunks' in d.variables:
                                declared.update(str(v) for v in np.asarray(d['available_body_chunks'][:]).reshape(-1))
                    if not bodies:
                        result['products'].append(dict(package=member.name, body=None,
                            available=False, quality=False, reason='no_body'))
                    for n in bodies:
                        with netCDF4.Dataset('mem', memory=z.read(n)) as d:
                            start, end = stamp(d.time_coverage_start), stamp(d.time_coverage_end)
                            assert start < end and d.type == 'LFL'
                            flags = {k: warning(d, k) for k in (
                                'l1b_missing_warning', 'l1b_geolocation_warning',
                                'l1b_radiometric_warning', 'auxiliary_dataset_status')}
                            verified = n in declared and (start, end) in trailer_windows
                            nominal = verified and all(v is not None and all(x == 0 for x in v) for v in flags.values())
                            result['products'].append(dict(package=member.name, body=n,
                                start=start, end=end, available=verified, quality=nominal,
                                disposition_mode=getattr(d, 'disposition_mode', ''),
                                flags=flags, reason='verified' if verified else 'unverified_trailer'))
            except Exception as e:
                result['errors'].append(dict(package=member.name, error=f'{type(e).__name__}: {e}'))
    return result


def union(rows):
    if not rows:
        return []
    pairs = sorted((row['start'], row['end']) for row in rows)
    out = [list(pairs[0])]
    for start, end in pairs[1:]:
        if start <= out[-1][1]:
            out[-1][1] = max(out[-1][1], end)
        else:
            out.append([start, end])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    daily = OUT / 'productos_diarios'
    daily.mkdir(exist_ok=True)
    files = sorted(RAW.glob('20*/li_*.tar'))
    assert len(files) == 834
    signature = sha(Path(__file__))
    start = time.monotonic()
    all_days = []
    pending = []
    for p in files:
        target = daily / (p.stem + '.json')
        if target.exists():
            record = json.loads(target.read_text(encoding='utf-8'))
            assert record['script_sha256'] == signature, 'Audit code changed; preserve previous output'
            all_days.append(record)
        else:
            pending.append(p)
    print('D14 audit:', len(pending), 'days remaining;', args.workers, 'workers', flush=True)
    with ProcessPoolExecutor(args.workers) as ex:
        futures = {ex.submit(audit_day, p): p for p in pending}
        for future in as_completed(futures):
            record = future.result()
            record['script_sha256'] = signature
            save(daily / ('li_' + record['date'].replace('-', '') + '.json'), record)
            all_days.append(record)
            if len(all_days) % 25 == 0:
                print(len(all_days), '/', len(files), f'{time.monotonic()-start:.1f}s', flush=True)
    records = [row for day in all_days for row in day['products']]
    errors = [dict(date=day['date'], **row) for day in all_days for row in day['errors']]
    df = pd.DataFrame(records)
    df.to_parquet(OUT / 'productos.parquet', index=False)
    spans = {mode: union([r for r in records if r[mode]]) for mode in ('available', 'quality')}
    save(OUT / 'cobertura_union.json', spans)
    counts = {mode: int(df[mode].sum()) for mode in ('available', 'quality')}
    report = dict(created_utc=datetime.now(timezone.utc).isoformat(), days=len(all_days),
                  product_body_records=len(records), counts=counts, errors=errors,
                  reasons=df.reason.value_counts().to_dict(),
                  disposition_modes=df.disposition_mode.value_counts().to_dict(),
                  union_spans={key: len(value) for key, value in spans.items()},
                  script_sha256=signature, plan_sha256=sha(ROOT / 'PLAN_D14_DISPONIBILIDAD_LI_20261024.md'),
                  elapsed_seconds=time.monotonic()-start,
                  scope='Archive coverage and metadata quality only; not detection efficiency or instrument homogeneity.')
    save(OUT / 'auditoria.json', report)
    print(json.dumps(report, indent=1), flush=True)


if __name__ == '__main__':
    main()
