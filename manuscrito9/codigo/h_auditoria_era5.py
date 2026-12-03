"""Audit the completed ERA5 surface extraction and preserve its input provenance.

Run after c_sensibilidades.py era5 and before calcular_era5. This does not
change the estimator, classifications, controls, or primary results.
"""
from pathlib import Path
from datetime import datetime, timezone
from importlib.metadata import version
import hashlib
import json
import numpy as np
import pandas as pd
import xarray as xr
import c_sensibilidades as s

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'resultados/comprobacion_era5_20261024'


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    w = pd.read_parquet(s.D2M)
    expected = pd.date_range(w.index.min(), w.index.max(), freq='h')
    missing = expected.difference(w.index)
    full = pd.date_range('2009-01-01', '2025-12-31 23:00', freq='h')
    missing_full = full.difference(w.index)
    stations = s._stations()
    expected_columns = [f'{a}|{b}' for a, b in zip(stations.net, stations.station)]
    files = [Path(f) for fs in s._month_files().values() for f in fs]
    nc = next(iter(sorted((s.E5 / 'superficie').glob('*.nc'))))
    grib = next(f for f in files if f.suffix == '.grib')
    with xr.open_dataset(nc) as a, xr.open_dataset(
        grib, engine='cfgrib', decode_timedelta=True,
        backend_kwargs={'filter_by_keys': {'shortName': '2d'}, 'indexpath': ''}
    ) as b:
        same_grid = all(np.array_equal(a[c].values, b[c].values) for c in ('latitude', 'longitude'))
    report = {
        'checked_utc': datetime.now(timezone.utc).isoformat(),
        'start_utc': str(w.index.min()), 'end_utc': str(w.index.max()),
        'months': len(w.index.to_period('M').unique()),
        'hours': len(w), 'stations': len(w.columns),
        'duplicate_timestamps': int(w.index.duplicated().sum()),
        'missing_hours_within_available_period': len(missing),
        'missing_hours_2009_2025': len(missing_full),
        'nonfinite_station_hours': int((~np.isfinite(w.values)).sum()),
        'station_columns_match_catalogue': list(w.columns) == expected_columns,
        'netcdf_grib_reference_grids_identical': same_grid,
        'reference_grid_files': [str(nc), str(grib)],
        'temporal_note': 'All months 2009-2025 are available. October 2026 ends on 11 October; later gauge intervals are excluded from both sides of the comparison.',
    }
    assert report['duplicate_timestamps'] == 0
    assert len(missing) == len(missing_full) == 0
    assert report['station_columns_match_catalogue'] and same_grid
    assert report['nonfinite_station_hours'] == 0
    (OUT / 'auditoria_cobertura.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    inputs = [s.c.TAB, s.c.OUT / 'controles.json', s.c.OUT / 'resultados.json',
              s.D2M, s.OUT / 'era5_cobertura.json',
              ROOT / 'protocolo_escalado_v2.json',
              ROOT / 'codigo/c_sensibilidades.py', ROOT / 'codigo/c_escalado.py',
              Path(__file__)]
    manifest = {
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'versions': {m: version(m) for m in ('numpy', 'pandas', 'xarray', 'cfgrib', 'eccodes', 'pyarrow')},
        'inputs': [{'path': str(p), 'bytes': p.stat().st_size, 'sha256': sha256(p)} for p in inputs],
        'source_inventory': [{'path': str(p), 'bytes': p.stat().st_size} for p in sorted(files)],
        'method': 'Unchanged D7 estimator, 200 day-bootstrap replicates per cell, original seeds 5000-5021 and D6 calibration; original quantile-regression results preserved.',
    }
    (OUT / 'manifest_antes_calculo.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    print(json.dumps(report, indent=2), flush=True)


if __name__ == '__main__':
    main()
