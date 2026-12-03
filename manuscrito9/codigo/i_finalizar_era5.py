"""Validate the completed D7 rerun and update the manuscript's result snapshots."""
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import math
import shutil
import c_sensibilidades as s

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'resultados/comprobacion_era5_20261024'
SNAPSHOTS = ROOT / 'resultados/escalado'


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main():
    original_path = OUT / 'sensibilidades_parciales_antes.json'
    if not original_path.exists():
        shutil.copy2(SNAPSHOTS / 'sensibilidades.json', original_path)
    before = json.loads(original_path.read_text(encoding='utf-8'))
    after = json.loads((s.OUT / 'sensibilidades.json').read_text(encoding='utf-8'))
    provenance = json.loads((OUT / 'manifest_antes_calculo.json').read_text(encoding='utf-8'))
    assert after['controls_passed']
    assert before['quantile_regression'] == after['quantile_regression']
    assert len(after['era5_dewpoint']) == len(before['era5_dewpoint']) == 22
    unchanged = []
    for source in provenance['inputs'][:3]:
        assert sha256(Path(source['path'])) == source['sha256'], source['path']
        unchanged.append(source['path'])
    comparison = {}
    for key, cell in after['era5_dewpoint'].items():
        assert 'error' not in cell, (key, cell)
        assert cell['era5']['n'] == cell['station_same_intervals']['n']
        for method in ('era5', 'station_same_intervals'):
            v = cell[method]
            assert v['n_bootstrap'] == v['n_bootstrap_finite'] == 200, (key, method)
            assert all(math.isfinite(x) for x in [v['rate'], *v['ci95'], *v['bootstrap_rates']])
        comparison[key] = {
            'before': before['era5_dewpoint'][key],
            'after': {k: {a: b for a, b in v.items() if a != 'bootstrap_rates'} if isinstance(v, dict) else v
                      for k, v in cell.items()},
        }
    result = {
        'checked_utc': datetime.now(timezone.utc).isoformat(),
        'cells': len(comparison), 'all_bootstrap_replicates_finite': True,
        'quantile_regression_unchanged': True,
        'primary_inputs_unchanged': unchanged,
        'comparison': comparison,
    }
    (OUT / 'comparacion_antes_despues.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    shutil.copy2(s.OUT / 'sensibilidades.json', SNAPSHOTS / 'sensibilidades.json')
    shutil.copy2(s.OUT / 'era5_cobertura.json', SNAPSHOTS / 'era5_cobertura.json')
    outputs = [s.OUT / 'sensibilidades.json', SNAPSHOTS / 'sensibilidades.json',
               SNAPSHOTS / 'era5_cobertura.json', Path(__file__)]
    (OUT / 'manifest_despues_calculo.json').write_text(json.dumps({
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'outputs': [{'path': str(p), 'sha256': sha256(p)} for p in outputs],
    }, indent=2), encoding='utf-8')
    for key, v in comparison.items():
        a = v['after']
        print(key, 'n=', a['era5']['n'], 'ERA5=', round(a['era5']['rate'], 3),
              'station=', round(a['station_same_intervals']['rate'], 3),
              'r=', round(a['corr_station_era5'], 3), flush=True)
    print('Validated: 22 cells; primary inputs and quantile regression unchanged.', flush=True)


if __name__ == '__main__':
    main()
