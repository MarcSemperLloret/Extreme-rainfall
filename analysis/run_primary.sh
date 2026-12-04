#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
log_dir="$script_dir/../generated/logs"
python_bin="${PYTHON:-python}"
mkdir -p "$log_dir"

"$python_bin" "$script_dir/c_tabla.py" > "$log_dir/interval-table.log" 2>&1
"$python_bin" "$script_dir/c_escalado.py" controles > "$log_dir/negative-controls.log" 2>&1
"$python_bin" "$script_dir/c_calibracion.py" > "$log_dir/calibration.log" 2>&1
"$python_bin" "$script_dir/c_escalado.py" resultados > "$log_dir/primary-results.log" 2>&1
"$python_bin" "$script_dir/c_q3_sst.py" > "$log_dir/coastal-sst.log" 2>&1
"$python_bin" "$script_dir/c_sensibilidades.py" calcular > "$log_dir/dewpoint-sensitivity.log" 2>&1
"$python_bin" "$script_dir/d_figuras.py" > "$log_dir/figures.log" 2>&1
