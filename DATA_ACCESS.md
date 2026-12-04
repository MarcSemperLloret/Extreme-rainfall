# Data access and input layout

## Data providers

| Source | Access |
|---|---|
| XEMA station observations | Generalitat de Catalunya open-data portal, dataset `nzvn-apee` |
| AVAMET station observations | Request precipitation, air temperature, relative humidity and station metadata directly from AVAMET at <info@avamet.org>. The study used native reporting resolution from January 2019 to 16 October 2026. Access is subject to AVAMET’s terms. The authors lack permission to redistribute the observations. |
| OPERA ODYSSEY and CIRRUS maximum-reflectivity composites | EUMETNET |
| MTG Lightning Imager Level-2 total flashes | EUMETSAT Data Store, collection `EO:EUM:DAT:0691` |
| ERA5 | Copernicus Climate Data Store |
| OISST v2.1 and GridSat-B1 | NOAA National Centers for Environmental Information |

## Input layout

The scripts expect provider files under `preprocessing/observations/data/` and processed inputs under `preprocessing/observations/results/`. The Git ignore rules cover both directories. See [the gauge interval reader](analysis/a_intervalos.py), [the ODYSSEY reader](analysis/b_radar.py), [the CIRRUS reader](preprocessing/radar_lightning/opera_cirrus.py) and [the flash reader](analysis/b_rayos.py) for network-specific input paths.

| Path relative to `preprocessing/observations/results/` | Contents |
|---|---|
| `art9_escalado/a_intervalos/` | Gauge interval and station tables |
| `art9_escalado/b_rayos/` | Flash files and counts for the scaling analysis |
| `art9_escalado/c_tabla/tabla.parquet` | Matched interval analysis table |
| `art11_rayos/a_bins/bins.parquet` | Complete gauge bins for extended radar and lightning matching |
| `art11_rayos/b_radar/radar.parquet` | CIRRUS reflectivity by interval |
| `art11_rayos/b_rayos/conteos_H8.parquet` | Flash counts with the 8-km emitter-height correction |

For the complete-coverage sensitivity, [j_auditoria_li.py](analysis/j_auditoria_li.py) audits the local LI acquisition files. [k_robustez_disponibilidad_li.py](analysis/k_robustez_disponibilidad_li.py) produces `outputs/lightning-availability/tabla_LI_con_disponibilidad.parquet`. [erc_diagnosticos.py](analysis/erc_diagnosticos.py) accepts `--availability PATH` if that table is stored elsewhere.

The [historical workflow](analysis/run_primary.sh) runs the primary analysis once its preprocessed files are available. It accepts a `PYTHON` environment variable to select an interpreter.

## Historical paths

The [protocol](protocol/protocolo_escalado_v2.json), [deviation log](protocol/DESVIACIONES_v2.md) and aggregate outputs retain their recorded content. Historical paths and hashes in those files refer to the layout and scripts used when the analyses were recorded.

| Historical path | Current directory |
|---|---|
| `manuscrito9/codigo/` | [analysis/](analysis) |
| `manuscrito11/codigo/` | [preprocessing/radar_lightning/](preprocessing/radar_lightning) |
| `manuscrito8/conveccion/` | [preprocessing/observations/](preprocessing/observations) |
| `manuscrito9/resultados/` | [outputs/](outputs) |
