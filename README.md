# Extreme rainfall scaling under reflectivity-threshold and lightning-based rain-type rules

Analysis code and audit materials for manuscript **ERC-106518.R1** by Marc Semper, Manuel Curado and Jose F. Vicent. This snapshot covers the historical radar analysis, its lightning replication and the exploratory comparisons of rain-type rules on common observations.

## Repository contents

| Directory | Contents |
|---|---|
| [analysis/](analysis) | Historical tests, lightning replication, rain-type rule comparisons, and figure and table scripts |
| [preprocessing/](preprocessing) | [Observation readers and configurations](preprocessing/observations) and [radar and lightning matching](preprocessing/radar_lightning) |
| [protocol/](protocol) | [Original protocol](protocol/protocolo_escalado_v2.json), [recorded checksum](protocol/protocolo_escalado_v2_huella.json), [deviation log](protocol/DESVIACIONES_v2.md) and analysis plans |
| [outputs/](outputs) | Aggregate estimates and bootstrap outputs from the revision |

For the main results, start with the [historical tests and replication](outputs/primary-analysis), the [matched classifier comparison](outputs/classifier-comparison) and the [seasonal standardisation](outputs/seasonal-standardisation). The [revision diagnostics](outputs/revision-diagnostics) cover support for class percentiles, time of day, year, season, distance to radar and sensitivity to individual rain episodes.

The original protocol retains its recorded SHA-256. The deviation log gives the chronology from the authors’ local Git record. The [path guide](DATA_ACCESS.md#historical-paths) maps the historical names to the current layout.

## Using the package

The JSON outputs can be inspected directly. A full rerun requires the provider data and intermediate tables listed in the [data access and layout guide](DATA_ACCESS.md). The authors lack permission to redistribute the AVAMET station observations. Request access directly from AVAMET at info@avamet.org, subject to its terms.

The recorded environment used Python 3.13.2. Create a virtual environment and install the pinned packages from the repository root.

```sh
python -m venv .venv
# Activate .venv for your shell before installing the dependencies.
python -m pip install -r requirements.txt
```

The supplementary tables, summary figure and classifier comparison figure can be regenerated directly from the published outputs.

```sh
python analysis/erc_tablas.py
python analysis/d_figuras.py resumen clasificadores
```

Once the inputs and intermediate tables are in place, run the revision diagnostics from the repository root. The default 1,000 bootstrap replicates reproduce the settings reported in the revision.

```sh
python analysis/erc_diagnosticos.py
python analysis/erc_distancia_radar.py
python analysis/erc_mezcla_episodios.py
```

Figures and tables are written under `generated/`. A full rerun also writes results to `outputs/`, so use a separate working copy to preserve the supplied snapshot. On systems with GNU Coreutils, run `sha256sum -c SHA256SUMS` from the repository root to verify the [file manifest](SHA256SUMS).
