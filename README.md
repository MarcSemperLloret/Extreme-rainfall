# Extreme rainfall scaling under reflectivity-threshold and lightning-based rain-type rules

Analysis code and audit materials for manuscript **ERC-106518.R1** by Marc Semper, Manuel Curado and Jose F. Vicent. This snapshot covers the historical radar analysis, its lightning replication and the exploratory comparisons of rain-type rules on common observations.

## Find the evidence

| What to inspect | File or directory |
|---|---|
| Original protocol and its SHA-256 | [Protocol](manuscrito9/protocolo_escalado_v2.json) · [Recorded checksum](manuscrito9/protocolo_escalado_v2_huella.json) |
| Analysis changes and chronology | [Deviation log](manuscrito9/DESVIACIONES_v2.md) |
| Historical tests, controls and coastal SST results | [Primary and secondary outputs](manuscrito9/resultados/escalado) |
| Comparisons between classification rules | [Matched contrasts](manuscrito9/resultados/contraste_clasificadores_D15) · [Seasonal standardisation](manuscrito9/resultados/control_estacional_D16) · [Rules inspired by prior studies](manuscrito9/resultados/clasificadores_publicados_D17) |
| Support for class percentiles, time of day, year and season | [Revision diagnostics](manuscrito9/resultados/revision_ERC-106518/diagnostics.json) |
| Sensitivity to radar distance and individual rain episodes | [Radar distance](manuscrito9/resultados/revision_ERC-106518/radar_distance.json) · [Episode omission](manuscrito9/resultados/revision_ERC-106518/mixture_episodes.json) |

The protocol retains its original bytes. Its checksum identifies that file. The analysis chronology refers to the authors’ local Git record. The release date records when this snapshot was made public.

## Rerun the analyses

The JSON outputs can be inspected directly. A full rerun requires the provider data and intermediate tables listed in the [data access and layout guide](DATA_ACCESS.md). The authors lack permission to redistribute the AVAMET station observations. Request access directly from AVAMET at info@avamet.org, subject to its terms.

The recorded environment used Python 3.13.2. Create a virtual environment and install the pinned packages from the repository root.

```sh
python -m venv .venv
# Activate .venv for your shell before installing the dependencies.
python -m pip install -r requirements.txt
```

Once the inputs are in place, run the revision analyses from `manuscrito9/`. Use the default 1,000 replicates for the diagnostics reported in the revision.

```sh
python codigo/erc_diagnosticos.py --availability resultados/disponibilidad_LI_D14_20261024/tabla_LI_con_disponibilidad.parquet
python codigo/erc_distancia_radar.py
python codigo/erc_mezcla_episodios.py
```

The scripts write into `manuscrito9/resultados/revision_ERC-106518/`. Use a separate working copy if you want to preserve the published outputs. [SHA256SUMS](SHA256SUMS) records the exact files in this snapshot. On systems with GNU Coreutils, run `sha256sum -c SHA256SUMS` from the repository root to verify them.
