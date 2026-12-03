# Analysis files for peer review

This archive contains analysis source, the original protocol, the deviation
log and aggregate outputs. A full rerun requires the provider archives and
intermediate data identified below.

## Protocol and chronology

- manuscrito9/protocolo_escalado_v2.json preserves the original LF bytes.
- SHA-256: 5090675fb89201235c7ddf6a10c919aa86754e55d1ccd6d60754e539c604c4db
- Local record: 17 October 2026 at 19:11:51 +02:00, commit 235b1c3bd23138f0aef523b56ce9a540634a0c45.
- manuscrito9/DESVIACIONES_v2.md records changes and whether they preceded the real slope estimates.

## Inputs and layout

- XEMA 30-minute station measurements come from Generalitat de Catalunya open data, dataset nzvn-apee.
- The AVAMET observations are third-party data that the authors cannot redistribute. Direct requests to the Associacio Valenciana de Meteorologia at info@avamet.org. Access is subject to AVAMET's terms. For this study, request the historical precipitation, air temperature and relative humidity observations at native reporting resolution from January 2019 to 16 October 2026, along with station metadata. Mention ERC-106518 and the intended use to help AVAMET identify the request.
- OPERA ODYSSEY and CIRRUS maximum-reflectivity data are supplied by EUMETNET. The historical and recent radar readers are in manuscrito9/codigo/b_radar.py and manuscrito11/codigo, respectively.
- MTG-LI L2 total flashes come from EUMETSAT Data Store collection EO:EUM:DAT:0691.
- ERA5 is supplied through the Copernicus Climate Data Store. OISST v2.1 and GridSat-B1 are supplied by NOAA NCEI.
- The scripts resolve input paths relative to the sibling manuscrito8/conveccion tree. See the constants in a_intervalos.py, b_radar.py, b_rayos.py and c_tabla.py.
- The matched-cohort scripts read results/art9_escalado/c_tabla/tabla.parquet, the b_rayos flash-count tables and the a_intervalos station tables under that tree. They also read results/art11_rayos/b_radar/radar.parquet, a_bins/bins.parquet and b_rayos/conteos_H8.parquet under art11_rayos.
- The complete-LI-coverage sensitivity uses resultados/disponibilidad_LI_D14_20261024/tabla_LI_con_disponibilidad.parquet under manuscrito9. The j_auditoria_li.py and k_robustez_disponibilidad_li.py scripts build it from the local LI acquisition files and manifests.

## Trace the reported numbers

- resultados/escalado has the historical and LI tests, control runs and Q3.
- contraste_clasificadores_D15, control_estacional_D16 and clasificadores_publicados_D17 have the day and block contrasts and seasonal standardisation.
- mezcla_comun_D19 and revision_ERC-106518/mixture_episodes.json contain the common-sample mixture estimates and the dependence sensitivities.
- revision_ERC-106518/diagnostics.json and radar_distance.json record support, diurnal and temporal checks and the distance analysis. The OPERA catalogue fields used for geometry are in opera_catalogue_snapshot.json.
- Run the revision scripts from the manuscrito9 directory with the inputs in place. erc_diagnosticos.py takes --availability to locate the D14 table. The other entry points are erc_distancia_radar.py and erc_mezcla_episodios.py.
