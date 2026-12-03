#!/bin/bash
cd "$(dirname "$0")/codigo"; P=/c/Python313/python.exe
$P c_tabla.py > ../D8_tabla.log 2>&1 && \
$P c_escalado.py controles > ../D8_controles.log 2>&1 && \
$P c_calibracion.py > ../D8_calibracion.log 2>&1 && \
$P c_escalado.py resultados > ../D8_resultados.log 2>&1 && \
$P c_q3_sst.py > ../D8_q3.log 2>&1 && \
$P c_sensibilidades.py calcular > ../D8_sens.log 2>&1 && \
$P d_figuras.py > ../D8_figuras.log 2>&1
echo "exit $?" > ../D8_fin.log
