#!/usr/bin/env bash
# Reproduce the main computational pipeline (excludes live API-based literature search).
set -euo pipefail
: "${MAIT_DATA_ROOT:?Set MAIT_DATA_ROOT to the directory containing GSE164522/GSE280312/GSE280313/GSE280315}"
: "${MAIT_PY:?Set MAIT_PY to the Python interpreter}"
: "${RSCRIPT:?Set RSCRIPT to Rscript.exe}"

"$MAIT_PY" scripts/python/analyze.py
"$MAIT_PY" scripts/python/part_a_refine.py
"$MAIT_PY" scripts/python/part_c_spatial.py
"$MAIT_PY" scripts/python/part_d_hd_clean.py
"$MAIT_PY" scripts/python/part_d_hd_match.py
"$MAIT_PY" scripts/python/add_stats.py
"$MAIT_PY" scripts/python/prep_deconv.py
"$RSCRIPT" scripts/R/run_deconv.R
"$RSCRIPT" scripts/R/run_ucasp_impl.R
"$RSCRIPT" scripts/R/run_posctrl.R
"$MAIT_PY" scripts/python/summarize_deconv.py
echo "REPRODUCTION DONE -> $MAIT_DATA_ROOT/results"
