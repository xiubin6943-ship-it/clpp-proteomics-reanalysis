#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p audit final

python3 - <<'PY'
import matplotlib, pandas, numpy
PY

python3 scripts/verify_reference_tables.py
python3 scripts/prepare_fig4b_ecdf.py
python3 scripts/make_figure1_redraw.py
python3 scripts/make_figure2_redraw.py
python3 scripts/make_figure3_final.py
python3 scripts/make_figure4_redraw.py
python3 scripts/make_figure_s1.py
python3 scripts/make_figure_s2.py
python3 scripts/make_toc_redraw.py

echo "Figures written to figures/final/."
