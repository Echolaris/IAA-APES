#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-$( [ -x .venv/bin/python ] && echo .venv/bin/python || echo python3 )}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/python${PYTHONPATH:+:$PYTHONPATH}"
echo "== [1/3] unit tests =="
"$PYTHON" -m pytest -q "$PWD/python/tests"
echo "== [2/3] experiments =="
"$PYTHON" -u python/experiments/run_reproduction.py --only fig3_fig4 --trials 10
"$PYTHON" -u python/experiments/run_reproduction.py --only fig5 --trials 100
echo "== [3/3] figures and L1-SVD comparison =="
if [ -d ../L1_SVD/python ] || [ -n "${L1SVD_PYTHON:-}" ]; then
    "$PYTHON" python/experiments/compare_with_l1svd.py
fi
"$PYTHON" python/experiments/plot_results.py
