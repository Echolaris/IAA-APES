#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-$( [ -x .venv/bin/python ] && echo .venv/bin/python || echo python3 )}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "== [1/3] unit tests =="
PYTHONPATH=python "$PYTHON" -m pytest -q
echo "== [2/3] experiments =="
PYTHONPATH=python "$PYTHON" -u python/experiments/run_reproduction.py --trials 10 "$@"
echo "== [3/3] figures =="
if [ -d ../L1_SVD/python ] || [ -n "${L1SVD_PYTHON:-}" ]; then
    PYTHONPATH=python "$PYTHON" python/experiments/compare_with_l1svd.py || true
fi
PYTHONPATH=python "$PYTHON" python/experiments/plot_results.py
