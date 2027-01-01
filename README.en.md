# IAA-APES for Sparse DOA Estimation

A formula-level reproduction of Yardibi, Li, Stoica, Xue, and Baggeroer, *Source Localization and Sensing: A Nonparametric Iterative Adaptive Approach Based on Weighted Least Squares* (IEEE Transactions on Aerospace and Electronic Systems, vol. 46, no. 1, pp. 425–443, 2010, DOI [10.1109/TAES.2010.5417172](https://doi.org/10.1109/TAES.2010.5417172)). IAA-APES is a **nonparametric, hyperparameter-free** weighted least squares iterative method that resolves uncorrelated and coherent sources from as few as 1–3 snapshots, with BIC for model-order selection and RELAX for off-grid refinement. The implementation depends only on NumPy and SciPy.

Chinese version: [README.md](README.md) | Sister project: [L1-SVD](https://github.com/Echolaris/L1_SVD)

## Quick start

```bash
pip install numpy scipy
pip install -e .
```

```python
import numpy as np
from iaa_apes import generate_data, uniform_grid, iaa_apes, iaa_apes_bic, find_peaks

# Paper Fig. 3 setting: 12-sensor ULA, 3 snapshots, three uncorrelated sources
Y, *_ = generate_data([60.0, 82.0, 90.0], [5.0, 10.0, 10.0],
                      num_sensors=12, num_snapshots=3, noise_power_db=0.0,
                      rng=np.random.default_rng(0))
grid = uniform_grid()
P, info = iaa_apes(Y, grid, max_iter=15, return_waveforms=True)
peaks = [a for a, _ in find_peaks(P, grid, num_peaks=3, min_separation_deg=3.0)]
angles, _, _ = iaa_apes_bic(Y, grid, P_init=P, S_init=info["S_hat"])
print([round(a, 1) for a in sorted(peaks)])   # [60.0, 82.0, 90.0]
print(angles)                                  # BIC-selected DOAs
```

See [`python/examples/quickstart.py`](python/examples/quickstart.py) for a runnable example. Use `relax_refine(Y, angles, S_init=...)` for off-grid refinement.

## Equations and code

| Content | Location |
|---|---|
| Data model and steering vector (Eqs. 1–2) | `iaa_apes.array.generate_data`, `steering_vector` |
| Source powers and interference covariance (Eqs. 3–4) | `iaa_apes.algorithm.iaa_apes` |
| WLS waveform estimate (Eqs. 5–7) and Table II loop | `iaa_apes.algorithm.iaa_apes` |
| BIC order selection (Eq. 8, Table III) | `iaa_apes.algorithm.iaa_apes_bic`, `bic_score` |
| RELAX off-grid refinement (Table IV) | `iaa_apes.algorithm.relax_refine` |

## Notes and caveats

- Angles are measured from the array axis with $a_m(\theta)=e^{-j\pi m\cos\theta}$ (Eq. 2 of the paper, half-wavelength spacing), consistent with `Echolaris/L1_SVD`. For broadside-referenced data, pass `phase_law="sin"`.
- `iaa_apes` defaults to `max_iter=15` (the empirical value in the paper) with `tol=0` meaning a full 15 iterations, plus $10^{-12}\mathbf I$ diagonal loading to keep $\mathbf R$ invertible.
- The candidate peak set and minimum peak separation in `iaa_apes_bic` are implementation choices; the first term of the BIC in Eq. (8) decides which peak to add, while $3\eta\ln(2MN)$ decides how many peaks to keep.
- `relax_refine` performs a continuous scalar search within ±2° of each peak by default; pass `search_grid` for a fine discrete grid. RELAX depends on the source count from BIC.
- Power, noise and SNR in `generate_data` follow Section IV-A of the paper: $P_k=10^{p_k/10}$, $\sigma^2=10^{\sigma^2_{\mathrm{dB}}/10}$, $\mathrm{SNR}_k=p_k-\sigma^2_{\mathrm{dB}}$.

## Tests and experiments

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest          # 15 unit tests
bash reproduce.sh                                # tests + experiments + figures
OPENBLAS_NUM_THREADS=1 python python/examples/quickstart.py
```

`results/` contains CSV evidence for paper Figs. 3, 4, and 5 (few-snapshot spectra, BIC order selection, off-grid MSE vs CRB), plus a strict same-data comparison (`python/experiments/compare_with_l1svd.py`) running IAA-APES and L1-SVD on the exact same Y. Key same-data finding: at 5° separation with 200 snapshots neither method resolves both sources precisely; at 10° correlated sources (ρ=0.99) IAA-APES+RELAX reaches 0.034° max error versus 0.44° for grid-refined L1-SVD. Equation-level checks and results are in [`docs/algorithm_notes.md`](docs/algorithm_notes.md), the public-code gap survey is in [`docs/code_gap_survey.md`](docs/code_gap_survey.md), and environment details are in [`REPRODUCE.md`](REPRODUCE.md).

## Layout

```text
python/
  iaa_apes/       library (array.py, algorithm.py)
  examples/       quickstart.py
  tests/          unit tests
  experiments/    experiments, plotting, and compare_with_l1svd.py same-data comparison
docs/
  algorithm_notes.md   verified equations, parameters and results
  code_gap_survey.md   public-code gap survey
  sparse_imaging_methods.md  survey of sparse DOA / sparse imaging methods
  paper_checklist.md   original paper checklist (verified)
results/          experiment CSV files
REPRODUCE.md      environment and reproduction commands
reproduce.sh      one-command reproduction
pyproject.toml    package configuration
```

## Citation

T. Yardibi, J. Li, P. Stoica, M. Xue, and A. B. Baggeroer, "Source localization and sensing: A nonparametric iterative adaptive approach based on weighted least squares," *IEEE Transactions on Aerospace and Electronic Systems*, vol. 46, no. 1, pp. 425–443, 2010. DOI: 10.1109/TAES.2010.5417172
