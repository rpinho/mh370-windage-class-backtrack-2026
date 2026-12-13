# MH370 Per-Item Windage-Class Backtrack Agreement Test (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25165563.svg)](https://doi.org/10.5281/zenodo.25165563)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

> **AI-Assistance & Peer-Review Disclosure:** Directed by Ricardo Pinho (`ORCID: 0009-0006-2744-2599`); analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`7/7` pytest passing with raw data; `5 passed / 2 skipped` without raw data). **Not externally peer-reviewed.**

## Overview

This repository provides a strictly pre-registered (`FREEZE.md`), blinded, reproducible test of whether independent drift inversions of the **12 official confirmed / almost-certain MH370 debris items** (2015–2016 Western Indian Ocean recoveries), partitioned strictly *a priori* into **3 physical windage classes** (`C1_AIRFOIL` $n=2$, `C2_FLAT_PANEL` $n=6$, `C3_CURVED_INTERIOR` $n=4$), agree on a single 7th-arc start latitude $\phi_0 \in [-40^\circ, -20^\circ]$ ($H_0$) versus exhibiting inter-class latitude divergence ($H_1$) indicative of unmodeled windage or Stokes-drift physics.

Three independent components were frozen and calibrated across **4,500 blind pre-unblinding null and injection trials** (`results/null_calibration.json`) with strict Western Indian Ocean (WIO) conditional normalization before the real MH370 catalog was accessed:

1. **Model A (Empirical NOAA GDP Drogued/Undrogued Markov Operator):** Purely empirical 30-day transition matrices constructed from `61,416` drogued and `122,112` undrogued real NOAA Global Drifter Program (GDP) trajectory pairs (`2005–2024`), conditioned on WIO arrival (`lon <= 66°E`, `lat in [-38°, 0°]`, `t >= 300d`).
2. **Model B (Physical SODA/GDP + ASCAT Stokes & CSIRO Leeway Forward Ensemble):** RK2 Lagrangian ensemble (`dt = 2.0d`, `T = 930d`, `n_per_lat = 1000`, `seed = 42`) combining SODA 2014–2015 + GDP 2016 surface currents, ASCAT 2014–2016 10 m winds, Ornstein–Uhlenbeck eddy fluctuations (`gdp_variance.nc`), and CSIRO leeway/Stokes parameterizations, plus a pure-GDP-climatology sensitivity run and a backward-time cross-check.
3. **Model C (Hierarchical Bayesian Consensus & Heterogeneity Metrics):** Exact marginal likelihoods comparing shared-origin $H_0$ vs hierarchical dispersion $H_1^{\text{hier}}$ ($\tau \ge 1.5^\circ$) and independent-origin $H_1^{\text{ind}}$, alongside Cochran's $Q$, inter-class spread $S_\phi$, and Bhattacharyya overlap.

---

## Key Verified Findings (R1 `VERDICT: ACCEPT`, Commit `a925e9f9`)

### Overall Verdict: **MULTI-CLASS AGREEMENT ($H_0$ NOT REJECTED) + NONZERO WINDAGE/STOKES CONFIRMED**

| Model | `C1_AIRFOIL` ($n=2$) | `C2_FLAT_PANEL` ($n=6$) | `C3_CURVED_INTERIOR` ($n=4$) | Combined Consensus $\hat{\phi}_0$ | Cochran's $Q$ ($p_{\chi^2}$) | $\ln\text{BF}_{01}^{\text{hier}}$ | Spread $S_\phi$ | Overlap BC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Model A** (Empirical NOAA GDP Markov) | `-31.26° ± 5.62°` | `-26.80° ± 4.55°` | `-30.84° ± 5.08°` | **`-29.15° ± 3.99°`** (MAP `-30.0°`) | `0.517` (`p=0.772`) | `-0.035` | `4.47°` | `0.936` |
| **Model B** (Physical Stokes + CSIRO Leeway) | `-30.55° ± 5.17°` | `-31.23° ± 5.06°` | `-34.46° ± 5.03°` | **`-32.41° ± 4.65°`** (90% CI `[-40°, -27°]`) | `0.340` (`p=0.844`) | `-0.001` | `3.91°` | `0.893` |
| **Model B Sensitivity** (Pure GDP Climatology) | `-30.93° ± 6.09°` | `-29.53° ± 5.72°` | `-33.77° ± 3.89°` | **`-33.75° ± 3.46°`** (MAP **`-35.0°`**) | `0.424` (`p=0.809`) | `+0.020` | `4.24°` | `0.882` |
| **Model B-Backward** (*Rejected* — irreversible SEC bias) | `-25.49° ± 5.71°` | `-20.93° ± 1.26°` | `-23.64° ± 4.08°` | `-20.54° ± 0.84°` (boundary pile-up) | `0.952` (`p=0.621`) | `+1.266` | `4.56°` | `0.874` |

- **Inter-Class Agreement ($H_0$ Not Rejected):** All three windage classes agree on a single 7th-arc start latitude under both independent forward models (`Q = 0.340`, `p = 0.844` on Model B vs empirical `Q_0.95 = 2.504`; `Q = 0.517`, `p = 0.772` on Model A vs `Q_0.95 = 3.529`; Bhattacharyya overlap `0.89–0.94`).
- **Stokes/Windage Strongly Favored Over Zero Windage:** Adding Stokes/windage (`V1_UNIFORM_STOKES_NO_LEEWAY`, `-35.28°`) improves total Bayesian evidence over zero-windage ocean currents (`V0_NO_WINDAGE`, `-31.52°`) by **`Δln Z_0 = +5.50`** (**`~245:1`** Bayes factor).
- **Inverted Windage Fails Inter-Class Agreement:** Assigning inverted windage on empirical GDP drifters (`A_inverted`: drogued airfoils, undrogued flat panels) breaks inter-class agreement past the calibrated $\alpha=0.05$ threshold (**`Q = 4.670 > 3.529`**, spread `11.04°`, `ln_BF01_hier = -0.927 < -0.542`).
- **Naive Time-Reversed Tracking Fails (`+12°` Northward Bias):** Naive backward advection + positive eddy diffusion piles up on the `-20°` northern boundary (`-20.54° ± 0.84°`) because reversing the convergent South Equatorial Current does not invert forward-time gyre entrainment.
- **Blind Selection-Bias Fix:** During the 4,500-trial blind calibration, unconditional WIO likelihoods suffered a `+7.78°` to `+8.94°` northward bias (`14.3%` 90% CI coverage); strict WIO conditional normalization eliminated this bias (`91.7%` coverage Model A, `88.6%` Model B).
- **Honest Limits (see `GRIEF.md` & `REFEREE_R1.md`):** With `n = 12` (`C1_AIRFOIL` `n = 2`) and monthly ASCAT winds, single-trial power at $\alpha=0.05$ is `20.3%–36.7%` (hierarchical $\tau$ 90% upper bound `9.11°`), `ln_BF01_hier ≈ 0` is uninformative (`H_0` not rejected, not positive Bayesian proof of zero bias), and western-rim recoveries alone cannot resolve the sign of `C1_AIRFOIL`'s leeway angle (`+20°` vs `-20°`). Leave-One-Item-Out jackknife across all 12 items stays in `[-34.13°, -31.03°]` (`Q in [0.066, 0.443]`).

---

## Repository Structure

- `FREEZE.md` — Pre-registration frozen strictly prior to unblinding (`5b4a68ed`, verified unaltered).
- `ASSUMPTIONS.md` — Explicit physical, statistical, and observational assumptions.
- `GRIEF.md` — Adversarial self-critique covering finite-sample power, unresolved leeway sign, backward-time irreversibility bias, WIO conditional normalization, and monthly-mean field limits.
- `REFEREE_R1.md` — Independent blind `CLEAN_ROOM` referee audit (`VERDICT: ACCEPT`, bit-for-bit fresh-clone reproducibility verified).
- `STATUS.md` — Summary of blind null calibration, unblinded results, and verification.
- `LAUNCH_FACTS.md` — Canonical verified numbers, SHA-256 checksums, and social embargo notice.
- `data_checksums.json` — Exact byte sizes, array shapes, and SHA-256 provenance checksums for all 5 public oceanographic NetCDF/NPZ datasets (`gdp_monthlymeans.nc`, `gdp_variance.nc`, `ascat_wind_2014_2016.nc`, `soda_surface_2014_2015.nc`, `gdp_tracks_io_2005_2024.npz`). Raw data files (> 5 MB) are omitted from git.
- `src/` — Debris catalog & 7th-arc geometry (`catalog.py`), oceanographic field loader (`fields.py`), Model A (`model_a_gdp.py`), Model B (`model_b_physics.py`), Model C (`model_c_hierarchy.py`), 4,500-trial blind null calibration (`nulls.py`), and unblinding runner (`unblind.py`).
- `tests/test_pipeline.py` — 7 permanent pytest regression tests (5 run without raw data; 2 raw-data tests automatically skip when `data/` is absent and pass when `MH370_DATA_DIR` points to the verified NetCDF/NPZ files).
- `results/` — Committed JSON outputs (`null_calibration.json`, `unblinded_results.json`).

---

## Quick Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# 1. Run permanent unit & regression suite (5 passed, 2 skipped without raw data; 7/7 pass with data/)
pytest -v

# 2. (Optional, with verified public NetCDF/NPZ inputs in data/) Reproduce unblinded results bit-for-bit
python -m src.unblind --data-dir data --checksums data_checksums.json --freeze FREEZE.md --out results/unblinded_rerun.json --n-per-lat 1000 --seed 42
```

## Citation

If you use this code, data provenance, or analysis, please cite:

> Pinho, R. (2026). *Pre-Registered Per-Item Windage-Class Agreement Test for MH370 7th-Arc Drift Inversion (NOAA GDP Markov, Stokes + CSIRO Leeway Ensemble, and Hierarchical Bayes)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25165563 (Concept DOI: `10.5281/zenodo.25165562`)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

## License

Released under **Creative Commons Attribution 4.0 International (CC BY 4.0)** — see [`LICENSE`](LICENSE).
