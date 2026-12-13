# Blind CLEAN_ROOM Referee Audit Report (`REFEREE_R1.md`)

**Target Repository:** `mh370-windage-class-backtrack-2026` (internal lane `mh370_windage_class_backtrack`)  
**Audited Commit (`HEAD`):** `a925e9f91bcf5c03e89798b529411d394574b1ff` (Lead #42)  
**Pre-Registration Freeze Commit:** `5b4a68ed8e539ec128967e12f466cd8e1a681432`  
**Audit Standard:** Blind, adversarial `CLEAN_ROOM` referee protocol  
**Date (UTC):** 2026-12-13  

---

## Executive Verdict

**`VERDICT: ACCEPT`**

All core scientific, statistical, physical, pre-registration, and reproducibility requirements pass strict adversarial scrutiny. Zero lines of pipeline code, tests, assumptions, or null-calibration files were altered after the blind pre-registration freeze (`5b4a68ed`). An independent fresh `git clone` in an isolated compute environment passed `7/7` pytest regression tests and reproduced `results/unblinded_results.json` **bit-for-bit across all keys** (excluding `runtime_sec`). The authors' `GRIEF.md` is unusually candid about finite-sample power limits, the unresolved leeway sign (`n = 2`), and the rejected `+12°` backward-time estimator. Four non-blocking methodological observations are recorded below for the permanent scientific record.

---

## 1. Git Pre-Registration Ordering & Blinding Integrity — **PASS**

- **Commit Chronology (`git log --format="%H %ai %s" --reverse`):**
  1. `5b4a68ed` (`2026-12-13 14:27:23 -0500` / `19:27:23Z`): Froze `FREEZE.md`, `ASSUMPTIONS.md`, `data_checksums.json`, `results/null_calibration.json` (4,500 blind trials), `src/*.py`, and `tests/test_pipeline.py`.
  2. `3a40ce07` (`2026-12-13 14:40:47 -0500`, `+13m 24s` post-freeze, consistent with `runtime_sec = 723.73s`): Added only `results/unblinded_results.json` and `GRIEF.md`.
  3. `a925e9f9` (`2026-12-13 14:43:44 -0500`): Added only `STATUS.md`.
- **Post-Freeze Immutability (`git diff --stat 5b4a68ed..a925e9f9`):** Only `GRIEF.md`, `STATUS.md`, and `results/unblinded_results.json` changed post-freeze; **zero** edits to `src/`, `tests/`, `FREEZE.md`, `ASSUMPTIONS.md`, `data_checksums.json`, or `results/null_calibration.json`.
- **Blinding Enforcement:**
  - `src/nulls.py:14` never imports `get_official_mh370_catalog`; only class counts `(2, 6, 4)` (`src/nulls.py:21-25`) are used for blind synthetic calibration.
  - `src/unblind.py:55-60` enforces `require_freeze_file("FREEZE.md")` before execution, verified by `tests/test_pipeline.py:137-141`.
  - Every calibration threshold in `FREEZE.md:30-38` matches `results/null_calibration.json:39-110` to reported precision.

---

## 2. Independent Fresh-Clone Verification & Pytest — **PASS**

Executed cleanly in an isolated `git clone` (`CPython 3.13.17`, `numpy 2.5.5`, `scipy 1.18.1`, `pytest 9.2.0`):

- **Regression Suite (`.venv/bin/python -m pytest -v`):** **`7 passed in 50.76s`** (`test_arc7_geometry_matches_atsb`, `test_rotate_wind_left_cardinals`, `test_catalog_class_integrity`, `test_model_c_bayes_factor_identities`, `test_netcdf_axis_orientation_and_checksums`, `test_model_a_row_stochastic`, `test_unblind_requires_freeze_guard`).
- **Frozen Unblinding Command (`FREEZE.md:47`):**
  ```bash
  .venv/bin/python -m src.unblind --data-dir data --checksums data_checksums.json --freeze FREEZE.md --out results/unblinded_rerun.json --n-per-lat 1000 --seed 42
  ```
  Completed in `584.39s`. Exact JSON comparison against committed `results/unblinded_results.json` (excluding `runtime_sec`): **`EXACT_BIT_FOR_BIT_MATCH: ALL KEYS IDENTICAL`**.
- **Independent Physical Sign-Convention Verification (M4):** Verified directly on `data/ascat_wind_2014_2016.nc` that `x_wind`/`y_wind` follow the oceanographic "toward" convention (`(-15°S, 75°E)` trade winds: `wu = -8.56 m/s`, `wv = +4.46 m/s`; `(-45°S, 75°E)` roaring forties: `wu = +11.86 m/s`, `wv = -2.87 m/s`), consistent with `rotate_wind_left` (`src/model_b_physics.py:23-30`) applying `+20°` CCW (left of wind in the Southern Hemisphere).

---

## 3. Critical Scientific & Statistical Audit

### (a) 12-Item A Priori Windage Classification (`src/catalog.py:57-268`) — **PASS**
- All 12 items (`C1_AIRFOIL`: `n=2`, `C2_FLAT_PANEL`: `n=6`, `C3_CURVED_INTERIOR`: `n=4`) are documented official 2015–2016 confirmed / almost-certain MH370 finds, partitioned a priori by geometry/thickness/buoyancy prior to unblinding.
- Leave-One-Item-Out jackknife (`results/unblinded_results.json:910-1007`) confirms no single item drives the consensus (`combined_mean_lat` stays in `[-34.13°, -31.03°]`, `Q` in `[0.066, 0.443]`).
- *Minor note:* `C3_CURVED_INTERIOR` groups a flat thick cabin bulkhead (`ROD_CABIN_BULKHEAD`, `src/catalog.py:222-230`) with curved engine cowlings on the basis of moderate freeboard/bluff drag, and `C1_AIRFOIL` has `n=2`; both limitations are transparently reflected in the wide per-class posteriors (`±5.0°–5.6°`) and LOO check.

### (b) WIO Conditional Normalization (`src/model_a_gdp.py:269-270`, `src/model_b_physics.py:249-250`) — **PASS**
- Conditioning on Western Indian Ocean recovery (`lon <= 66°E`, `lat in [-38°, 0°]`, `step >= 10` i.e. `t >= 300d`) mathematically removes the `P(E_WIO | phi_0)^12` selection bias when total debris count `N_total` is unknown.
- Our independent M4 diagnostic directly confirmed a `3.4×` WIO arrival-rate gradient across the 7th arc for `C2_FLAT_PANEL` (`1,296` WIO particle-snapshots at `-40°` vs `4,374` at `-20°`), validating why the unconditional likelihood suffered a `+7.78°` to `+8.94°` northward bias (`GRIEF.md:25`) and why conditional normalization restored calibrated 90% CI coverage (`91.7%` Model A, `88.6%` Model B) and small bias (`-0.15°` Model A, `-1.56°` Model B; `results/null_calibration.json:42-44, 78-80`).

### (c) Model A, Model B, and Physics Constraint Scans — **PASS (verified exact)**
- **Model A (`results/unblinded_results.json:136-364`):** Pre-registered consensus **`-29.15° ± 3.99°`** (MAP `-30.0°`), **`Q = 0.517`** (`p = 0.772` vs empirical `Q_0.95 = 3.529`), `ln_BF01_hier = -0.0347`. Inverted windage (`A_inverted`) breaks inter-class agreement beyond both calibrated $\alpha = 0.05$ thresholds (**`Q = 4.670 > 3.529`**, `spread = 11.04°`, **`ln_BF01_hier = -0.927 < -0.542`**).
- **Model B (`results/unblinded_results.json:365-748`):** Pre-registered consensus **`-32.41° ± 4.65°`** (90% CI `[-40.0°, -27.0°]`), **`Q = 0.340`** (`p = 0.844` vs empirical `Q_0.95 = 2.504`), `ln_BF01_hier = -0.0006`. Uniform Stokes/windage (`V1_UNIFORM_STOKES_NO_LEEWAY`, `ln_Z0 = -127.376`) beats zero windage (`V0_NO_WINDAGE`, `ln_Z0 = -132.880`) by **`Δln_Z0 = +5.504`** (Bayes factor $\approx 245:1$).
- **Independent M4 Monte Carlo Seed-Stability Probe (`n_per_lat = 1000`):**
  - `seed = 42` (frozen): `mean = -32.41° ± 4.65°`, `MAP = -40.0°`, `Q = 0.340`, `ln_BF01_hier = -0.001`, `spread = 3.91°`
  - `seed = 123`: `mean = -34.19° ± 3.53°`, `MAP = -33.0°`, `Q = 0.328`, `ln_BF01_hier = -0.066`, `spread = 3.60°`
  - `seed = 999`: `mean = -33.71° ± 4.60°`, `MAP = -29.0°`, `Q = 0.117`, `ln_BF01_hier = -0.004`, `spread = 2.31°`
  - Posterior mean latitude (`[-34.19°, -32.41°]`) and `Q` (`[0.117, 0.340]`) are stable across independent random seeds.

### (d) Honest `GRIEF.md` Self-Critique — **PASS**
- `GRIEF.md:8-32` candidly discloses: (1) low single-trial power (`20.3%–36.7%`) and wide hierarchical dispersion bound ($\tau_{90} = 9.11^\circ$ Model B, `9.40°` Model A), (2) inability to resolve the sign of `C1_AIRFOIL` leeway (`+20°` vs `-20°`) with `n = 2` (`V3_REVERSED_LEEWAY_C1` achieves `Δln_Z0 = +2.18` over `V2`), (3) the `+12°` northward boundary pile-up of naive backward-time tracking (`-20.54° ± 0.84°`, properly rejected per Rule #1), and (4) monthly-mean wind/current and missing Western Australia non-detection caveats.

---

## 4. Non-Blocking Referee Observations (For Permanent Record)

1. **Frozen Decision-Rule Neutral Zone (`FREEZE.md:41-42` vs `results/unblinded_results.json:171, 400`):** Under `FREEZE.md:42`, positive "Support $H_0$" requires `ln_BF01_hier > 0` on both models, whereas the observed values are `-0.0347` (Model A) and `-0.0006` (Model B) — strictly uninformative (`BF ≈ 0.97–1.00`). `STATUS.md:21` accurately frames the outcome as **"$H_0$ Not Rejected"** rather than positive Bayesian proof of $H_0$; any downstream write-up should maintain this exact distinction.
2. **Uniform Windage Beats 3-Class Differentiated Parameters on Total Marginal Evidence (`ln_Z0`):** In `results/unblinded_results.json:668-707` and `307-344`, `V1_UNIFORM_STOKES_NO_LEEWAY` (`ln_Z0 = -127.38`) outperforms `V2_PREREGISTERED_CSIRO` (`-131.03`) by `Δln_Z0 = +3.65` (~38:1), and `A_all_undrogued` (`-105.03`) outperforms `A_preregistered` (`-105.94`) by `Δln_Z0 = +0.91`. Although `V2` tightens inter-class heterogeneity (`Q = 0.340` vs `0.713`; `spread = 3.91°` vs `5.89°`; `BC = 0.893` vs `0.815`), western-rim evidence primarily constrains **nonzero windage/Stokes magnitude** and rules out **inverted windage**, rather than uniquely selecting the 3-class parameter split.
3. **Finite-Particle MAP Instability in Model B (`results/unblinded_results.json:368, 373-395`):** At `n_per_lat = 1000`, multiplying 12 localized coastal likelihoods produces 1°-scale Monte Carlo jaggedness (e.g., a 20× local dip at `-30°` in `unblinded_results.json:384` and seed-sensitive MAPs of `-40° / -33° / -29°` in our M4 probe). Because the posterior mean (`-32.4°` to `-34.2°`) and `Q` (`0.12–0.34`) are stable, summaries should continue to emphasize posterior means and 90% CIs over single-point MAPs.
4. **Minor Implementation & Packaging Nits:**
   - Running bare `pytest -v` fails with `ModuleNotFoundError: No module named 'src'` unless invoked via `python -m pytest -v` (no `pyproject.toml`/`pytest.ini` setting `pythonpath = ["."]`).
   - `ModelAGDP` uses a 2°×2° grid (`src/model_a_gdp.py:66-67`), so adjacent 1° `LAT_GRID` pairs share identical starting cells and identical posterior entries (`results/unblinded_results.json:149-164`).
   - During the 1-month SODA→GDP blend (`20 < m < 21`, `src/fields.py:214-218`), `OceanWindFields.current_uv` omits the `sden > 0.25` coastal fallback (negligible impact: coastal cells only, 1 month out of 31).

---

**Final Determination:** **`VERDICT: ACCEPT`** — cleared for private archival / GitHub + Zenodo release under the standing **SOCIAL EMBARGO** (no X/social posting).
