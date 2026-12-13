# Status Report (`STATUS.md`)

**Lane:** `mh370_windage_class_backtrack` (Lead #42 — MH370 Per-Item Windage-Class Agreement Test)  
**Last Updated (UTC):** 2026-12-13T19:44:00Z  
**Status:** **COMPLETE — VERIFIED (BLIND FREEZE → 4,500 NULLS → UNBLINDED → FRESH-CLONE BIT-FOR-BIT MATCH)**  
**Social Embargo:** Strictly private (zero external posts or outreach).  
**Pre-Unblinding Freeze Commit:** `5b4a68ed8e539ec128967e12f466cd8e1a681432`

---

## 1. Headline Unblinded Results (12 Official MH370 Debris Items, 3 Physical Windage Classes)

| Model | `C1_AIRFOIL` ($n=2$) | `C2_FLAT_PANEL` ($n=6$) | `C3_CURVED_INTERIOR` ($n=4$) | Combined Consensus $\hat{\phi}_0$ | Cochran's $Q$ ($p_{\chi^2}$) | $\ln\text{BF}_{01}^{\text{hier}}$ | Spread $S_\phi$ | Overlap BC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Model A** (Empirical NOAA GDP Drogued/Undrogued Markov) | `-31.26° ± 5.62°` | `-26.80° ± 4.55°` | `-30.84° ± 5.08°` | **`-29.15° ± 3.99°`** (MAP `-30°`) | `0.517` (`p=0.772`) | `-0.035` | `4.47°` | `0.936` |
| **Model B** (Physical Stokes + CSIRO Leeway Forward Ensemble) | `-30.55° ± 5.17°` | `-31.23° ± 5.06°` | `-34.46° ± 5.03°` | **`-32.41° ± 4.65°`** (90% CI `[-40°, -27°]`) | `0.340` (`p=0.844`) | `-0.001` | `3.91°` | `0.893` |
| **Model B Sensitivity** (Pure GDP Climatology Currents, no SODA) | `-30.93° ± 6.09°` | `-29.53° ± 5.72°` | `-33.77° ± 3.89°` | **`-33.75° ± 3.46°`** (MAP **`-35°`**) | `0.424` (`p=0.809`) | `+0.020` | `4.24°` | `0.882` |
| **Model B-Backward** (*Rejected* — irreversible SEC bias; see `GRIEF.md`) | `-25.49° ± 5.71°` | `-20.93° ± 1.26°` | `-23.64° ± 4.08°` | `-20.54° ± 0.84°` (boundary pile-up) | `0.952` (`p=0.621`) | `+1.266` | `4.56°` | `0.874` |

### Key Scientific Conclusions
1. **Multi-Class Agreement ($H_0$ Not Rejected):** Both independent forward models show tight inter-class consistency across all three physical windage classes (`Q = 0.340` on Model B vs empirical $\alpha=0.05$ threshold `2.504`; `Q = 0.517` on Model A vs threshold `3.529`; Bhattacharyya overlap `0.89–0.94`), converging on a shared 7th-arc origin near **`32.4°S`–`33.8°S`** (Model B) / **`29.2°S`** (Model A, which lacks asymmetric airfoil leeway).
2. **Windage/Stokes Physics Constraints:**
   - **Empirical GDP Drifters (Model A Scan):** Assigning **inverted windage** (`A_inverted`: drogued airfoils, undrogued flat panels) breaks inter-class agreement beyond the calibrated $\alpha=0.05$ threshold (**`Q = 4.670 > 3.529`**, **`spread = 11.04°`**, **`ln_BF01_hier = -0.927 < -0.542`**), while surface-windage undrogued drifters (`A_all_undrogued`, `-36.30°`, `ln_Z0 = -105.03`) beat subsurface drogued drifters (`A_all_drogued`, `-22.42°`, `ln_Z0 = -107.14`) by $\Delta\ln Z_0 = +2.11$.
   - **Physical Stokes + Leeway (Model B Scan):** Adding Stokes/windage (`V1_UNIFORM_STOKES`, `-35.28°`) improves total Bayesian evidence over zero-windage ocean currents (`V0_NO_WINDAGE`, `-31.52°`) by **`Δln_Z0 = +5.50`** (Bayes factor $\approx 245:1$). Swapping C1/C2 physics (`V4_SWAPPED_C1_C2`) degrades agreement (`Q = 1.102`, `spread = 6.57°`, `BC = 0.789`).
   - **Honest Limit (Disclosed in `GRIEF.md`):** With $n = 2$ airfoil items and monthly ASCAT winds, western-rim agreement alone cannot distinguish the sign of `C1_AIRFOIL`'s leeway angle (`+20°` vs `-20°`), and single-trial power at $\alpha=0.05$ is `20%–37%` (hierarchical $\tau$ 90% upper bound `9.1°`).
3. **Robustness:** Across all 12 Leave-One-Item-Out jackknife drops on Model B, combined consensus stays in **`[-34.13°, -31.03°]`** with `Q in [0.066, 0.443]`. Across waiting-time priors (`30d / 60d / 120d`), consensus stays in **`[-34.39°, -31.15°]`** with `Q in [0.340, 0.385]`.

---

## 2. Blind Null Calibration Summary (4,500 Trials Pre-Unblinding)
- **Bug Caught & Fixed Blind:** Initial unconditional WIO likelihood exhibited `+7.78°` northward bias (`14.3%` 90% CI coverage) due to $P(E_{\text{WIO}}\mid\phi_0)^{12}$ selection bias; conditioning strictly on WIO arrival eliminated the bias and restored textbook calibration:
  - **Model A ($n=1500$ $H_0$):** bias `-0.15°`, RMSE `3.18°`, 90% CI coverage **`91.7%`**, ROC-AUC (`H1_wind` vs `H0` on $Q$) **`0.754`**.
  - **Model B ($n=1500$ $H_0$):** bias `-1.56°`, RMSE `3.53°`, 90% CI coverage **`88.6%`**, ROC-AUC (`H1_wind` vs `H0` on $Q$) **`0.776`**.

---

## 3. Verification & Reproducibility
- **Pytest Regression Suite:** `7 passed` (`test_arc7_geometry_matches_atsb`, `test_rotate_wind_left_cardinals`, `test_catalog_class_integrity`, `test_model_c_bayes_factor_identities`, `test_netcdf_axis_orientation_and_checksums`, `test_model_a_row_stochastic`, `test_unblind_requires_freeze_guard`).
- **Fresh-Clone Rerun (isolated clean clone):**
  - `pytest -v`: **7 passed in 6.86s**
  - `FRESH_CLONE_MODEL_A: EXACT BIT-FOR-BIT MATCH`
  - `FRESH_CLONE_MODEL_B: EXACT BIT-FOR-BIT MATCH`
- **Artifacts:** `FREEZE.md`, `ASSUMPTIONS.md`, `GRIEF.md`, `STATUS.md`, `results/null_calibration.json`, `results/unblinded_results.json`.
