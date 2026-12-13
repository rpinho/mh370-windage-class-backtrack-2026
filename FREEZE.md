# Pre-Registration & Analysis Freeze (`FREEZE.md`)

**Lane:** `mh370_windage_class_backtrack` (Lead #42)  
**Freeze Timestamp (UTC):** 2026-12-13T19:28:00Z  
**Blinding Status:** **BLIND** — zero statistics have been evaluated on the real MH370 debris catalog prior to this git commit.

---

## 1. Frozen Scientific Hypothesis
Test whether independent drift inversions of the 12 official confirmed / almost-certain MH370 debris items (2015–2016), partitioned strictly a priori by physical windage/Stokes-drift class (`C1_AIRFOIL`, `C2_FLAT_PANEL`, `C3_CURVED_INTERIOR`), agree on a single 7th-arc start latitude $\phi_0 \in [-40^\circ, -20^\circ]$ ($H_0$) versus exhibiting inter-class latitude divergence ($H_1$) indicative of unmodeled windage/Stokes-drift physics.

## 2. Frozen A-Priori Windage-Class Definitions (`src/catalog.py`)
1. **`C1_AIRFOIL` ($n=2$):** `REU_FLAPERON`, `PEMBA_OUTBOARD_FLAP`
   - Model A (GDP undrogued mixture): $w_1 = 1.00$
   - Model B (Physical Stokes + CSIRO leeway): $\alpha_1 = 0.022$, $\theta_1 = +20.0^\circ$ (left of wind), $\sigma_\theta = 5.0^\circ$
2. **`C2_FLAT_PANEL` ($n=6$):** `MOZ_FLAP_FAIRING`, `MOZ_HORIZ_STAB`, `MAU_ILOT_BERNACHE`, `MAD_SAINTE_MARIE`, `MAD_ANTSIRAKA`, `ZAF_EAST_LONDON`
   - Model A: $w_2 = 0.25$
   - Model B: $\alpha_2 = 0.008$, $\theta_2 = 0.0^\circ$, $\sigma_\theta = 4.0^\circ$
3. **`C3_CURVED_INTERIOR` ($n=4$):** `ZAF_MOSSEL_COWLING`, `ROD_CABIN_BULKHEAD`, `MAU_RIAMBEL_INTERIOR`, `ZAF_KNYSNA_COWLING`
   - Model A: $w_3 = 0.70$
   - Model B: $\alpha_3 = 0.015$, $\theta_3 = 0.0^\circ$, $\sigma_\theta = 8.0^\circ$

## 3. Frozen Models & Likelihood Specification
- **7th Arc:** Inmarsat-3F1 `(1.64°N, 64.53°E)`, geocentric central angle $\psi = 45.64^\circ$, evaluated on `LAT_GRID = [-40, -39, ..., -20]` (21 points).
- **Model A (`src/model_a_gdp.py`):** Purely empirical 30-day drogued vs undrogued NOAA GDP drifter Markov transition model (`61,416` drogued pairs, `122,112` undrogued pairs from `gdp_tracks_io_2005_2024.npz`), conditioned on WIO recovery (`lon <= 66°E`, `lat in [-38, 0]`, `steps >= 10`), spatial kernel $\sigma_{\text{pos}} = 2.5^\circ$, waiting-time prior $\text{Exp}(60\text{d})$ truncated to $[0, 180]\text{d}$.
- **Model B (`src/model_b_physics.py`):** Physical RK2 Lagrangian ensemble (`dt = 2.0d`, `T = 930d`, `n_per_lat = 1000`, `seed = 42`) using SODA 2014–2015 + GDP 2016 currents, ASCAT 2014–2016 10m winds, and OU eddy fluctuations ($T_L = 5\text{d}$, `gdp_variance.nc`), conditioned on WIO arrival, plus backward-time trajectory cross-check (`n_per_item = 1500`, `seed = 777`).
- **Model C (`src/model_c_hierarchy.py`):** Hierarchical Bayesian evidence comparing $H_0$ (shared $\phi_0$) vs $H_1^{\text{hier}}$ ($\tau \ge 1.5^\circ$, HalfNormal($6^\circ$) prior) and $H_1^{\text{ind}}$ (independent $\phi_c$), plus Cochran's $Q$, inter-class spread $S_\phi$, and Bhattacharyya overlap.

## 4. Frozen Blind Null Calibration Thresholds (`results/null_calibration.json`, 4,500 trials)
| Metric | Model A (GDP Markov) | Model B (Stokes+Leeway) |
|---|---:|---:|
| $H_0$ latitude RMSE ($n=1500$) | `3.18°` | `3.53°` |
| $H_0$ latitude bias ($n=1500$) | `-0.15°` | `-1.56°` |
| $H_0$ 90% CI coverage ($n=1500$) | `91.7%` | `88.6%` |
| Empirical $\alpha=0.05$ threshold $Q_{0.95}$ | **`3.529`** | **`2.504`** |
| Empirical $\alpha=0.05$ threshold $\ln\text{BF}_{01, 0.05}^{\text{hier}}$ | **`-0.542`** | **`-0.430`** |
| ROC-AUC ($H_1^{\text{div}}$ vs $H_0$, $\ln\text{BF}_{01}^{\text{hier}}$) | `0.671` | `0.675` |
| ROC-AUC ($H_1^{\text{wind}}$ vs $H_0$, $Q$) | `0.754` | `0.776` |

## 5. Frozen Decision Rule
- **Reject $H_0$ (inter-class disagreement / unmodeled windage bias):** if $Q > Q_{0.95}$ AND $\ln\text{BF}_{01}^{\text{hier}} < \ln\text{BF}_{01, 0.05}^{\text{hier}}$ on the primary physical model (Model B).
- **Support $H_0$ (multi-class consensus):** if $\ln\text{BF}_{01}^{\text{hier}} > 0$ AND $Q \le Q_{0.95}$ on both Model A and Model B.
- **Physics Constraint Diagnostic:** Compare $\ln Z_0$, $\ln\text{BF}_{01}^{\text{hier}}$, and $Q$ across `V0_NO_WINDAGE`, `V1_UNIFORM_STOKES_NO_LEEWAY`, `V2_PREREGISTERED_CSIRO`, `V3_REVERSED_LEEWAY_C1`, and `V4_SWAPPED_C1_C2`.

## 6. Frozen Unblinding Command
```bash
python -m src.unblind --data-dir data --checksums data_checksums.json --freeze FREEZE.md --out results/unblinded_results.json --n-per-lat 1000 --seed 42
```
