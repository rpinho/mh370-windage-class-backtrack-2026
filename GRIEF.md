# Harsh-Referee Self-Critique (`GRIEF.md`)

**Lane:** `mh370_windage_class_backtrack` (Lead #42)  
**Purpose:** Attack our own results as the harshest referee would; disclose every failure mode, low-power boundary, and unmodeled systematic.

---

## Grief 1: Finite Sample Size ($n = 12$) Limits Power to Detect Moderate Inter-Class Bias
- **Attack:** Your headline result is "no significant inter-class disagreement" ($Q = 0.340$ on Model B, $Q = 0.517$ on Model A; $\ln\text{BF}_{01}^{\text{hier}} \approx 0$). Isn't that just absence of evidence because $n = 12$ items split into $(2, 6, 4)$ gives wide $\pm 5^\circ$ posteriors per class?
- **Exact Quantitative Disclosure (from 4,500 blind null trials):** **YES — partially.** Our own blind calibration (`results/null_calibration.json`) proves that with $(2, 6, 4)$ items and 500–900 days of mesoscale eddy dispersion:
  - Single-trial power at empirical $\alpha = 0.05$ is only **20.3%** (Model B) / **16.7%** (Model A) for divergent origins separated by $\ge 6^\circ$, and **36.7%** (Model B) / **35.0%** (Model A) for severe windage mis-specification (ROC-AUC `0.75–0.78`).
  - The hierarchical posterior on inter-class dispersion $\tau$ has median **`3.52°`** and 90% upper bound **`9.11°`** (Model B) / **`9.40°`** (Model A).
  - **Honest verdict:** The data are fully consistent with a shared 7th-arc origin ($H_0$, $Q = 0.34$, $p = 0.84$, Bhattacharyya overlap `0.89–0.94`), and they **do** rule out gross windage inversion on empirical GDP drifters (`A_inverted`: $Q = 4.67 > Q_{0.95} = 3.53$, spread `11.04°`, $\ln\text{BF}_{01}^{\text{hier}} = -0.927$). However, western-rim debris alone CANNOT rule out subtle ($1^\circ$–$4^\circ$) unmodeled inter-class windage biases.

## Grief 2: Western-Rim Debris Alone Cannot Distinguish the Sign of the Flaperon Leeway Angle
- **Attack:** You calibrated `C1_AIRFOIL` to CSIRO's $+20^\circ$ left-of-wind leeway angle, yet in your own Model B physics scan, `V3_REVERSED_LEEWAY_C1` ($\theta_1 = -20^\circ$) actually achieved slightly *higher* marginal evidence ($\ln Z_0 = -128.85$ vs $-131.03$, $\Delta \ln Z_0 = +2.18$) and slightly lower $Q$ (`0.251` vs `0.340`)! Doesn't that undermine the claim that inter-class agreement validates $+20^\circ$ leeway?
- **Exact Quantitative Disclosure:** **YES — disclosed in full.** With only $n = 2$ items in `C1_AIRFOIL` (`REU_FLAPERON` and `PEMBA_OUTBOARD_FLAP`) and **monthly-mean** ASCAT winds (which average out synoptic storm-track winds in the roaring forties), western-rim inter-class agreement strongly validates **nonzero Stokes/windage magnitude** (`V1_UNIFORM_STOKES` beats `V0_NO_WINDAGE` by $\Delta \ln Z_0 = +5.50$, Bayes factor $\approx 245:1$, shifting consensus from `-31.5°` to `-35.3°`), and disfavors swapping high/low windage classes (`V4_SWAPPED_C1_C2`: $Q=1.10$, spread `6.57°`), but **cannot independently resolve the sign of $\theta_1$** (`+20°` vs `0°` vs `-20°`). Resolving $\theta_1$ requires either CSIRO's direct physical sea-trial calibration or daily/6-hourly wave-model Stokes drift (WW3) + Western Australian non-detection likelihoods.

## Grief 3: Naive Backward-Time Trajectory Inversion Failed with a $+12^\circ$ Northward Bias
- **Attack:** Your Model B Backward-Time cross-check gave `-20.54° ± 0.84°` (piling up on the `-20°` northern grid boundary!), contradicting Model B Forward (`-32.41° ± 4.65°`) and Model A (`-29.15° ± 3.99°`) by $9^\circ$–$12^\circ$!
- **Root Cause & Diagnosis:** Naive backward Lagrangian integration ($-\mathbf{u}_{\text{curr}} - \mathbf{v}_{\text{wind}} + \mathbf{u}_{\text{eddy}}$) is **not** the Bayes-optimal inverse of a convergent, irreversible ocean circulation with absorbing coastlines. Reversing the fast westward South Equatorial Current (`10°S–22°S`) shoots backward trajectories straight east from Madagascar/Réunion into the northern 7th arc (`-20°S, 105°E`) while never reconstructing the forward-time entrainment from the Southern Ocean subtropical gyre (`30°S–38°S`). Per our strict pre-registered verification standards, we **reject** naive backward-time tracking as an estimator and retain **forward-time Fokker-Planck / Markov & forward Lagrangian ensembles** (Models A and B), which passed all 4,500 blind recovery trials with calibrated 90% CI coverage (`91.7%` and `88.6%`).

## Grief 4: Unconditional vs Conditional WIO Likelihood Selection Bias (Caught & Fixed Blind)
- **Attack:** How sensitive are your results to how you condition on recovery in the Western Indian Ocean?
- **Disclosure:** During our blind 4,500-trial calibration *before* unblinding, our initial unconditional likelihood $P(x_i, t_i \mid \phi_0)$ exhibited a severe **`+7.78°` northward bias** and `14.3%` 90% CI coverage because $P(E_{\text{WIO}} \mid \phi_0)$ is $2.4\times$ higher at `-22°S` than at `-40°S`, creating an unphysical $2.4^{12}$ selection bias when $N_{\text{total}}$ is unknown. Conditioning strictly on WIO recovery ($P(x_i, t_i \mid \phi_0, E_{\text{WIO}})$) reduced Model A bias from `+8.94°` to **`-0.15°`** (`91.7%` coverage) and Model B bias from `+7.78°` to **`-1.56°`** (`88.6%` coverage). Note that a residual `-1.56°` southward bias remains in Model B under `H0` synthetic injections (due to finite $1^\circ$ binning & boundary truncation at `-40°`), which explains why Model B's `C3` MAP hits the `-40°` boundary while pure GDP climatology peaks cleanly at **`-35.0°`** (`-33.75° ± 3.46°`).

## Grief 5: Monthly-Mean Fields & Missing Non-Detection Likelihoods
- **Attack:** SODA 5m currents end in Dec 2015 (forcing a 2016 fallback to GDP climatology), ASCAT winds are monthly means (suppressing storm-driven nonlinear Stokes drift), biofouling decay $\alpha_c(t)$ is unmodeled, and Western Australian non-detections are excluded.
- **Mitigation & Residual Impact:**
  - Switching entirely from SODA+GDP to pure GDP climatology currents shifts Model B consensus by only `1.34°` (`-32.41°` → `-33.75°`, MAP `-35.0°`, $Q$: `0.340` → `0.424`).
  - Varying the beaching-to-discovery waiting-time prior across `30d / 60d / 120d` shifts Model B consensus smoothly from `-34.39°` to `-32.41°` to `-31.15°` while keeping $Q \in [0.340, 0.385]$ invariant.
  - Because Western Australian non-detections are excluded, our 90% CIs (`[-40°, -27°]` for Model B, `[-36.1°, -22.2°]` for Model A) are deliberately conservative and reflect **western-rim debris agreement alone**.
