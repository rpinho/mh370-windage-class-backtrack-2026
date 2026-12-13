# LAUNCH_FACTS.md — MH370 Per-Item Windage-Class Backtrack Agreement Test (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-windage-class-backtrack-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25165563 (Concept DOI: `10.5281/zenodo.25165562`; Record: https://zenodo.org/records/25165563)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1) were performed by AI agents; all headline numbers were reproduced bit-for-bit from an isolated fresh clone (`7/7` pytest passed). Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 **`VERDICT: ACCEPT`** (`7/7` pytest passed with raw data, `5 passed / 2 skipped` without raw data; fresh-clone bit-for-bit reproducibility verified — see `REFEREE_R1.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed strictly prior to unblinding (`5b4a68ed8e539ec128967e12f466cd8e1a681432`, verified unaltered); R1 audited commit `a925e9f91bcf5c03e89798b529411d394574b1ff` (Lead #42).
- **Canonical Determinism SHA-256:**
  - `results/null_calibration.json`: `6fd4f1ce8896a2405764bce1fe3f72d5d2dc747cad1402cd4494ee1596f373e3`
  - `results/unblinded_results.json`: `15a915db3b03e2a6f797adf1c69eb2000edae197a6bfbf5262a3e44039f4793d`
  - `data_checksums.json`: `3a009322f21d05ecfa934c07730bd6fa46768c8f4e4e4b1ded9f802c6e86e600`

## Verified R1 Headline Numbers

### Overall Verdict: **MULTI-CLASS AGREEMENT ($H_0$ NOT REJECTED) + NONZERO WINDAGE/STOKES CONFIRMED**
- **Catalog:** 12 official confirmed / almost-certain MH370 debris items (2015–2016) partitioned strictly a priori into 3 physical windage classes:
  - `C1_AIRFOIL` (`n = 2`): `REU_FLAPERON`, `PEMBA_OUTBOARD_FLAP`
  - `C2_FLAT_PANEL` (`n = 6`): `MOZ_FLAP_FAIRING`, `MOZ_HORIZ_STAB`, `MAU_ILOT_BERNACHE`, `MAD_SAINTE_MARIE`, `MAD_ANTSIRAKA`, `ZAF_EAST_LONDON`
  - `C3_CURVED_INTERIOR` (`n = 4`): `ZAF_MOSSEL_COWLING`, `ROD_CABIN_BULKHEAD`, `MAU_RIAMBEL_INTERIOR`, `ZAF_KNYSNA_COWLING`
- **4,500 Blind Pre-Unblinding Calibration Trials (`results/null_calibration.json`) + WIO Conditional Normalization:**
  - Unconditional WIO likelihood suffered a `+7.78°` to `+8.94°` northward bias (`14.3%` 90% CI coverage) due to `P(E_WIO | phi_0)^12` selection bias; conditioning strictly on Western Indian Ocean recovery (`lon <= 66°E`, `lat in [-38°, 0°]`, `t >= 300d`) restored calibrated coverage:
    - Model A (`n = 1500` `H0`): bias `-0.15°`, RMSE `3.18°`, 90% CI coverage **`91.7%`**, ROC-AUC (`H1_wind` vs `H0` on `Q`) **`0.754`**, empirical `Q_0.95 = 3.529`.
    - Model B (`n = 1500` `H0`): bias `-1.56°`, RMSE `3.53°`, 90% CI coverage **`88.6%`**, ROC-AUC (`H1_wind` vs `H0` on `Q`) **`0.776`**, empirical `Q_0.95 = 2.504`.

### 1. Multi-Class Consensus on 7th-Arc Start Latitude
- **Model A (Empirical NOAA GDP Drogued/Undrogued Markov):** Combined consensus **`-29.15° ± 3.99°`** (MAP `-30.0°`), Cochran's **`Q = 0.517`** (`p = 0.772`), `ln_BF01_hier = -0.035`, spread `4.47°`, Bhattacharyya overlap `0.936`.
- **Model B (Physical Stokes + CSIRO Leeway Forward Ensemble):** Combined consensus **`-32.41° ± 4.65°`** (90% CI `[-40.0°, -27.0°]`), Cochran's **`Q = 0.340`** (`p = 0.844`), `ln_BF01_hier = -0.001`, spread `3.91°`, Bhattacharyya overlap `0.893`.
- **Model B Sensitivity (Pure GDP Climatology Currents, no SODA):** Combined consensus **`-33.75° ± 3.46°`** (MAP **`-35.0°`**), **`Q = 0.424`** (`p = 0.809`), `ln_BF01_hier = +0.020`, spread `4.24°`, overlap `0.882`.

### 2. Windage / Stokes Physics Constraints
- **Stokes/Windage vs Zero-Windage (Model B):** Adding Stokes/windage (`V1_UNIFORM_STOKES_NO_LEEWAY`, `-35.28°`, `ln_Z0 = -127.38`) beats zero-windage ocean currents (`V0_NO_WINDAGE`, `-31.52°`, `ln_Z0 = -132.88`) by **`Δln Z_0 = +5.50`** (**`~245:1`** Bayes factor).
- **Inverted Windage Rejected (Model A):** Inverting class windage (`A_inverted`: drogued airfoils, undrogued flat panels) breaks inter-class agreement past the calibrated `α = 0.05` threshold (**`Q = 4.670 > 3.529`**, spread `11.04°`, **`ln_BF01_hier = -0.927 < -0.542`**).
- **Naive Backward-Time Tracking Rejected (Model B-Backward):** Time-reversed advection + positive eddy diffusion (`-u_curr - v_wind + u_eddy`) fails with a **`+12°` northward irreversibility bias** (`-20.54° ± 0.84°`, piling up on the `-20°` northern boundary).

### 3. Honest Limitations (Disclosed in `GRIEF.md` & `REFEREE_R1.md`)
- Framing is strictly **$H_0$ Not Rejected** (`ln_BF01_hier ≈ -0.035 / -0.001`, uninformative neutral zone), NOT positive Bayesian proof of zero inter-class bias.
- Finite sample size (`n = 12`, `C1_AIRFOIL` `n = 2`) limits single-trial power at `α = 0.05` to `20.3%–36.7%` (hierarchical `τ` 90% upper bound `9.11°` Model B / `9.40°` Model A) and prevents distinguishing the sign of `C1_AIRFOIL`'s leeway angle (`+20°` vs `-20°`) from western-rim recoveries alone.
- Leave-One-Item-Out jackknife across all 12 items keeps Model B consensus in `[-34.13°, -31.03°]` (`Q in [0.066, 0.443]`); waiting-time priors (`30d / 60d / 120d`) keep consensus in `[-34.39°, -31.15°]` (`Q in [0.340, 0.385]`).
