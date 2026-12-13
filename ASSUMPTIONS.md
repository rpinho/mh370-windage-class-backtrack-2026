# Implicit Assumptions Audit (`ASSUMPTIONS.md`)

**Lane:** `mh370_windage_class_backtrack` (Lead #42)  
**Method:** Every implicit assumption in Models A, B, and C is listed below with either a mathematical/numerical verification or a concrete counterexample / failure mode tested in our synthetic nulls and sensitivity suite.

---

## A1. Spherical 7th-Arc Geometry (Inmarsat-3F1 00:19 UTC BTO Ring)
- **Assumption:** The 7th arc is approximated as a spherical small circle of geocentric central angle $\psi = 45.64^\circ$ centered on the Inmarsat-3F1 subsatellite point `(1.64°N, 64.53°E)` at 00:19 UTC on 8 March 2014, neglecting WGS-84 oblateness ($\sim 0.1^\circ$) and terminal glide offset ($\sim 0.3^\circ$–$0.5^\circ$ from the 7th arc).
- **Verification:** Verified in `tests/test_pipeline.py::test_arc7_geometry_matches_atsb` against published ATSB waypoints (`35.6°S/92.80°E`, `34.7°S/94.00°E`, `30.0°S/99.02°E`, `25.0°S/102.80°E`) to within $<0.15^\circ$ — more than $10\times$ smaller than the $2.5^\circ$ spatial kernel and $1^\circ$ latitude grid spacing.
- **Counterexample / Failure Mode:** If the aircraft executed a controlled long-range glide $>100$ NM off the 7th arc ($\sim 1.7^\circ$ longitude), the true splashdown longitude would shift by $\sim 1.7^\circ$ east/west, introducing an $\sim 15$–$30$ day transit-time offset (small compared to the 60-day beaching-to-discovery waiting time).

## A2. A-Priori Physical Windage-Class Assignment
- **Assumption:** The 12 official confirmed / almost-certain MH370 debris items partition cleanly into three distinct physical windage/Stokes-drift classes based solely on documented geometry, thickness, and buoyancy:
  - `C1_AIRFOIL` ($n=2$): thick cambered wing control surfaces (Réunion flaperon, Pemba outboard flap) calibrated to CSIRO Griffin et al. (2017) sea trials ($\alpha_1 = 2.2\%$ of $U_{10}$, $\theta_1 = +20^\circ$ left of wind; GDP undrogued weight $w_1 = 1.00$).
  - `C2_FLAT_PANEL` ($n=6$): thin flat honeycomb composite panels ($\alpha_2 = 0.8\%$, $\theta_2 = 0^\circ$; $w_2 = 0.25$).
  - `C3_CURVED_INTERIOR` ($n=4$): curved engine cowling & buoyant cabin interior fragments ($\alpha_3 = 1.5\%$, $\theta_3 = 0^\circ$; $w_3 = 0.70$).
- **Counterexample / Failure Mode:**
  1. **Biofouling & waterlogging:** Over 500–900 days, gooseneck barnacle (*Lepas*) growth and internal water ingress increase draft and drag, gradually reducing $\alpha_c(t)$ and shifting an item from high-windage toward low-windage behavior. Constant-in-time $\alpha_c$ ignores this secular drift.
  2. **Pemba Island outboard flap (`C1_AIRFOIL`):** While geometrically a thick wing control surface like the flaperon, its damaged trailing-edge asymmetry was not tank-tested by CSIRO; its true leeway angle $\theta$ could differ from $+20^\circ$ (or even flip sign if inverted). Tested directly via Leave-One-Item-Out (LOO) jackknife and the Model B physics scan (`V3_REVERSED_LEEWAY_C1`, `V4_SWAPPED_C1_C2`).

## A3. Linear Windage + Stokes-Drift Parameterization from Monthly ASCAT Winds
- **Assumption:** Surface Stokes drift + direct windage is parameterized as $\alpha_c \mathbf{R}(\theta_c)\mathbf{W}_{10}$ using **monthly-mean** ASCAT 10m wind vectors (`ascat_wind_2014_2016.nc`).
- **Mathematical Critique / Counterexample:** Stokes drift scales nonlinearly with wind speed ($\propto |\mathbf{W}_{10}|^2$ in fetch-unlimited seas, or $\propto H_s^2 / T_p$ including swell). By Jensen's inequality, $\|\overline{\mathbf{W}}\| \le \overline{\|\mathbf{W}\|}$: monthly vector averaging cancels synoptic storm wind reversals (especially in the Southern Ocean roaring forties, $35^\circ\text{S}$–$45^\circ\text{S}$), underestimating instantaneous wind/wave variance and high-frequency Stokes transport! While part of this sub-monthly dispersion is absorbed by the Ornstein-Uhlenbeck eddy velocity term (`gdp_variance.nc`), any asymmetric storm-track rectification is lost.

## A4. Monthly Eulerian Currents (SODA 2014–2015 + GDP Climatology 2016)
- **Assumption:** Model B uses monthly-mean SODA 5m currents from March 2014 to December 2015, smoothly blended over month 20–21 into climatological monthly-mean GDP currents (`gdp_monthlymeans.nc`) for 2016, plus an Ornstein-Uhlenbeck Markov-1 eddy velocity with $T_L = 5$ days and local variance from `gdp_variance.nc`.
- **Counterexample / Failure Mode:**
  1. **2015–2016 Super El Niño / Indian Ocean Dipole:** Using climatological currents in 2016 misses interannual current anomalies in the western Indian Ocean (Madagascar / East African Coastal Current) during early-to-mid 2016. Tested explicitly via the sensitivity run (`use_soda=False`, pure GDP climatology across the full 2014–2016 period).
  2. **5m vs surface shear:** SODA's shallowest layer is 5.03 m depth, whereas floating debris sits in the top 0.05–0.30 m (stronger Ekman/wind-driven shear). This surface shear is partially folded into the effective windage/Stokes coefficient $\alpha_c$.
  3. **No spatial correlation of eddies between debris items:** Each particle draws independent OU eddy noise; in reality, two items breaking off the same aircraft initially share the same mesoscale eddy for the first ~10–30 days before separating by $>100$ km.

## A5. Empirical NOAA GDP Markov Stationarity & Drogued-Mixture Convexity (Model A)
- **Assumption:** Model A builds 30-day transition matrices $P_{\text{drog}}$ and $P_{\text{undrog}}$ pooled across 2005–2024 (climatological, non-seasonal) and models class $c$ as a convex mixture $P_c = (1-w_c)P_{\text{drog}} + w_c P_{\text{undrog}}$.
- **Mathematical Critique / Counterexample:**
  1. **Non-stationarity:** Pooling 2005–2024 ignores both seasonal monsoon reversals (critical north of $10^\circ\text{S}$, e.g. Pemba Island!) and 2014–2016 interannual variability.
  2. **Leeway-angle blind spot:** Undrogued GDP surface buoys are axisymmetric spheres (~0.35 m diameter) with $\theta \approx 0^\circ$ leeway angle! They **cannot** physically reproduce an asymmetric $+20^\circ$ left-of-wind airfoil sailing force. Therefore, Model A is an empirical windage-magnitude control, NOT an airfoil-leeway model — any systematic latitude offset between Model A and Model B on `C1_AIRFOIL` directly diagnoses the importance of the $+20^\circ$ asymmetric leeway angle!
  3. **Markov memorylessness:** 30-day Markov steps assume zero velocity autocorrelation across consecutive 30-day steps (justified because Indian Ocean Lagrangian integral timescale $T_L \approx 5$–$8$ days $\ll 30$ days, though persistent western-boundary jets like the Agulhas/East Madagascar Current violate strict memorylessness).

## A6. Beaching-to-Discovery Waiting Time & Coastal Detection Uniformity
- **Assumption:** An item discovered on day $t_i$ arrived at the coast at $t_{\text{arr}} = t_i - \tau$ with an exponential waiting-time prior $\tau \sim \text{Exp}(\tau_{\text{mean}} = 60\text{d})$ truncated to $[0, 180]$ days, and coastal search/reporting probability is treated as spatially uniform across the western Indian Ocean rim.
- **Counterexample / Failure Mode:**
  1. **Search-effort bias:** After the Réunion flaperon discovery (July 2015), active beach searches (e.g., Blaine Gibson in Mozambique, Madagascar, Mauritius) surged dramatically in 2016, making waiting times shorter in populated/searched beaches (Réunion, Mossel Bay, Mauritius) and potentially $>180$ days on remote beaches (Madagascar east coast, Pemba). Tested via waiting-time prior sensitivity ($\tau_{\text{mean}} \in \{30, 60, 120\}$ days).
  2. **Null-detection omission:** We condition strictly on the 12 *recovered* items and do not include the non-detection likelihood on Western Australian beaches (which ATSB/CSIRO used as an additional southern-arc constraint). Thus our posteriors reflect **western-rim debris agreement alone**, not full-basin non-detection constraints.

## A7. Conditional Independence of Items Within a Class & Grid Prior (Model C)
- **Assumption:** Within each class $c$, item log-likelihoods sum additively ($\ell_c(\phi) = \sum_{i \in c} \ln p(\text{item}_i \mid \phi)$), with a discrete uniform prior over $\phi_0 \in \{-40^\circ, -39^\circ, \dots, -20^\circ\}$ and a Half-Normal($6^\circ$) prior on hierarchical inter-class dispersion $\tau$ (with $H_1^{\text{hier}}$ integrating $\tau \ge 1.5^\circ$).
- **Verification:** Checked via 1,500 $H_0$ synthetic trials in `src/nulls.py` to verify empirical 90% credible interval coverage and empirical Type-I error of Cochran's $Q$ and $\ln \text{BF}_{01}^{\text{hier}}$. If item likelihoods were over-dispersed or under-dispersed, the empirical 90% CI coverage and $Q_{0.95}$ threshold will expose it directly before unblinding.
