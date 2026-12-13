"""Unblinded evaluation of official MH370 debris across Models A, B, and C.

HARD GUARDRAIL: Refuses to execute unless FREEZE.md exists in the project root.
"""

import json
import os
import time
from typing import Dict, List
import numpy as np

from .catalog import (
    CLASS_ORDER,
    LAT_GRID,
    WINDAGE_CLASSES,
    get_official_mh370_catalog,
)
from .fields import OceanWindFields, verify_data_checksums
from .model_a_gdp import ModelAGDP
from .model_b_physics import ModelBPhysics
from .model_c_hierarchy import ConsensusResult, evaluate_multiclass_consensus


def _serialize_consensus(res: ConsensusResult) -> Dict:
    return {
        "combined_mean_lat": round(res.combined_mean_lat, 4),
        "combined_sd_lat": round(res.combined_sd_lat, 4),
        "combined_map_lat": round(res.combined_map_lat, 4),
        "combined_ci90": [round(res.combined_ci90[0], 4), round(res.combined_ci90[1], 4)],
        "combined_posterior": [round(float(x), 6) for x in res.combined_posterior],
        "ln_Z0": round(res.ln_Z0, 4),
        "ln_Z1_ind": round(res.ln_Z1_ind, 4),
        "ln_Z1_hier": round(res.ln_Z1_hier, 4),
        "ln_BF01_ind": round(res.ln_BF01_ind, 4),
        "ln_BF01_hier": round(res.ln_BF01_hier, 4),
        "spread_deg": round(res.spread_deg, 4),
        "cochran_Q": round(res.cochran_Q, 4),
        "cochran_p_chi2": round(res.cochran_p_chi2, 6),
        "mean_bhattacharyya": round(res.mean_bhattacharyya, 4),
        "tau_posterior_median_deg": round(res.tau_posterior_median_deg, 4),
        "tau_posterior_90_upper_deg": round(res.tau_posterior_90_upper_deg, 4),
        "classes": {
            cid: {
                "mean_lat": round(s.mean_lat, 4),
                "sd_lat": round(s.sd_lat, 4),
                "map_lat": round(s.map_lat, 4),
                "ci90": [round(s.ci90_low, 4), round(s.ci90_high, 4)],
                "posterior": [round(float(x), 6) for x in s.posterior],
            }
            for cid, s in res.class_summaries.items()
        },
    }


def require_freeze_file(freeze_path: str = "FREEZE.md") -> None:
    if not os.path.exists(freeze_path) or os.path.getsize(freeze_path) < 100:
        raise RuntimeError(
            f"BLINDING GUARDRAIL: {freeze_path} must exist and be committed BEFORE unblinding!"
        )


def run_unblinded_analysis(
    data_dir: str = "data",
    checksums_path: str = "data_checksums.json",
    freeze_path: str = "FREEZE.md",
    out_path: str = "results/unblinded_results.json",
    n_per_lat: int = 1200,
    seed: int = 42,
) -> Dict:
    require_freeze_file(freeze_path)
    t0 = time.time()
    verify_data_checksums(data_dir, checksums_path)

    items = get_official_mh370_catalog()
    results: Dict = {
        "n_items": len(items),
        "lat_grid": [float(x) for x in LAT_GRID],
        "items": [
            {
                "item_id": it.item_id,
                "class_id": it.class_id,
                "location": it.location,
                "found_date": it.found_date,
                "days_since_crash": it.days_since_crash,
                "lat": it.lat,
                "lon": it.lon,
            }
            for it in items
        ],
    }

    # --- 1. Model A: Empirical NOAA GDP Drifter Markov ---
    print("[unblind] Running Model A (Empirical NOAA GDP Drifter Markov)...")
    model_a = ModelAGDP(os.path.join(data_dir, "gdp_tracks_io_2005_2024.npz"))
    ll_a_prereg = model_a.class_log_likelihoods(items)
    res_a_prereg = evaluate_multiclass_consensus(ll_a_prereg)
    results["model_a_preregistered"] = _serialize_consensus(res_a_prereg)
    results["model_a_diagnostics"] = model_a.diagnostics

    # Model A windage-mixture variants
    a_variants = {
        "A_all_drogued": {"C1_AIRFOIL": 0.0, "C2_FLAT_PANEL": 0.0, "C3_CURVED_INTERIOR": 0.0},
        "A_all_undrogued": {"C1_AIRFOIL": 1.0, "C2_FLAT_PANEL": 1.0, "C3_CURVED_INTERIOR": 1.0},
        "A_preregistered": {c: WINDAGE_CLASSES[c].gdp_undrogued_weight for c in CLASS_ORDER},
        "A_inverted": {"C1_AIRFOIL": 0.0, "C2_FLAT_PANEL": 1.0, "C3_CURVED_INTERIOR": 0.30},
    }
    results["model_a_physics_scan"] = {}
    for vname, wmap in a_variants.items():
        ll_v = model_a.class_log_likelihoods(items, class_weights=wmap)
        rv = evaluate_multiclass_consensus(ll_v)
        results["model_a_physics_scan"][vname] = {
            "weights": wmap,
            "combined_mean_lat": round(rv.combined_mean_lat, 4),
            "combined_sd_lat": round(rv.combined_sd_lat, 4),
            "ln_Z0": round(rv.ln_Z0, 4),
            "ln_BF01_hier": round(rv.ln_BF01_hier, 4),
            "ln_BF01_ind": round(rv.ln_BF01_ind, 4),
            "cochran_Q": round(rv.cochran_Q, 4),
            "spread_deg": round(rv.spread_deg, 4),
            "class_means": {c: round(rv.class_summaries[c].mean_lat, 4) for c in CLASS_ORDER},
        }

    # --- 2. Model B: Physical Stokes-Drift + Leeway-Angle Forward Ensemble ---
    print("[unblind] Running Model B (Physical Stokes + Leeway Forward Ensemble)...")
    fields_soda = OceanWindFields(data_dir, use_soda=True)
    model_b = ModelBPhysics(fields_soda)
    ll_b_prereg = model_b.class_log_likelihoods(items, n_per_lat=n_per_lat, seed=seed)
    res_b_prereg = evaluate_multiclass_consensus(ll_b_prereg)
    results["model_b_preregistered"] = _serialize_consensus(res_b_prereg)

    # --- 3. Model B Backward-Time Trajectory Inversion Cross-Check ---
    print("[unblind] Running Model B Backward-Time Inversion Cross-Check...")
    ll_b_back = model_b.backward_inversion(items, n_per_item=1500, seed=777)
    res_b_back = evaluate_multiclass_consensus(ll_b_back)
    results["model_b_backward_crosscheck"] = _serialize_consensus(res_b_back)

    # --- 4. Model B Windage/Stokes Physics Constraint Scan ---
    print("[unblind] Running Model B windage/Stokes physics scan...")
    b_variants = {
        "V0_NO_WINDAGE": {
            "C1_AIRFOIL": (0.0, 0.0, 0.0),
            "C2_FLAT_PANEL": (0.0, 0.0, 0.0),
            "C3_CURVED_INTERIOR": (0.0, 0.0, 0.0),
        },
        "V1_UNIFORM_STOKES_NO_LEEWAY": {
            "C1_AIRFOIL": (0.012, 0.0, 4.0),
            "C2_FLAT_PANEL": (0.012, 0.0, 4.0),
            "C3_CURVED_INTERIOR": (0.012, 0.0, 4.0),
        },
        "V2_PREREGISTERED_CSIRO": {
            c: (
                WINDAGE_CLASSES[c].windage_alpha,
                WINDAGE_CLASSES[c].leeway_angle_deg,
                WINDAGE_CLASSES[c].leeway_scatter_deg,
            )
            for c in CLASS_ORDER
        },
        "V3_REVERSED_LEEWAY_C1": {
            "C1_AIRFOIL": (0.022, -20.0, 5.0),
            "C2_FLAT_PANEL": (0.008, 0.0, 4.0),
            "C3_CURVED_INTERIOR": (0.015, 0.0, 8.0),
        },
        "V4_SWAPPED_C1_C2": {
            "C1_AIRFOIL": (0.008, 0.0, 4.0),
            "C2_FLAT_PANEL": (0.022, 20.0, 5.0),
            "C3_CURVED_INTERIOR": (0.015, 0.0, 8.0),
        },
    }
    results["model_b_physics_scan"] = {}
    for vname, pmap in b_variants.items():
        ll_v = model_b.class_log_likelihoods(items, class_params=pmap, n_per_lat=n_per_lat, seed=seed)
        rv = evaluate_multiclass_consensus(ll_v)
        results["model_b_physics_scan"][vname] = {
            "combined_mean_lat": round(rv.combined_mean_lat, 4),
            "combined_sd_lat": round(rv.combined_sd_lat, 4),
            "ln_Z0": round(rv.ln_Z0, 4),
            "ln_BF01_hier": round(rv.ln_BF01_hier, 4),
            "ln_BF01_ind": round(rv.ln_BF01_ind, 4),
            "cochran_Q": round(rv.cochran_Q, 4),
            "spread_deg": round(rv.spread_deg, 4),
            "mean_bhattacharyya": round(rv.mean_bhattacharyya, 4),
            "class_means": {c: round(rv.class_summaries[c].mean_lat, 4) for c in CLASS_ORDER},
            "class_sds": {c: round(rv.class_summaries[c].sd_lat, 4) for c in CLASS_ORDER},
        }

    # --- 5. Sensitivity Check: Pure GDP Climatology Currents (no SODA) ---
    print("[unblind] Running sensitivity check: pure GDP climatology currents...")
    fields_clim = OceanWindFields(data_dir, use_soda=False)
    model_b_clim = ModelBPhysics(fields_clim)
    ll_b_clim = model_b_clim.class_log_likelihoods(items, n_per_lat=n_per_lat, seed=seed)
    res_b_clim = evaluate_multiclass_consensus(ll_b_clim)
    results["sensitivity_pure_gdp_currents"] = _serialize_consensus(res_b_clim)

    # --- 6. Sensitivity Check: Waiting-Time Prior (30d, 60d, 120d) ---
    results["sensitivity_wait_prior"] = {}
    for w_mean in (30.0, 60.0, 120.0):
        model_b_w = ModelBPhysics(fields_soda, wait_mean_days=w_mean)
        # Reuse cached ensembles from model_b!
        model_b_w._cache = model_b._cache
        ll_w = model_b_w.class_log_likelihoods(items, n_per_lat=n_per_lat, seed=seed)
        rw = evaluate_multiclass_consensus(ll_w)
        results["sensitivity_wait_prior"][f"wait_{int(w_mean)}d"] = {
            "combined_mean_lat": round(rw.combined_mean_lat, 4),
            "ln_BF01_hier": round(rw.ln_BF01_hier, 4),
            "cochran_Q": round(rw.cochran_Q, 4),
            "spread_deg": round(rw.spread_deg, 4),
        }

    # --- 7. Leave-One-Item-Out (LOO) Jackknife on Model B ---
    print("[unblind] Running 12-item Leave-One-Item-Out jackknife...")
    loo_rows = []
    for drop_idx, dropped in enumerate(items):
        sub_items = [it for k, it in enumerate(items) if k != drop_idx]
        ll_sub = model_b.class_log_likelihoods(sub_items, n_per_lat=n_per_lat, seed=seed)
        r_sub = evaluate_multiclass_consensus(ll_sub)
        loo_rows.append(
            {
                "dropped_item": dropped.item_id,
                "dropped_class": dropped.class_id,
                "combined_mean_lat": round(r_sub.combined_mean_lat, 4),
                "ln_BF01_hier": round(r_sub.ln_BF01_hier, 4),
                "cochran_Q": round(r_sub.cochran_Q, 4),
                "spread_deg": round(r_sub.spread_deg, 4),
            }
        )
    results["loo_jackknife_model_b"] = loo_rows

    results["runtime_sec"] = round(time.time() - t0, 2)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"[unblind] Complete in {results['runtime_sec']}s -> {out_path}")
    return results


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="data")
    p.add_argument("--checksums", default="data_checksums.json")
    p.add_argument("--freeze", default="FREEZE.md")
    p.add_argument("--out", default="results/unblinded_results.json")
    p.add_argument("--n-per-lat", type=int, default=1200)
    p.add_argument("--seed", type=int, default=42)
    args = p.parse_args()
    run_unblinded_analysis(
        data_dir=args.data_dir,
        checksums_path=args.checksums,
        freeze_path=args.freeze,
        out_path=args.out,
        n_per_lat=args.n_per_lat,
        seed=args.seed,
    )
