"""Blind synthetic multi-class injection & windage-mismatch null suite (>=4,500 trials).

IMPORTANT BLINDING RULE: This module NEVER imports or accesses the real MH370
debris catalog. All trials are generated strictly from forward oceanographic
particle ensembles and scored blindly across Models A, B, and C.
"""

import json
import os
import time
from typing import Dict, List, Tuple
import numpy as np

from .catalog import CLASS_ORDER, LAT_GRID, WINDAGE_CLASSES, DebrisItem
from .fields import OceanWindFields, verify_data_checksums
from .model_a_gdp import ModelAGDP
from .model_b_physics import ForwardEnsembleResult, ModelBPhysics
from .model_c_hierarchy import evaluate_multiclass_consensus

# Real class item counts (metadata only: 2 airfoils, 6 flat panels, 4 curved/interior)
CLASS_COUNTS = {
    "C1_AIRFOIL": 2,
    "C2_FLAT_PANEL": 6,
    "C3_CURVED_INTERIOR": 4,
}


def _sample_items_from_pool(
    rng: np.random.Generator,
    class_id: str,
    n_items: int,
    pool: np.ndarray,
    wait_mean_days: float = 60.0,
    wait_max_days: float = 180.0,
) -> List[DebrisItem]:
    """Sample n_items synthetic debris items from a WIO particle arrival pool [day, lat, lon]."""
    idx = rng.integers(0, len(pool), size=n_items)
    items = []
    for j, k in enumerate(idx):
        arr_day, lat, lon = pool[k]
        wait = min(float(rng.exponential(wait_mean_days)), wait_max_days)
        found_day = int(np.clip(round(arr_day + wait), 300, 920))
        items.append(
            DebrisItem(
                item_id=f"SYN_{class_id}_{j}",
                class_id=class_id,
                location="Synthetic WIO",
                found_date="2016-01-01",
                days_since_crash=found_day,
                lat=float(lat),
                lon=float(lon),
                status="Synthetic",
                physical_notes="Synthetic injection",
            )
        )
    return items


def _roc_auc(pos_scores: np.ndarray, neg_scores: np.ndarray) -> float:
    """Exact Mann-Whitney ROC-AUC where higher score = positive class."""
    pos = np.asarray(pos_scores, dtype=np.float64)
    neg = np.asarray(neg_scores, dtype=np.float64)
    # Vectorized via ranks
    all_s = np.concatenate([pos, neg])
    order = np.argsort(all_s, kind="mergesort")
    ranks = np.empty_like(order, dtype=np.float64)
    ranks[order] = np.arange(1, len(all_s) + 1, dtype=np.float64)
    n_pos = len(pos)
    n_neg = len(neg)
    u = np.sum(ranks[:n_pos]) - n_pos * (n_pos + 1) / 2.0
    return float(u / (n_pos * n_neg))


def _run_single_ens_worker(
    data_dir: str, alpha: float, leeway_deg: float, scatter_deg: float, n_per_lat: int, seed: int
) -> ForwardEnsembleResult:
    fields = OceanWindFields(data_dir, use_soda=True)
    mb = ModelBPhysics(fields, dt_days=2.0)
    return mb.run_forward_ensemble(
        alpha=alpha,
        leeway_deg=leeway_deg,
        leeway_scatter_deg=scatter_deg,
        n_per_lat=n_per_lat,
        seed=seed,
    )


def run_null_suite(
    data_dir: str,
    checksums_path: str,
    out_path: str,
    n_h0: int = 1500,
    n_h1_div: int = 1500,
    n_h1_wind: int = 1500,
    n_per_lat: int = 1200,
    seed: int = 20261213,
) -> Dict:
    t0 = time.time()
    verify_data_checksums(data_dir, checksums_path)

    print("[nulls] Building Model A (Empirical NOAA GDP drifter Markov)...")
    model_a = ModelAGDP(os.path.join(data_dir, "gdp_tracks_io_2005_2024.npz"))
    dens_a = {
        cid: model_a.propagate_densities(WINDAGE_CLASSES[cid].gdp_undrogued_weight)
        for cid in CLASS_ORDER
    }

    print("[nulls] Loading ocean & wind fields and running Model B forward ensembles (parallel)...")
    fields = OceanWindFields(data_dir, use_soda=True)
    model_b = ModelBPhysics(fields, dt_days=2.0)

    from concurrent.futures import ProcessPoolExecutor

    jobs = [
        (cid, WINDAGE_CLASSES[cid].windage_alpha, WINDAGE_CLASSES[cid].leeway_angle_deg, WINDAGE_CLASSES[cid].leeway_scatter_deg, n_per_lat, 42 + idx * 101)
        for idx, cid in enumerate(CLASS_ORDER)
    ]
    jobs.append(("MISMATCH_HI", 0.035, -20.0, 5.0, n_per_lat, 999))

    ens_b: Dict[str, ForwardEnsembleResult] = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(_run_single_ens_worker, data_dir, a, th, sc, npl, sd): name
            for name, a, th, sc, npl, sd in jobs
        }
        for fut in futs:
            name = futs[fut]
            res_ens = fut.result()
            if name == "MISMATCH_HI":
                ens_mismatch_hi = res_ens
            else:
                ens_b[name] = res_ens

    # Identify valid start latitudes (where all 3 classes have >= 20 WIO arrivals)
    valid_lat_indices = [
        i
        for i in range(len(LAT_GRID))
        if -38.0 <= LAT_GRID[i] <= -22.0
        and all(len(ens_b[c].wio_arrivals[i]) >= 20 for c in CLASS_ORDER)
        and len(ens_mismatch_hi.wio_arrivals[i]) >= 20
    ]
    print(
        f"[nulls] Valid synthetic start latitudes ({len(valid_lat_indices)}): "
        f"{[float(LAT_GRID[i]) for i in valid_lat_indices]}"
    )

    rng = np.random.default_rng(seed)

    def _score_trial(items: List[DebrisItem]):
        ll_a = {}
        ll_b = {}
        for cid in CLASS_ORDER:
            la = np.zeros(len(LAT_GRID), dtype=np.float64)
            lb = np.zeros(len(LAT_GRID), dtype=np.float64)
            for it in items:
                if it.class_id == cid:
                    la += np.log(model_a._item_likelihood_from_dens(dens_a[cid], it))
                    lb += np.log(model_b._item_likelihood_from_ens(ens_b[cid], it))
            ll_a[cid] = la
            ll_b[cid] = lb
        res_a = evaluate_multiclass_consensus(ll_a)
        res_b = evaluate_multiclass_consensus(ll_b)
        return res_a, res_b

    # --- 1. H0: Shared-Origin Injections ---
    print(f"[nulls] Running {n_h0} H0 shared-origin injection trials...")
    h0_records = {m: {"err": [], "covered90": [], "bf_hier": [], "bf_ind": [], "Q": [], "spread": [], "bc": []} for m in ("A", "B")}
    for _ in range(n_h0):
        li = int(rng.choice(valid_lat_indices))
        true_lat = float(LAT_GRID[li])
        items = []
        for cid in CLASS_ORDER:
            items.extend(_sample_items_from_pool(rng, cid, CLASS_COUNTS[cid], ens_b[cid].wio_arrivals[li]))
        ra, rb = _score_trial(items)
        for m, res in (("A", ra), ("B", rb)):
            h0_records[m]["err"].append(res.combined_mean_lat - true_lat)
            h0_records[m]["covered90"].append(res.combined_ci90[0] <= true_lat <= res.combined_ci90[1])
            h0_records[m]["bf_hier"].append(res.ln_BF01_hier)
            h0_records[m]["bf_ind"].append(res.ln_BF01_ind)
            h0_records[m]["Q"].append(res.cochran_Q)
            h0_records[m]["spread"].append(res.spread_deg)
            h0_records[m]["bc"].append(res.mean_bhattacharyya)

    # --- 2. H1_div: Divergent-Origin Nulls (classes separated by >= 6 deg) ---
    print(f"[nulls] Running {n_h1_div} H1_div divergent-origin null trials...")
    h1d_records = {m: {"bf_hier": [], "bf_ind": [], "Q": [], "spread": [], "bc": []} for m in ("A", "B")}
    for _ in range(n_h1_div):
        while True:
            lis = rng.choice(valid_lat_indices, size=3, replace=True)
            lats = LAT_GRID[lis]
            if float(np.max(lats) - np.min(lats)) >= 6.0:
                break
        items = []
        for cid, li in zip(CLASS_ORDER, lis):
            items.extend(_sample_items_from_pool(rng, cid, CLASS_COUNTS[cid], ens_b[cid].wio_arrivals[int(li)]))
        ra, rb = _score_trial(items)
        for m, res in (("A", ra), ("B", rb)):
            h1d_records[m]["bf_hier"].append(res.ln_BF01_hier)
            h1d_records[m]["bf_ind"].append(res.ln_BF01_ind)
            h1d_records[m]["Q"].append(res.cochran_Q)
            h1d_records[m]["spread"].append(res.spread_deg)
            h1d_records[m]["bc"].append(res.mean_bhattacharyya)

    # --- 3. H1_wind: Windage-Mismatch Nulls (same true origin, scrambled/inverted windage) ---
    print(f"[nulls] Running {n_h1_wind} H1_wind windage-mismatch null trials...")
    h1w_records = {m: {"err": [], "bf_hier": [], "bf_ind": [], "Q": [], "spread": [], "bc": []} for m in ("A", "B")}
    for _ in range(n_h1_wind):
        li = int(rng.choice(valid_lat_indices))
        true_lat = float(LAT_GRID[li])
        # C1 generated from mismatched inverted-leeway high-windage pool;
        # C2 generated from C1's high-windage pool; C3 from C2's low-windage pool
        items = []
        items.extend(_sample_items_from_pool(rng, "C1_AIRFOIL", CLASS_COUNTS["C1_AIRFOIL"], ens_mismatch_hi.wio_arrivals[li]))
        items.extend(_sample_items_from_pool(rng, "C2_FLAT_PANEL", CLASS_COUNTS["C2_FLAT_PANEL"], ens_b["C1_AIRFOIL"].wio_arrivals[li]))
        items.extend(_sample_items_from_pool(rng, "C3_CURVED_INTERIOR", CLASS_COUNTS["C3_CURVED_INTERIOR"], ens_b["C2_FLAT_PANEL"].wio_arrivals[li]))
        ra, rb = _score_trial(items)
        for m, res in (("A", ra), ("B", rb)):
            h1w_records[m]["err"].append(res.combined_mean_lat - true_lat)
            h1w_records[m]["bf_hier"].append(res.ln_BF01_hier)
            h1w_records[m]["bf_ind"].append(res.ln_BF01_ind)
            h1w_records[m]["Q"].append(res.cochran_Q)
            h1w_records[m]["spread"].append(res.spread_deg)
            h1w_records[m]["bc"].append(res.mean_bhattacharyya)

    summary = {
        "n_trials_total": int(n_h0 + n_h1_div + n_h1_wind),
        "n_h0": n_h0,
        "n_h1_div": n_h1_div,
        "n_h1_wind": n_h1_wind,
        "n_per_lat": n_per_lat,
        "seed": seed,
        "valid_latitudes": [float(LAT_GRID[i]) for i in valid_lat_indices],
        "model_a_diagnostics": model_a.diagnostics,
        "runtime_sec": round(time.time() - t0, 2),
        "models": {},
    }

    for m in ("A", "B"):
        err0 = np.asarray(h0_records[m]["err"])
        q0 = np.asarray(h0_records[m]["Q"])
        bf0 = np.asarray(h0_records[m]["bf_hier"])
        sp0 = np.asarray(h0_records[m]["spread"])

        q_div = np.asarray(h1d_records[m]["Q"])
        bf_div = np.asarray(h1d_records[m]["bf_hier"])
        sp_div = np.asarray(h1d_records[m]["spread"])

        q_wind = np.asarray(h1w_records[m]["Q"])
        bf_wind = np.asarray(h1w_records[m]["bf_hier"])
        sp_wind = np.asarray(h1w_records[m]["spread"])
        err_w = np.asarray(h1w_records[m]["err"])

        q95_thresh = float(np.quantile(q0, 0.95))
        bf05_thresh = float(np.quantile(bf0, 0.05))

        summary["models"][m] = {
            "H0_recovery": {
                "rmse_deg": float(np.sqrt(np.mean(err0 ** 2))),
                "bias_deg": float(np.mean(err0)),
                "mae_deg": float(np.mean(np.abs(err0))),
                "ci90_coverage": float(np.mean(h0_records[m]["covered90"])),
                "median_ln_BF01_hier": float(np.median(bf0)),
                "frac_BF01_hier_pos": float(np.mean(bf0 > 0.0)),
                "median_Q": float(np.median(q0)),
                "q95_empirical_thresh": q95_thresh,
                "bf05_empirical_thresh": bf05_thresh,
                "median_spread_deg": float(np.median(sp0)),
                "median_bhattacharyya": float(np.median(h0_records[m]["bc"])),
            },
            "H1_divergent_null": {
                "median_ln_BF01_hier": float(np.median(bf_div)),
                "frac_BF01_hier_neg": float(np.mean(bf_div < 0.0)),
                "median_Q": float(np.median(q_div)),
                "median_spread_deg": float(np.median(sp_div)),
                "power_Q_at_emp_05": float(np.mean(q_div > q95_thresh)),
                "power_BF_at_emp_05": float(np.mean(bf_div < bf05_thresh)),
                "roc_auc_Q_div_vs_H0": _roc_auc(q_div, q0),
                "roc_auc_BF_H0_vs_div": _roc_auc(bf0, bf_div),
            },
            "H1_windage_mismatch_null": {
                "rmse_deg": float(np.sqrt(np.mean(err_w ** 2))),
                "bias_deg": float(np.mean(err_w)),
                "median_ln_BF01_hier": float(np.median(bf_wind)),
                "median_Q": float(np.median(q_wind)),
                "median_spread_deg": float(np.median(sp_wind)),
                "power_Q_at_emp_05": float(np.mean(q_wind > q95_thresh)),
                "power_BF_at_emp_05": float(np.mean(bf_wind < bf05_thresh)),
                "roc_auc_Q_wind_vs_H0": _roc_auc(q_wind, q0),
                "roc_auc_BF_H0_vs_wind": _roc_auc(bf0, bf_wind),
            },
        }

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"[nulls] Complete in {summary['runtime_sec']}s -> {out_path}")
    return summary


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="data")
    p.add_argument("--checksums", default="data_checksums.json")
    p.add_argument("--out", default="results/null_calibration.json")
    p.add_argument("--n-h0", type=int, default=1500)
    p.add_argument("--n-h1-div", type=int, default=1500)
    p.add_argument("--n-h1-wind", type=int, default=1500)
    p.add_argument("--n-per-lat", type=int, default=1200)
    p.add_argument("--seed", type=int, default=20261213)
    args = p.parse_args()
    run_null_suite(
        args.data_dir,
        args.checksums,
        args.out,
        n_h0=args.n_h0,
        n_h1_div=args.n_h1_div,
        n_h1_wind=args.n_h1_wind,
        n_per_lat=args.n_per_lat,
        seed=args.seed,
    )
