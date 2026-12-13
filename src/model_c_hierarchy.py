"""Model C: Hierarchical Bayesian Multi-Class Consensus Model (H0 vs H1).

Tests whether independent drift inversions of distinct physical windage classes
agree on a single 7th-arc start latitude (H0: shared phi_0) versus class-divergent
effective start latitudes (H1: unmodeled windage/Stokes bias or separate origins).
"""

from dataclasses import dataclass
from typing import Dict, Tuple
import numpy as np
from scipy.special import logsumexp
from scipy.stats import chi2
from .catalog import CLASS_ORDER, LAT_GRID


@dataclass
class ClassPosteriorSummary:
    class_id: str
    mean_lat: float
    sd_lat: float
    map_lat: float
    ci90_low: float
    ci90_high: float
    posterior: np.ndarray  # shape (len(LAT_GRID),)


@dataclass
class ConsensusResult:
    class_summaries: Dict[str, ClassPosteriorSummary]
    combined_mean_lat: float
    combined_sd_lat: float
    combined_map_lat: float
    combined_ci90: Tuple[float, float]
    combined_posterior: np.ndarray
    ln_Z0: float
    ln_Z1_ind: float
    ln_Z1_hier: float
    ln_BF01_ind: float
    ln_BF01_hier: float
    spread_deg: float
    cochran_Q: float
    cochran_p_chi2: float
    mean_bhattacharyya: float
    tau_posterior_median_deg: float
    tau_posterior_90_upper_deg: float


def _posterior_stats(probs: np.ndarray, grid: np.ndarray = LAT_GRID) -> Tuple[float, float, float, float, float]:
    p = np.asarray(probs, dtype=np.float64)
    p = p / np.sum(p)
    mean = float(np.sum(grid * p))
    var = float(np.sum(((grid - mean) ** 2) * p))
    sd = float(np.sqrt(max(var, 1e-12)))
    map_val = float(grid[int(np.argmax(p))])
    cdf = np.cumsum(p)
    q05 = float(np.interp(0.05, cdf, grid))
    q95 = float(np.interp(0.95, cdf, grid))
    return mean, sd, map_val, q05, q95


def evaluate_multiclass_consensus(
    class_log_liks: Dict[str, np.ndarray],
    grid: np.ndarray = LAT_GRID,
    tau_prior_scale: float = 6.0,
    tau_min_h1: float = 1.5,
) -> ConsensusResult:
    """Compute H0 vs H1 Bayesian evidence, Cochran's Q, and hierarchical tau posterior."""
    cids = [c for c in CLASS_ORDER if c in class_log_liks]
    if len(cids) < 2:
        raise ValueError(f"Need at least 2 classes for consensus test, got {cids}")

    K = len(grid)
    log_prior_phi = -np.log(K)

    # 1. Per-class posteriors and marginal likelihoods
    class_summaries: Dict[str, ClassPosteriorSummary] = {}
    ln_Z_each = []
    ll_sum = np.zeros(K, dtype=np.float64)

    for cid in cids:
        ll = np.asarray(class_log_liks[cid], dtype=np.float64)
        if ll.shape != (K,):
            raise ValueError(f"Log-likelihood shape mismatch for {cid}: {ll.shape} != {(K,)}")
        ln_zc = float(logsumexp(ll) + log_prior_phi)
        ln_Z_each.append(ln_zc)
        p_c = np.exp(ll - logsumexp(ll))
        m, s, mp, q05, q95 = _posterior_stats(p_c, grid)
        class_summaries[cid] = ClassPosteriorSummary(
            class_id=cid,
            mean_lat=m,
            sd_lat=s,
            map_lat=mp,
            ci90_low=q05,
            ci90_high=q95,
            posterior=p_c,
        )
        ll_sum += ll

    # 2. H0: shared start latitude phi_0
    ln_Z0 = float(logsumexp(ll_sum) + log_prior_phi)
    p0 = np.exp(ll_sum - logsumexp(ll_sum))
    c_mean, c_sd, c_map, c_q05, c_q95 = _posterior_stats(p0, grid)

    # 3. H1_ind: completely independent class start latitudes
    ln_Z1_ind = float(np.sum(ln_Z_each))
    ln_BF01_ind = ln_Z0 - ln_Z1_ind

    # 4. Hierarchical random-effects model over (mu, tau)
    # Full tau grid [0.0 .. 15.0] for posterior over tau; H1_hier integrates tau >= tau_min_h1
    tau_grid = np.linspace(0.0, 15.0, 31)  # step 0.5 deg
    # Half-Normal prior on tau
    log_pi_tau = -0.5 * (tau_grid / tau_prior_scale) ** 2
    log_pi_tau -= logsumexp(log_pi_tau)

    mu_grid = grid  # same 21-point grid
    log_pi_mu = -np.log(len(mu_grid))

    # For each tau, compute log marginal likelihood L(tau) = log sum_mu pi(mu) prod_c sum_phi exp(ll_c(phi)) p(phi|mu,tau)
    log_lik_tau = np.zeros(len(tau_grid), dtype=np.float64)
    ll_stack = np.stack([class_log_liks[c] for c in cids], axis=0)  # (C, K)

    for it, tau in enumerate(tau_grid):
        if tau < 1e-6:
            # tau = 0 is identical to H0
            log_lik_tau[it] = ln_Z0
        else:
            # diff[m, k] = (grid[k] - mu_grid[m])
            diff = grid[None, :] - mu_grid[:, None]  # (M, K)
            log_kern = -0.5 * (diff / tau) ** 2
            log_kern -= logsumexp(log_kern, axis=1, keepdims=True)  # normalized p(phi | mu, tau)
            # For each class c and mu m: log sum_k exp(ll_c[k] + log_kern[m, k])
            # shape (C, M, K) -> sum over K -> (C, M) -> sum over C -> (M,)
            log_class_given_mu = logsumexp(ll_stack[:, None, :] + log_kern[None, :, :], axis=2)
            log_joint_mu = np.sum(log_class_given_mu, axis=0) + log_pi_mu
            log_lik_tau[it] = float(logsumexp(log_joint_mu))

    # H1_hier evidence over tau >= tau_min_h1
    h1_mask = tau_grid >= tau_min_h1
    log_pi_tau_h1 = log_pi_tau[h1_mask] - logsumexp(log_pi_tau[h1_mask])
    ln_Z1_hier = float(logsumexp(log_lik_tau[h1_mask] + log_pi_tau_h1))
    ln_BF01_hier = ln_Z0 - ln_Z1_hier

    # Posterior over tau on full grid [0..15]
    log_post_tau = log_lik_tau + log_pi_tau
    post_tau = np.exp(log_post_tau - logsumexp(log_post_tau))
    cdf_tau = np.cumsum(post_tau)
    tau_med = float(np.interp(0.50, cdf_tau, tau_grid))
    tau_90 = float(np.interp(0.90, cdf_tau, tau_grid))

    # 5. Frequentist heterogeneity & overlap metrics
    means = np.array([class_summaries[c].mean_lat for c in cids])
    sds = np.array([class_summaries[c].sd_lat for c in cids])
    spread = float(np.max(means) - np.min(means))

    inv_var = 1.0 / np.maximum(sds ** 2, 0.25)  # floor variance at 0.5 deg^2 (grid resolution)
    ivw_mean = float(np.sum(means * inv_var) / np.sum(inv_var))
    Q = float(np.sum(((means - ivw_mean) ** 2) * inv_var))
    p_Q = float(chi2.sf(Q, df=len(cids) - 1))

    # Mean pairwise Bhattacharyya coefficient
    bcs = []
    for i in range(len(cids)):
        for j in range(i + 1, len(cids)):
            bc = float(np.sum(np.sqrt(class_summaries[cids[i]].posterior * class_summaries[cids[j]].posterior)))
            bcs.append(bc)
    mean_bc = float(np.mean(bcs))

    return ConsensusResult(
        class_summaries=class_summaries,
        combined_mean_lat=c_mean,
        combined_sd_lat=c_sd,
        combined_map_lat=c_map,
        combined_ci90=(c_q05, c_q95),
        combined_posterior=p0,
        ln_Z0=ln_Z0,
        ln_Z1_ind=ln_Z1_ind,
        ln_Z1_hier=ln_Z1_hier,
        ln_BF01_ind=ln_BF01_ind,
        ln_BF01_hier=ln_BF01_hier,
        spread_deg=spread,
        cochran_Q=Q,
        cochran_p_chi2=p_Q,
        mean_bhattacharyya=mean_bc,
        tau_posterior_median_deg=tau_med,
        tau_posterior_90_upper_deg=tau_90,
    )
