"""Model B: Physical Stokes-Drift + Leeway-Angle Forward & Backward Trajectory Ensemble.

Integrates Lagrangian particles using:
- SODA 2014-2015 monthly surface currents (5m), seamlessly blended into GDP
  monthly climatology for 2016 (or pure GDP climatology in sensitivity runs).
- ASCAT 2014-2016 monthly 10m wind vectors.
- Ornstein-Uhlenbeck eddy velocity fluctuations calibrated to GDP variance
  (T_L = 5.0 days).
- Class-specific Stokes drift + direct windage rotated by leeway angle theta
  (+theta = left of wind in Southern Hemisphere, i.e., CCW in (u, v)).
"""

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import numpy as np
from .catalog import LAT_GRID, WINDAGE_CLASSES, DebrisItem, arc7_lon
from .fields import OceanWindFields

EARTH_RADIUS_M = 6371000.0
SEC_PER_DAY = 86400.0


def rotate_wind_left(wu: np.ndarray, wv: np.ndarray, angle_deg: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Rotate wind vector (wu, wv) counter-clockwise by angle_deg (+ = left of wind)."""
    rad = np.deg2rad(angle_deg)
    ca = np.cos(rad)
    sa = np.sin(rad)
    ru = wu * ca - wv * sa
    rv = wu * sa + wv * ca
    return ru, rv


@dataclass
class EnsembleGrid:
    """1-degree spatial grid for storing forward ensemble arrival densities."""

    lat_edges: np.ndarray
    lon_edges: np.ndarray

    def __post_init__(self):
        self.nlat = len(self.lat_edges) - 1
        self.nlon = len(self.lon_edges) - 1
        self.ncells = self.nlat * self.nlon
        self.lat_centers = 0.5 * (self.lat_edges[:-1] + self.lat_edges[1:])
        self.lon_centers = 0.5 * (self.lon_edges[:-1] + self.lon_edges[1:])
        self.dlat = float(self.lat_edges[1] - self.lat_edges[0])
        self.dlon = float(self.lon_edges[1] - self.lon_edges[0])
        lat_g, lon_g = np.meshgrid(self.lat_centers, self.lon_centers, indexing="ij")
        self.cell_lat = lat_g.ravel()
        self.cell_lon = lon_g.ravel()

    def coords_to_cell(self, lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
        iy = np.floor((lat - self.lat_edges[0]) / self.dlat).astype(np.int32)
        ix = np.floor((lon - self.lon_edges[0]) / self.dlon).astype(np.int32)
        valid = (iy >= 0) & (iy < self.nlat) & (ix >= 0) & (ix < self.nlon)
        return np.where(valid, iy * self.nlon + ix, -1)


@dataclass
class ForwardEnsembleResult:
    alpha: float
    leeway_deg: float
    n_per_lat: int
    # density[lat_idx, step_idx, cell_idx], step_idx = 0..n_steps (every step_days)
    density: np.ndarray
    # WIO arrival pool for realistic synthetic debris injection:
    # dict lat_idx -> array of shape (M, 3) with columns [day, lat, lon]
    wio_arrivals: Dict[int, np.ndarray]
    step_days: float


class ModelBPhysics:
    """Physical Stokes-drift + leeway-angle Lagrangian trajectory ensemble."""

    def __init__(
        self,
        fields: OceanWindFields,
        step_days: float = 30.0,
        total_days: int = 930,
        dt_days: float = 2.0,
        tau_eddy_days: float = 5.0,
        sigma_pos_deg: float = 2.5,
        wait_mean_days: float = 60.0,
        wait_max_days: float = 180.0,
        bg_floor: float = 1e-6,
    ):
        self.fields = fields
        self.step_days = step_days
        self.total_days = total_days
        self.n_steps = int(round(total_days / step_days))
        self.dt_days = dt_days
        self.tau_eddy_days = tau_eddy_days
        self.sigma_pos_deg = sigma_pos_deg
        self.wait_mean_days = wait_mean_days
        self.wait_max_days = wait_max_days
        self.bg_floor = bg_floor

        self.grid = EnsembleGrid(
            lat_edges=np.arange(-48.0, 6.0, 1.0, dtype=np.float64),
            lon_edges=np.arange(16.0, 120.0, 1.0, dtype=np.float64),
        )
        self.wio_mask = (
            (self.grid.cell_lon <= 66.0)
            & (self.grid.cell_lat >= -38.0)
            & (self.grid.cell_lat <= 0.0)
        )
        self._cache: Dict[Tuple[float, float, float, int, int], ForwardEnsembleResult] = {}

    def run_forward_ensemble(
        self,
        alpha: float,
        leeway_deg: float,
        leeway_scatter_deg: float = 5.0,
        n_per_lat: int = 1200,
        seed: int = 42,
    ) -> ForwardEnsembleResult:
        """Integrate forward RK2 Lagrangian ensemble from all 21 7th-arc latitudes."""
        key = (round(alpha, 5), round(leeway_deg, 3), round(leeway_scatter_deg, 3), n_per_lat, seed)
        if key in self._cache:
            return self._cache[key]

        rng = np.random.default_rng(seed)
        nlat0 = len(LAT_GRID)
        n_tot = nlat0 * n_per_lat

        lat_idx_all = np.repeat(np.arange(nlat0, dtype=np.int32), n_per_lat)
        lat = np.repeat(LAT_GRID, n_per_lat) + rng.normal(0.0, 0.1, size=n_tot)
        lon = arc7_lon(np.clip(lat, -43.0, -15.0)) + rng.normal(0.0, 0.1, size=n_tot)

        # Per-particle constant leeway orientation scatter
        theta_p = leeway_deg + rng.normal(0.0, leeway_scatter_deg, size=n_tot)

        # Initialize OU eddy velocity from local stationary variance
        su0, sv0 = self.fields.eddy_sigma(lat, lon)
        u_eddy = rng.normal(0.0, 1.0, size=n_tot) * su0
        v_eddy = rng.normal(0.0, 1.0, size=n_tot) * sv0

        beached = np.zeros(n_tot, dtype=bool)
        beach_day = np.full(n_tot, -1.0, dtype=np.float64)

        rho = np.exp(-self.dt_days / self.tau_eddy_days)
        ou_scale = np.sqrt(1.0 - rho * rho)
        dt_sec = self.dt_days * SEC_PER_DAY
        rad_to_deg = 180.0 / np.pi

        density = np.zeros((nlat0, self.n_steps + 1, self.grid.ncells), dtype=np.float64)
        wio_lists: Dict[int, List[np.ndarray]] = {i: [] for i in range(nlat0)}

        # Record step 0
        c0 = self.grid.coords_to_cell(lat, lon)
        for i in range(nlat0):
            sl = slice(i * n_per_lat, (i + 1) * n_per_lat)
            ok = c0[sl] >= 0
            if np.any(ok):
                np.add.at(density[i, 0], c0[sl][ok], 1.0 / n_per_lat)

        n_days = int(round(self.total_days / self.dt_days))
        snap_every = int(round(self.step_days / self.dt_days))

        for step in range(1, n_days + 1):
            day = (step - 0.5) * self.dt_days
            active = ~beached
            if not np.any(active):
                pass
            else:
                la_a = lat[active]
                lo_a = lon[active]

                # Update OU eddy velocity
                su, sv = self.fields.eddy_sigma(la_a, lo_a)
                u_eddy[active] = rho * u_eddy[active] + ou_scale * su * rng.normal(size=la_a.size)
                v_eddy[active] = rho * v_eddy[active] + ou_scale * sv * rng.normal(size=la_a.size)

                # RK2 Stage 1 (start of step)
                uc1, vc1, _ = self.fields.current_uv(day - 0.5 * self.dt_days, la_a, lo_a)
                wu1, wv1 = self.fields.wind_uv(day - 0.5 * self.dt_days, la_a, lo_a)
                rwu1, rwv1 = rotate_wind_left(wu1, wv1, theta_p[active])
                u1 = uc1 + alpha * rwu1 + u_eddy[active]
                v1 = vc1 + alpha * rwv1 + v_eddy[active]

                cos_la1 = np.maximum(np.cos(np.deg2rad(la_a)), 0.15)
                la_mid = np.clip(la_a + 0.5 * (v1 * dt_sec / EARTH_RADIUS_M) * rad_to_deg, -51.0, 9.0)
                lo_mid = np.clip(
                    lo_a + 0.5 * (u1 * dt_sec / (EARTH_RADIUS_M * cos_la1)) * rad_to_deg, 11.0, 124.0
                )

                # RK2 Stage 2 (midpoint)
                uc2, vc2, ocean_mid = self.fields.current_uv(day, la_mid, lo_mid)
                wu2, wv2 = self.fields.wind_uv(day, la_mid, lo_mid)
                rwu2, rwv2 = rotate_wind_left(wu2, wv2, theta_p[active])
                u2 = uc2 + alpha * rwu2 + u_eddy[active]
                v2 = vc2 + alpha * rwv2 + v_eddy[active]

                cos_mid = np.maximum(np.cos(np.deg2rad(la_mid)), 0.15)
                la_new = np.clip(la_a + (v2 * dt_sec / EARTH_RADIUS_M) * rad_to_deg, -51.0, 9.0)
                lo_new = np.clip(
                    lo_a + (u2 * dt_sec / (EARTH_RADIUS_M * cos_mid)) * rad_to_deg, 11.0, 124.0
                )

                # Check land/beaching at destination
                ocean_new = self.fields.ocean_fraction(la_new, lo_new)
                hit_land = (ocean_new < 0.25) | (ocean_mid < 0.15) | (lo_new <= 17.0) | (la_new >= 4.0)

                act_idx = np.where(active)[0]
                # Move non-beached particles; freeze beached particles at coastal boundary
                lat[act_idx[~hit_land]] = la_new[~hit_land]
                lon[act_idx[~hit_land]] = lo_new[~hit_land]
                if np.any(hit_land):
                    b_idx = act_idx[hit_land]
                    # Place at coastal edge (midpoint between last ocean and land)
                    lat[b_idx] = 0.5 * (la_a[hit_land] + la_new[hit_land])
                    lon[b_idx] = 0.5 * (lo_a[hit_land] + lo_new[hit_land])
                    beached[b_idx] = True
                    beach_day[b_idx] = step * self.dt_days

            if step % snap_every == 0:
                k = step // snap_every
                if k <= self.n_steps:
                    # Only count active particles OR particles newly beached during this step window
                    # (avoids smearing a month-12 beaching across months 13..31)
                    t_now = step * self.dt_days
                    t_prev = (step - snap_every) * self.dt_days
                    newly_beached = beached & (beach_day > t_prev) & (beach_day <= t_now)
                    eligible = (~beached) | newly_beached
                    cells = self.grid.coords_to_cell(lat, lon)
                    for i in range(nlat0):
                        sl = slice(i * n_per_lat, (i + 1) * n_per_lat)
                        ok = (cells[sl] >= 0) & eligible[sl]
                        if np.any(ok):
                            np.add.at(density[i, k], cells[sl][ok], 1.0 / n_per_lat)

                    # Record particles reaching Western Indian Ocean (lon <= 66E, day >= 300)
                    # for authentic synthetic debris sampling (matching the exact arrival density)
                    if t_now >= 300.0:
                        in_wio = eligible & (lon <= 66.0) & (lat >= -38.0) & (lat <= 0.0)
                        if np.any(in_wio):
                            w_idx = np.where(in_wio)[0]
                            w_li = lat_idx_all[w_idx]
                            arr_day = np.where(beached[w_idx], beach_day[w_idx], t_now)
                            for i in range(nlat0):
                                sel = w_li == i
                                if np.any(sel):
                                    sub = w_idx[sel]
                                    wio_lists[i].append(
                                        np.column_stack([arr_day[sel], lat[sub], lon[sub]])
                                    )

        # Condition arrival density on WIO recovery (removes P(E_WIO | lat_0)^N selection bias)
        wio_mass = density[:, 10:, :][:, :, self.wio_mask].sum(axis=(1, 2), keepdims=True)
        density = density / np.maximum(wio_mass, 1e-12)

        wio_arrivals: Dict[int, np.ndarray] = {}
        for i in range(nlat0):
            if wio_lists[i]:
                wio_arrivals[i] = np.vstack(wio_lists[i])
            else:
                wio_arrivals[i] = np.zeros((0, 3), dtype=np.float64)

        res = ForwardEnsembleResult(
            alpha=alpha,
            leeway_deg=leeway_deg,
            n_per_lat=n_per_lat,
            density=density,
            wio_arrivals=wio_arrivals,
            step_days=self.step_days,
        )
        self._cache[key] = res
        return res

    def _item_likelihood_from_ens(self, ens: ForwardEnsembleResult, item: DebrisItem) -> np.ndarray:
        """Compute likelihood P(item | lat_0) across LAT_GRID from forward ensemble."""
        cos_lat = np.cos(np.deg2rad(item.lat))
        d2 = (self.grid.cell_lat - item.lat) ** 2 + ((self.grid.cell_lon - item.lon) * cos_lat) ** 2
        k_pos = np.exp(-0.5 * d2 / (self.sigma_pos_deg ** 2))
        k_pos /= np.sum(k_pos) + 1e-12

        m_found = item.days_since_crash / self.step_days
        k_max = min(self.n_steps, int(np.ceil(m_found)))
        k_min = max(1, int(np.floor((item.days_since_crash - self.wait_max_days) / self.step_days)))
        steps = np.arange(k_min, k_max + 1, dtype=np.int32)
        if len(steps) == 0:
            steps = np.array([min(self.n_steps, max(1, int(round(m_found))))], dtype=np.int32)
        wait_days = np.maximum(0.0, item.days_since_crash - steps * self.step_days)
        w_t = np.exp(-wait_days / self.wait_mean_days)
        w_t /= np.sum(w_t)

        spatial_match = ens.density[:, steps, :] @ k_pos
        lik = spatial_match @ w_t + self.bg_floor
        return lik

    def class_log_likelihoods(
        self,
        items: List[DebrisItem],
        class_params: Optional[Dict[str, Tuple[float, float, float]]] = None,
        n_per_lat: int = 1200,
        seed: int = 42,
    ) -> Dict[str, np.ndarray]:
        """Return dict class_id -> log_likelihood(LAT_GRID) for each class present in items."""
        params = class_params or {
            cid: (spec.windage_alpha, spec.leeway_angle_deg, spec.leeway_scatter_deg)
            for cid, spec in WINDAGE_CLASSES.items()
        }
        out: Dict[str, np.ndarray] = {}
        for idx, cid in enumerate(sorted({it.class_id for it in items})):
            alpha, theta, scatter = params[cid]
            ens = self.run_forward_ensemble(
                alpha=alpha,
                leeway_deg=theta,
                leeway_scatter_deg=scatter,
                n_per_lat=n_per_lat,
                seed=seed + idx * 101,
            )
            ll = np.zeros(len(LAT_GRID), dtype=np.float64)
            for it in items:
                if it.class_id == cid:
                    ll += np.log(self._item_likelihood_from_ens(ens, it))
            out[cid] = ll
        return out

    def backward_inversion(
        self,
        items: List[DebrisItem],
        class_params: Optional[Dict[str, Tuple[float, float, float]]] = None,
        n_per_item: int = 1500,
        seed: int = 777,
    ) -> Dict[str, np.ndarray]:
        """Backward-time Lagrangian trajectory inversion from recovery sites back to 7th arc.

        Reverses mean advection (-u_curr - v_wind) while keeping positive OU eddy
        diffusion, releasing particles from each item's recovery site (nudged
        offshore into nearest ocean cell) at t_arr = t_found - tau_wait.
        Returns dict class_id -> normalized log-likelihood-equivalent density on LAT_GRID.
        """
        params = class_params or {
            cid: (spec.windage_alpha, spec.leeway_angle_deg, spec.leeway_scatter_deg)
            for cid, spec in WINDAGE_CLASSES.items()
        }
        rng = np.random.default_rng(seed)
        dt_sec = self.dt_days * SEC_PER_DAY
        rho = np.exp(-self.dt_days / self.tau_eddy_days)
        ou_scale = np.sqrt(1.0 - rho * rho)
        rad_to_deg = 180.0 / np.pi

        out: Dict[str, np.ndarray] = {}
        for cid in sorted({it.class_id for it in items}):
            alpha, theta, scatter = params[cid]
            ll = np.zeros(len(LAT_GRID), dtype=np.float64)
            for it in items:
                if it.class_id != cid:
                    continue
                # Nudge offshore into ocean if recovery point is on coastal land cell
                start_lat, start_lon = it.lat, it.lon
                for dlon_try in (0.0, 0.5, 1.0, 1.5, 2.0):
                    oc = self.fields.ocean_fraction(
                        np.array([start_lat]), np.array([start_lon + dlon_try])
                    )
                    if oc[0] > 0.5:
                        start_lon = start_lon + dlon_try
                        break

                lat = np.full(n_per_item, start_lat, dtype=np.float64) + rng.normal(0.0, 0.2, n_per_item)
                lon = np.full(n_per_item, start_lon, dtype=np.float64) + rng.normal(0.0, 0.2, n_per_item)
                theta_p = theta + rng.normal(0.0, scatter, n_per_item)
                # Sample random beaching-to-discovery delay
                wait = np.minimum(rng.exponential(self.wait_mean_days, size=n_per_item), self.wait_max_days)
                t_start = np.maximum(30.0, it.days_since_crash - wait)
                max_steps = int(np.ceil(np.max(t_start) / self.dt_days))

                su0, sv0 = self.fields.eddy_sigma(lat, lon)
                u_eddy = rng.normal(size=n_per_item) * su0
                v_eddy = rng.normal(size=n_per_item) * sv0

                for step in range(max_steps):
                    day = it.days_since_crash - step * self.dt_days
                    if day <= 0.0:
                        break
                    active = (day <= t_start) & (lon < 120.0) & (lat > -50.0) & (lat < 5.0)
                    if not np.any(active):
                        continue
                    la_a = lat[active]
                    lo_a = lon[active]
                    su, sv = self.fields.eddy_sigma(la_a, lo_a)
                    u_eddy[active] = rho * u_eddy[active] + ou_scale * su * rng.normal(size=la_a.size)
                    v_eddy[active] = rho * v_eddy[active] + ou_scale * sv * rng.normal(size=la_a.size)

                    uc, vc, _ = self.fields.current_uv(day, la_a, lo_a)
                    wu, wv = self.fields.wind_uv(day, la_a, lo_a)
                    rwu, rwv = rotate_wind_left(wu, wv, theta_p[active])
                    # Reversed advection + positive eddy diffusion
                    u_back = -(uc + alpha * rwu) + u_eddy[active]
                    v_back = -(vc + alpha * rwv) + v_eddy[active]

                    cos_la = np.maximum(np.cos(np.deg2rad(la_a)), 0.15)
                    la_new = np.clip(la_a + (v_back * dt_sec / EARTH_RADIUS_M) * rad_to_deg, -51.0, 9.0)
                    lo_new = np.clip(
                        lo_a + (u_back * dt_sec / (EARTH_RADIUS_M * cos_la)) * rad_to_deg, 11.0, 124.0
                    )
                    oc = self.fields.ocean_fraction(la_new, lo_new)
                    ok = oc > 0.2
                    act_idx = np.where(active)[0]
                    lat[act_idx[ok]] = la_new[ok]
                    lon[act_idx[ok]] = lo_new[ok]

                # Score final positions at t=0 against 7th-arc waypoints
                arc_lons = arc7_lon(LAT_GRID)
                item_lik = np.zeros(len(LAT_GRID), dtype=np.float64)
                for j, (alat, alon) in enumerate(zip(LAT_GRID, arc_lons)):
                    cos_a = np.cos(np.deg2rad(alat))
                    d2 = (lat - alat) ** 2 + ((lon - alon) * cos_a) ** 2
                    item_lik[j] = np.mean(np.exp(-0.5 * d2 / (4.0 ** 2))) + self.bg_floor
                ll += np.log(item_lik)
            out[cid] = ll
        return out
