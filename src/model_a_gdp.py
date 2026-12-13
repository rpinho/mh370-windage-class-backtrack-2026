"""Model A: Empirical Drogued-vs-Undrogued NOAA GDP Drifter Markov Transition Model.

Uses ONLY raw real NOAA Global Drifter Program trajectories
(gdp_tracks_io_2005_2024.npz). Zero ocean-model currents, zero wind fields,
zero Stokes-drift equations.

Class-specific windage is represented purely empirically via the convex mixture
between real drogued and real undrogued drifter 30-day transition operators:
    P_c = (1 - w_c) * P_drog + w_c * P_undrog
"""

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import numpy as np
from .catalog import LAT_GRID, WINDAGE_CLASSES, DebrisItem, arc7_lon


@dataclass
class GDPGrid:
    lat_edges: np.ndarray  # shape (nlat+1,)
    lon_edges: np.ndarray  # shape (nlon+1,)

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
        """Map (lat, lon) arrays to flat cell index [0..ncells-1], or -1 if out of bounds."""
        iy = np.floor((lat - self.lat_edges[0]) / self.dlat).astype(np.int32)
        ix = np.floor((lon - self.lon_edges[0]) / self.dlon).astype(np.int32)
        valid = (iy >= 0) & (iy < self.nlat) & (ix >= 0) & (ix < self.nlon)
        idx = np.where(valid, iy * self.nlon + ix, -1)
        return idx


class ModelAGDP:
    """Empirical NOAA GDP drogued-vs-undrogued Lagrangian Markov transition model."""

    def __init__(
        self,
        npz_path: str,
        step_days: float = 30.0,
        max_steps: int = 32,
        sigma_pos_deg: float = 2.5,
        wait_mean_days: float = 60.0,
        wait_max_days: float = 180.0,
        bg_floor: float = 1e-6,
    ):
        self.npz_path = npz_path
        self.step_days = step_days
        self.max_steps = max_steps
        self.sigma_pos_deg = sigma_pos_deg
        self.wait_mean_days = wait_mean_days
        self.wait_max_days = wait_max_days
        self.bg_floor = bg_floor

        self.grid = GDPGrid(
            lat_edges=np.arange(-48.0, 6.0, 2.0, dtype=np.float64),
            lon_edges=np.arange(16.0, 120.0, 2.0, dtype=np.float64),
        )
        self.wio_mask = (
            (self.grid.cell_lon <= 66.0)
            & (self.grid.cell_lat >= -38.0)
            & (self.grid.cell_lat <= 0.0)
        )
        self.P_drog, self.P_undrog, self.diagnostics = self._build_transitions(npz_path)
        self._density_cache: Dict[float, np.ndarray] = {}
        self._cond_cache: Dict[float, np.ndarray] = {}

    def _build_transitions(self, npz_path: str) -> Tuple[np.ndarray, np.ndarray, Dict]:
        z = np.load(npz_path)
        ids = z["drifter_id"]
        t_sec = z["time_sec"]
        lat = z["lat"].astype(np.float64)
        lon = z["lon"].astype(np.float64)
        und = z["undrogued"].astype(bool)

        # Sort by (drifter_id, time_sec)
        order = np.lexsort((t_sec, ids))
        ids = ids[order]
        t_sec = t_sec[order]
        lat = lat[order]
        lon = lon[order]
        und = und[order]

        _, starts = np.unique(ids, return_index=True)
        ends = np.append(starts[1:], len(ids))

        dt_target = self.step_days * 86400.0
        dt_min = (self.step_days - 5.0) * 86400.0
        dt_max = (self.step_days + 5.0) * 86400.0
        min_stride_sec = 5.0 * 86400.0  # avoid 6-hr oversampling redundancy

        src_d, dst_d = [], []
        src_u, dst_u = [], []
        dlat_d, dlon_d, slat_d, slon_d = [], [], [], []
        dlat_u, dlon_u, slat_u, slon_u = [], [], [], []

        for s, e in zip(starts, ends):
            n = e - s
            if n < 2:
                continue
            ti = t_sec[s:e]
            la = lat[s:e]
            lo = lon[s:e]
            un = und[s:e]

            # Subsample start points every >= 5 days
            last_t = -1e18
            i_starts = []
            for k in range(n - 1):
                if ti[k] - last_t >= min_stride_sec:
                    i_starts.append(k)
                    last_t = ti[k]
            if not i_starts:
                continue
            i_arr = np.asarray(i_starts, dtype=np.int32)
            j_arr = np.searchsorted(ti, ti[i_arr] + dt_target, side="left")
            valid = j_arr < n
            i_arr = i_arr[valid]
            j_arr = j_arr[valid]
            if len(i_arr) == 0:
                continue
            dt = ti[j_arr] - ti[i_arr]
            ok = (dt >= dt_min) & (dt <= dt_max)
            i_arr = i_arr[ok]
            j_arr = j_arr[ok]
            if len(i_arr) == 0:
                continue

            c0 = self.grid.coords_to_cell(la[i_arr], lo[i_arr])
            c1 = self.grid.coords_to_cell(la[j_arr], lo[j_arr])
            in_grid = (c0 >= 0) & (c1 >= 0)
            i_arr, j_arr, c0, c1 = i_arr[in_grid], j_arr[in_grid], c0[in_grid], c1[in_grid]

            both_drog = (~un[i_arr]) & (~un[j_arr])
            both_undrog = un[i_arr] & un[j_arr]

            if np.any(both_drog):
                src_d.append(c0[both_drog])
                dst_d.append(c1[both_drog])
                slat_d.append(la[i_arr[both_drog]])
                slon_d.append(lo[i_arr[both_drog]])
                dlat_d.append(la[j_arr[both_drog]] - la[i_arr[both_drog]])
                dlon_d.append(lo[j_arr[both_drog]] - lo[i_arr[both_drog]])
            if np.any(both_undrog):
                src_u.append(c0[both_undrog])
                dst_u.append(c1[both_undrog])
                slat_u.append(la[i_arr[both_undrog]])
                slon_u.append(lo[i_arr[both_undrog]])
                dlat_u.append(la[j_arr[both_undrog]] - la[i_arr[both_undrog]])
                dlon_u.append(lo[j_arr[both_undrog]] - lo[i_arr[both_undrog]])

        src_d = np.concatenate(src_d)
        dst_d = np.concatenate(dst_d)
        src_u = np.concatenate(src_u)
        dst_u = np.concatenate(dst_u)

        P_drog, n_drog_filled = self._counts_to_matrix(
            src_d,
            dst_d,
            np.concatenate(slat_d),
            np.concatenate(slon_d),
            np.concatenate(dlat_d),
            np.concatenate(dlon_d),
        )
        P_undrog, n_undrog_filled = self._counts_to_matrix(
            src_u,
            dst_u,
            np.concatenate(slat_u),
            np.concatenate(slon_u),
            np.concatenate(dlat_u),
            np.concatenate(dlon_u),
        )

        # Compute empirical mean westward & northward speed difference (undrogued - drogued) in mid-basin
        dlon_d_all = np.concatenate(dlon_d)
        dlon_u_all = np.concatenate(dlon_u)
        dlat_d_all = np.concatenate(dlat_d)
        dlat_u_all = np.concatenate(dlat_u)

        diag = {
            "n_drog_pairs": int(len(src_d)),
            "n_undrog_pairs": int(len(src_u)),
            "n_drog_cells_direct": int(n_drog_filled),
            "n_undrog_cells_direct": int(n_undrog_filled),
            "mean_dlat_30d_drog": float(np.mean(dlat_d_all)),
            "mean_dlat_30d_undrog": float(np.mean(dlat_u_all)),
            "mean_dlon_30d_drog": float(np.mean(dlon_d_all)),
            "mean_dlon_30d_undrog": float(np.mean(dlon_u_all)),
        }
        return P_drog, P_undrog, diag

    def _counts_to_matrix(
        self,
        src: np.ndarray,
        dst: np.ndarray,
        slat: np.ndarray,
        slon: np.ndarray,
        dlat: np.ndarray,
        dlon: np.ndarray,
        min_direct: int = 5,
    ) -> Tuple[np.ndarray, int]:
        nc = self.grid.ncells
        mat = np.zeros((nc, nc), dtype=np.float64)
        np.add.at(mat, (src, dst), 1.0)
        row_sums = mat.sum(axis=1)
        direct_mask = row_sums >= min_direct

        # Normalize rows with sufficient direct observations
        P = np.zeros((nc, nc), dtype=np.float64)
        P[direct_mask] = mat[direct_mask] / row_sums[direct_mask, None]

        # For sparse cells (< min_direct), pool displacement vectors from neighbors within 4 deg
        sparse_cells = np.where(~direct_mask)[0]
        for cell in sparse_cells:
            clat = self.grid.cell_lat[cell]
            clon = self.grid.cell_lon[cell]
            near = (np.abs(slat - clat) <= 4.0) & (np.abs(slon - clon) <= 4.0)
            if np.sum(near) >= 5:
                nlat = clat + dlat[near]
                nlon = clon + dlon[near]
                dest_c = self.grid.coords_to_cell(nlat, nlon)
                ok = dest_c >= 0
                if np.any(ok):
                    dist2 = (slat[near][ok] - clat) ** 2 + (slon[near][ok] - clon) ** 2
                    w = np.exp(-0.5 * dist2 / (2.0 ** 2))
                    row = np.zeros(nc, dtype=np.float64)
                    np.add.at(row, dest_c[ok], w)
                    P[cell] = row / row.sum()
                    continue
            # Land or completely unobserved cell: absorbing boundary
            P[cell, cell] = 1.0

        return P, int(np.sum(direct_mask))

    def propagate_densities(self, undrogued_weight: float) -> np.ndarray:
        """Return density cube of shape (len(LAT_GRID), max_steps+1, ncells)."""
        key = round(float(undrogued_weight), 4)
        if key in self._cond_cache:
            return self._cond_cache[key]

        w = float(np.clip(undrogued_weight, 0.0, 1.0))
        P = (1.0 - w) * self.P_drog + w * self.P_undrog

        nlat0 = len(LAT_GRID)
        dens = np.zeros((nlat0, self.max_steps + 1, self.grid.ncells), dtype=np.float64)
        start_lons = arc7_lon(LAT_GRID)
        start_cells = self.grid.coords_to_cell(LAT_GRID, start_lons)
        for i, c in enumerate(start_cells):
            if c < 0:
                raise ValueError(f"7th arc point ({LAT_GRID[i]}, {start_lons[i]}) outside GDP grid")
            dens[i, 0, c] = 1.0

        state = dens[:, 0, :].copy()
        for step in range(1, self.max_steps + 1):
            state = state @ P
            dens[:, step, :] = state

        self._density_cache[key] = dens
        wio_mass = dens[:, 10:, :][:, :, self.wio_mask].sum(axis=(1, 2), keepdims=True)
        self._cond_cache[key] = dens / np.maximum(wio_mass, 1e-12)
        return self._cond_cache[key]

    def _item_likelihood_from_dens(self, cond_dens: np.ndarray, item: DebrisItem) -> np.ndarray:
        """Compute conditional likelihood P(item | lat_0, E_WIO) across LAT_GRID."""
        # Spatial Gaussian kernel from item (lat, lon) to all grid cell centers
        cos_lat = np.cos(np.deg2rad(item.lat))
        d2 = (self.grid.cell_lat - item.lat) ** 2 + ((self.grid.cell_lon - item.lon) * cos_lat) ** 2
        k_pos = np.exp(-0.5 * d2 / (self.sigma_pos_deg ** 2))
        k_pos /= np.sum(k_pos) + 1e-12

        # Beaching-to-discovery waiting-time kernel over arrival steps k <= m_found
        m_found = item.days_since_crash / self.step_days
        k_max = min(self.max_steps, int(np.ceil(m_found)))
        k_min = max(1, int(np.floor((item.days_since_crash - self.wait_max_days) / self.step_days)))
        steps = np.arange(k_min, k_max + 1, dtype=np.int32)
        if len(steps) == 0:
            steps = np.array([min(self.max_steps, max(1, int(round(m_found))))], dtype=np.int32)
        wait_days = np.maximum(0.0, item.days_since_crash - steps * self.step_days)
        w_t = np.exp(-wait_days / self.wait_mean_days)
        w_t /= np.sum(w_t)

        # Contract over steps and cells: cond_dens[:, steps, :] -> (nlat0,)
        spatial_match = cond_dens[:, steps, :] @ k_pos
        lik = spatial_match @ w_t + self.bg_floor
        return lik

    def class_log_likelihoods(
        self,
        items: List[DebrisItem],
        class_weights: Optional[Dict[str, float]] = None,
    ) -> Dict[str, np.ndarray]:
        """Return dict class_id -> log_likelihood(LAT_GRID) for each class present in items."""
        weights = class_weights or {
            cid: spec.gdp_undrogued_weight for cid, spec in WINDAGE_CLASSES.items()
        }
        out: Dict[str, np.ndarray] = {}
        for cid in sorted({it.class_id for it in items}):
            dens = self.propagate_densities(weights[cid])
            ll = np.zeros(len(LAT_GRID), dtype=np.float64)
            for it in items:
                if it.class_id == cid:
                    ll += np.log(self._item_likelihood_from_dens(dens, it))
            out[cid] = ll
        return out
