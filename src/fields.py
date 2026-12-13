"""Raw oceanographic & meteorological field loaders and fast bilinear interpolators.

Loads:
- soda_surface_2014_2015.nc  (monthly 5m currents, Mar 2014 - Dec 2015)
- gdp_monthlymeans.nc        (climatological monthly currents, 12 months)
- gdp_variance.nc            (eddy velocity variance Up2bar, Vp2bar)
- ascat_wind_2014_2016.nc    (monthly 10m winds, Mar 2014 - Dec 2016)
"""

import hashlib
import json
import os
from dataclasses import dataclass
from typing import Dict, Tuple
import numpy as np
from scipy.io import netcdf_file


def verify_data_checksums(data_dir: str, checksums_path: str) -> Dict[str, bool]:
    """Verify SHA-256 checksums of all raw datasets."""
    with open(checksums_path, "r") as f:
        expected = json.load(f)
    results = {}
    for key, meta in expected.items():
        fpath = os.path.join(data_dir, meta["filename"])
        if not os.path.exists(fpath):
            raise FileNotFoundError(f"Missing raw data file: {fpath}")
        h = hashlib.sha256()
        with open(fpath, "rb") as bf:
            for chunk in iter(lambda: bf.read(1 << 20), b""):
                h.update(chunk)
        digest = h.hexdigest()
        if digest != meta["sha256"]:
            raise ValueError(
                f"Checksum mismatch for {meta['filename']}: got {digest}, expected {meta['sha256']}"
            )
        results[key] = True
    return results


@dataclass
class RegularGrid2D:
    """Fast vectorized bilinear interpolator on a uniform (lat, lon) grid."""

    lat: np.ndarray  # ascending, shape (nlat,)
    lon: np.ndarray  # ascending, shape (nlon,)
    data: np.ndarray  # shape (..., nlat, nlon), NaN on land
    valid_mask: np.ndarray  # bool shape (nlat, nlon)

    def __post_init__(self):
        self.lat0 = float(self.lat[0])
        self.lon0 = float(self.lon[0])
        self.dlat = float(self.lat[1] - self.lat[0])
        self.dlon = float(self.lon[1] - self.lon[0])
        self.nlat = len(self.lat)
        self.nlon = len(self.lon)
        # Replace NaNs with 0 for fast arithmetic; track valid ocean weights separately
        self._clean = np.where(np.isfinite(self.data), self.data, 0.0).astype(np.float64)
        self._mask_f = np.isfinite(self.data).astype(np.float64)

    def interp_2d(self, lat_q: np.ndarray, lon_q: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Interpolate a 2D field (nlat, nlon). Returns (values, valid_weight)."""
        fy = (lat_q - self.lat0) / self.dlat
        fx = (lon_q - self.lon0) / self.dlon
        iy0 = np.clip(np.floor(fy).astype(np.int32), 0, self.nlat - 2)
        ix0 = np.clip(np.floor(fx).astype(np.int32), 0, self.nlon - 2)
        wy = np.clip(fy - iy0, 0.0, 1.0)
        wx = np.clip(fx - ix0, 0.0, 1.0)

        w00 = (1.0 - wy) * (1.0 - wx)
        w01 = (1.0 - wy) * wx
        w10 = wy * (1.0 - wx)
        w11 = wy * wx

        c = self._clean
        m = self._mask_f
        num = (
            w00 * c[iy0, ix0]
            + w01 * c[iy0, ix0 + 1]
            + w10 * c[iy0 + 1, ix0]
            + w11 * c[iy0 + 1, ix0 + 1]
        )
        den = (
            w00 * m[iy0, ix0]
            + w01 * m[iy0, ix0 + 1]
            + w10 * m[iy0 + 1, ix0]
            + w11 * m[iy0 + 1, ix0 + 1]
        )
        val = np.where(den > 1e-6, num / np.maximum(den, 1e-6), 0.0)
        return val, den

    def interp_3d(
        self, t_idx: float, lat_q: np.ndarray, lon_q: np.ndarray, periodic_t: bool = False
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Interpolate a 3D field (nt, nlat, nlon) linearly in time and bilinearly in space."""
        nt = self._clean.shape[0]
        if periodic_t:
            t_mod = t_idx % nt
            it0 = int(np.floor(t_mod)) % nt
            it1 = (it0 + 1) % nt
            wt = t_mod - np.floor(t_mod)
        else:
            t_cl = float(np.clip(t_idx, 0.0, nt - 1.000001))
            it0 = int(np.floor(t_cl))
            it1 = min(it0 + 1, nt - 1)
            wt = t_cl - it0

        fy = (lat_q - self.lat0) / self.dlat
        fx = (lon_q - self.lon0) / self.dlon
        iy0 = np.clip(np.floor(fy).astype(np.int32), 0, self.nlat - 2)
        ix0 = np.clip(np.floor(fx).astype(np.int32), 0, self.nlon - 2)
        wy = np.clip(fy - iy0, 0.0, 1.0)
        wx = np.clip(fx - ix0, 0.0, 1.0)

        w00 = (1.0 - wy) * (1.0 - wx)
        w01 = (1.0 - wy) * wx
        w10 = wy * (1.0 - wx)
        w11 = wy * wx

        def _slice(it):
            c = self._clean[it]
            m = self._mask_f[it]
            num = (
                w00 * c[iy0, ix0]
                + w01 * c[iy0, ix0 + 1]
                + w10 * c[iy0 + 1, ix0]
                + w11 * c[iy0 + 1, ix0 + 1]
            )
            den = (
                w00 * m[iy0, ix0]
                + w01 * m[iy0, ix0 + 1]
                + w10 * m[iy0 + 1, ix0]
                + w11 * m[iy0 + 1, ix0 + 1]
            )
            return np.where(den > 1e-6, num / np.maximum(den, 1e-6), 0.0), den

        v0, d0 = _slice(it0)
        if wt < 1e-9 or it0 == it1:
            return v0, d0
        v1, d1 = _slice(it1)
        return (1.0 - wt) * v0 + wt * v1, (1.0 - wt) * d0 + wt * d1


class OceanWindFields:
    """Unified container for SODA currents, GDP climatology, GDP variance, and ASCAT winds."""

    def __init__(self, data_dir: str, use_soda: bool = True):
        self.data_dir = data_dir
        self.use_soda = use_soda

        # 1. ASCAT winds: (34, 1, 249, 461) -> (34, lat, lon)
        with netcdf_file(os.path.join(data_dir, "ascat_wind_2014_2016.nc"), "r", mmap=False) as nc:
            w_lat = nc.variables["latitude"].data.astype(np.float64)
            w_lon = nc.variables["longitude"].data.astype(np.float64)
            xw = nc.variables["x_wind"].data[:, 0, :, :].astype(np.float64)
            yw = nc.variables["y_wind"].data[:, 0, :, :].astype(np.float64)
            xw = np.where(np.abs(xw) < 100.0, xw, np.nan)
            yw = np.where(np.abs(yw) < 100.0, yw, np.nan)
        self.wind_u = RegularGrid2D(w_lat, w_lon, xw, np.isfinite(xw[0]))
        self.wind_v = RegularGrid2D(w_lat, w_lon, yw, np.isfinite(yw[0]))

        # 2. SODA 2014-2015 surface currents: (22, 1, 125, 231) -> (22, lat, lon)
        with netcdf_file(os.path.join(data_dir, "soda_surface_2014_2015.nc"), "r", mmap=False) as nc:
            s_lat = nc.variables["latitude"].data.astype(np.float64)
            s_lon = nc.variables["longitude"].data.astype(np.float64)
            su = nc.variables["u"].data[:, 0, :, :].astype(np.float64)
            sv = nc.variables["v"].data[:, 0, :, :].astype(np.float64)
            su = np.where(np.isfinite(su) & (np.abs(su) < 5.0), su, np.nan)
            sv = np.where(np.isfinite(sv) & (np.abs(sv) < 5.0), sv, np.nan)
        self.soda_u = RegularGrid2D(s_lat, s_lon, su, np.isfinite(su[0]))
        self.soda_v = RegularGrid2D(s_lat, s_lon, sv, np.isfinite(sv[0]))

        # 3. GDP monthly climatology: (12, 461, 249) = (month, lon, lat) -> transpose to (12, lat, lon)
        with netcdf_file(os.path.join(data_dir, "gdp_monthlymeans.nc"), "r", mmap=False) as nc:
            g_lat = nc.variables["latitude"].data.astype(np.float64)
            g_lon = nc.variables["longitude"].data.astype(np.float64)
            gu = np.transpose(nc.variables["U"].data.astype(np.float64), (0, 2, 1))
            gv = np.transpose(nc.variables["V"].data.astype(np.float64), (0, 2, 1))
            gu = np.where(np.isfinite(gu) & (np.abs(gu) < 5.0), gu, np.nan)
            gv = np.where(np.isfinite(gv) & (np.abs(gv) < 5.0), gv, np.nan)
        # Ocean mask from GDP climatology (average valid across months)
        ocean_mask = np.mean(np.isfinite(gu), axis=0) > 0.5
        self.gdp_u = RegularGrid2D(g_lat, g_lon, gu, ocean_mask)
        self.gdp_v = RegularGrid2D(g_lat, g_lon, gv, ocean_mask)
        self.ocean_mask_grid = RegularGrid2D(g_lat, g_lon, ocean_mask.astype(np.float64), ocean_mask)

        # 4. GDP eddy velocity variance: (461, 249) = (lon, lat) -> transpose to (lat, lon)
        with netcdf_file(os.path.join(data_dir, "gdp_variance.nc"), "r", mmap=False) as nc:
            v_lat = nc.variables["latitude"].data.astype(np.float64)
            v_lon = nc.variables["longitude"].data.astype(np.float64)
            up2 = np.transpose(nc.variables["Up2bar"].data.astype(np.float64), (1, 0))
            vp2 = np.transpose(nc.variables["Vp2bar"].data.astype(np.float64), (1, 0))
            up2 = np.where(np.isfinite(up2) & (up2 > 0) & (up2 < 1.0), up2, np.nan)
            vp2 = np.where(np.isfinite(vp2) & (vp2 > 0) & (vp2 < 1.0), vp2, np.nan)
        self.var_u = RegularGrid2D(v_lat, v_lon, up2, np.isfinite(up2))
        self.var_v = RegularGrid2D(v_lat, v_lon, vp2, np.isfinite(vp2))

    def current_uv(self, day_since_crash: float, lat: np.ndarray, lon: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (u_curr, v_curr, ocean_frac) in m/s at day_since_crash (0 = 2014-03-08)."""
        # Month index from 2014-03-16 (day 8): 1 month ~ 30.4375 days
        m_from_mar2014 = (day_since_crash - 8.0) / 30.4375
        # Climatological month index (0=Jan, 2=Mar, ..., 11=Dec)
        clim_month = (2.0 + m_from_mar2014) % 12.0

        gu, gden = self.gdp_u.interp_3d(clim_month, lat, lon, periodic_t=True)
        gv, _ = self.gdp_v.interp_3d(clim_month, lat, lon, periodic_t=True)

        if not self.use_soda or m_from_mar2014 >= 21.0:
            return gu, gv, gden

        su, sden = self.soda_u.interp_3d(max(0.0, m_from_mar2014), lat, lon, periodic_t=False)
        sv, _ = self.soda_v.interp_3d(max(0.0, m_from_mar2014), lat, lon, periodic_t=False)
        # Smooth 1-month blend between SODA and GDP at months 20..21 to avoid step jump
        if m_from_mar2014 > 20.0:
            beta = float(m_from_mar2014 - 20.0)  # 0 -> 1
            u = (1.0 - beta) * su + beta * gu
            v = (1.0 - beta) * sv + beta * gv
        else:
            u = np.where(sden > 0.25, su, gu)
            v = np.where(sden > 0.25, sv, gv)
        return u, v, gden

    def wind_uv(self, day_since_crash: float, lat: np.ndarray, lon: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Return (w_u, w_v) 10m wind in m/s from ASCAT 2014-2016."""
        m_idx = (day_since_crash - 8.0) / 30.4375
        wu, _ = self.wind_u.interp_3d(m_idx, lat, lon, periodic_t=False)
        wv, _ = self.wind_v.interp_3d(m_idx, lat, lon, periodic_t=False)
        return wu, wv

    def ocean_fraction(self, lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
        """Return interpolated ocean fraction in [0, 1] (0 = land, 1 = open ocean)."""
        val, _ = self.ocean_mask_grid.interp_2d(lat, lon)
        return val

    def eddy_sigma(self, lat: np.ndarray, lon: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Return 1-sigma eddy velocity (sigma_u, sigma_v) in m/s from GDP variance."""
        up2, den_u = self.var_u.interp_2d(lat, lon)
        vp2, den_v = self.var_v.interp_2d(lat, lon)
        # Fallback to basin median (0.04 m^2/s^2 -> 0.20 m/s) if coastal cell missing
        su = np.sqrt(np.clip(np.where(den_u > 0.1, up2, 0.04), 0.0025, 0.36))
        sv = np.sqrt(np.clip(np.where(den_v > 0.1, vp2, 0.04), 0.0025, 0.36))
        return su, sv
