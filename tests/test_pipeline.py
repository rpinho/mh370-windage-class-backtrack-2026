"""Permanent pytest regression tests for MH370 windage-class backtrack pipeline."""

import os
import numpy as np
import pytest

from src.catalog import (
    CLASS_ORDER,
    LAT_GRID,
    WINDAGE_CLASSES,
    arc7_lon,
    get_official_mh370_catalog,
)
from src.fields import OceanWindFields, verify_data_checksums
from src.model_a_gdp import ModelAGDP
from src.model_b_physics import rotate_wind_left
from src.model_c_hierarchy import evaluate_multiclass_consensus
from src.unblind import require_freeze_file

DATA_DIR = os.environ.get("MH370_DATA_DIR", "data")
CHECKSUMS = os.environ.get("MH370_CHECKSUMS", "data_checksums.json")


def test_arc7_geometry_matches_atsb():
    """Regression test: geocentric central angle vs elevation angle bug."""
    assert abs(arc7_lon(-35.6) - 92.80) < 0.15
    assert abs(arc7_lon(-34.7) - 94.00) < 0.15
    assert abs(arc7_lon(-30.0) - 99.02) < 0.15
    assert abs(arc7_lon(-25.0) - 102.80) < 0.15
    # Longitude must monotonically decrease as latitude goes further south (-20 -> -40)
    lons = arc7_lon(LAT_GRID)
    assert np.all(np.diff(lons) > 0)  # LAT_GRID goes -40 -> -20, so lon increases


def test_rotate_wind_left_cardinals():
    """Verify CCW (+theta) = left of wind in Southern Hemisphere (u=East, v=North)."""
    # Due East wind (+1, 0) rotated +20 deg left -> East + North (u>0, v>0)
    u, v = rotate_wind_left(np.array([1.0]), np.array([0.0]), np.array([20.0]))
    assert np.isclose(u[0], np.cos(np.deg2rad(20.0)))
    assert np.isclose(v[0], np.sin(np.deg2rad(20.0)))
    assert v[0] > 0.0

    # Due West wind (-1, 0) rotated +20 deg left -> West + South (u<0, v<0)
    u, v = rotate_wind_left(np.array([-1.0]), np.array([0.0]), np.array([20.0]))
    assert u[0] < 0.0 and v[0] < 0.0

    # Norm preservation for arbitrary wind vector
    wu = np.array([3.5, -7.2, 0.4])
    wv = np.array([-4.1, 2.8, 9.1])
    ru, rv = rotate_wind_left(wu, wv, np.array([20.0, -15.0, 35.0]))
    assert np.allclose(np.hypot(ru, rv), np.hypot(wu, wv), atol=1e-12)


def test_catalog_class_integrity():
    items = get_official_mh370_catalog()
    assert len(items) == 12
    counts = {c: 0 for c in CLASS_ORDER}
    for it in items:
        assert it.class_id in WINDAGE_CLASSES
        assert 400 <= it.days_since_crash <= 920
        assert -38.0 <= it.lat <= -3.0
        assert 20.0 <= it.lon <= 66.0
        counts[it.class_id] += 1
    assert counts["C1_AIRFOIL"] == 2
    assert counts["C2_FLAT_PANEL"] == 6
    assert counts["C3_CURVED_INTERIOR"] == 4


def test_model_c_bayes_factor_identities():
    """Verify Model C favors H0 on agreeing posteriors and H1 on divergent posteriors."""
    # Case 1: All 3 classes sharply agree at -34 deg
    ll_agree = {
        c: -0.5 * ((LAT_GRID - (-34.0)) / 1.5) ** 2 for c in CLASS_ORDER
    }
    res_agree = evaluate_multiclass_consensus(ll_agree)
    assert res_agree.ln_BF01_hier > 1.5
    assert res_agree.ln_BF01_ind > 2.5
    assert res_agree.cochran_Q < 1e-6
    assert res_agree.spread_deg < 1e-6
    assert np.isclose(res_agree.mean_bhattacharyya, 1.0, atol=1e-6)
    assert abs(res_agree.combined_mean_lat - (-34.0)) < 0.1

    # Case 2: Classes sharply disagree (-38, -30, -22)
    ll_div = {
        "C1_AIRFOIL": -0.5 * ((LAT_GRID - (-38.0)) / 1.5) ** 2,
        "C2_FLAT_PANEL": -0.5 * ((LAT_GRID - (-30.0)) / 1.5) ** 2,
        "C3_CURVED_INTERIOR": -0.5 * ((LAT_GRID - (-22.0)) / 1.5) ** 2,
    }
    res_div = evaluate_multiclass_consensus(ll_div)
    assert res_div.ln_BF01_hier < -5.0
    assert res_div.ln_BF01_ind < -10.0
    assert res_div.cochran_Q > 20.0
    assert res_div.spread_deg > 12.0
    assert res_div.mean_bhattacharyya < 0.15


@pytest.mark.skipif(not os.path.exists(DATA_DIR), reason="Raw data directory not present")
def test_netcdf_axis_orientation_and_checksums():
    """Regression test: verify transposed GDP (lon, lat) axes & physical ocean circulation."""
    res = verify_data_checksums(DATA_DIR, CHECKSUMS)
    assert all(res.values())

    fields = OceanWindFields(DATA_DIR, use_soda=True)
    # Central Indian Ocean (-25, 80) must be ocean; Madagascar interior (-20, 46.5) must be land
    oc_ocean = fields.ocean_fraction(np.array([-25.0]), np.array([80.0]))
    oc_land = fields.ocean_fraction(np.array([-20.0]), np.array([46.5]))
    assert oc_ocean[0] > 0.9
    assert oc_land[0] < 0.1

    # Physical circulation sanity check:
    # South Equatorial Current (-15S, 75E) flows WESTWARD (u < 0)
    u_sec, _, _ = fields.current_uv(100.0, np.array([-15.0]), np.array([75.0]))
    assert u_sec[0] < -0.05
    # Antarctic Circumpolar Current zonal band (-45S, 50..100E) flows EASTWARD on average (u > 0.10 m/s)
    lons_acc = np.linspace(50.0, 100.0, 21)
    u_acc, _, _ = fields.current_uv(100.0, np.full_like(lons_acc, -45.0), lons_acc)
    assert np.mean(u_acc) > 0.10


@pytest.mark.skipif(not os.path.exists(DATA_DIR), reason="Raw data directory not present")
def test_model_a_row_stochastic():
    """Verify empirical GDP Markov transition matrices are valid row-stochastic operators."""
    ma = ModelAGDP(os.path.join(DATA_DIR, "gdp_tracks_io_2005_2024.npz"))
    assert np.all(ma.P_drog >= -1e-12)
    assert np.all(ma.P_undrog >= -1e-12)
    assert np.allclose(ma.P_drog.sum(axis=1), 1.0, atol=1e-10)
    assert np.allclose(ma.P_undrog.sum(axis=1), 1.0, atol=1e-10)
    assert ma.diagnostics["n_drog_pairs"] > 5000
    assert ma.diagnostics["n_undrog_pairs"] > 10000
    # Verify propagated conditional WIO density cube is finite and unbiased across LAT_GRID
    dens = ma.propagate_densities(0.5)
    assert np.all(np.isfinite(dens))
    wio_sums = dens[:, 10:, :][:, :, ma.wio_mask].sum(axis=(1, 2))
    assert np.allclose(wio_sums, 1.0, atol=1e-9)


def test_unblind_requires_freeze_guard(tmp_path):
    """Hard guardrail: unblinding must raise RuntimeError if FREEZE.md is missing."""
    missing = str(tmp_path / "NO_FREEZE.md")
    with pytest.raises(RuntimeError, match="BLINDING GUARDRAIL"):
        require_freeze_file(missing)
