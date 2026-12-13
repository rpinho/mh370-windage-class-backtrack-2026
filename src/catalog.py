"""Official MH370 7th-arc geometry and physical windage-class debris catalog.

All debris classifications are assigned strictly a priori from documented
physical geometry, thickness, curvature, and buoyancy (ATSB 2017; Malaysian MOT
Safety Investigation Report 2018; CSIRO Griffin et al. 2017).
"""

from dataclasses import dataclass
from datetime import date
from typing import Dict, List, Tuple
import numpy as np

CRASH_DATE = date(2014, 3, 8)

# Candidate 7th-arc start latitude grid (degrees North, negative = South)
LAT_GRID = np.arange(-40.0, -19.5, 1.0, dtype=np.float64)  # 21 points: -40 .. -20

# Inmarsat-3F1 subsatellite point at 00:19 UTC, 8 March 2014
INMARSAT_SUBSAT_LAT = 1.64   # deg N
INMARSAT_SUBSAT_LON = 64.53  # deg E
ARC7_CENTRAL_ANGLE_DEG = 45.64  # geocentric central angle matching ATSB 7th arc (35.6S, 92.8E)


def arc7_lon(lat_deg):
    """Return eastern-hemisphere 7th-arc longitude (deg E) for given latitude(s) (deg N)."""
    lat_arr = np.asarray(lat_deg, dtype=np.float64)
    psi = np.deg2rad(ARC7_CENTRAL_ANGLE_DEG)
    phi_s = np.deg2rad(INMARSAT_SUBSAT_LAT)
    phi = np.deg2rad(lat_arr)
    cos_dlon = (np.cos(psi) - np.sin(phi_s) * np.sin(phi)) / (np.cos(phi_s) * np.cos(phi))
    if np.any(np.abs(cos_dlon) > 1.0):
        raise ValueError(f"Latitude(s) outside 7th-arc spherical range: {lat_deg}")
    lon = INMARSAT_SUBSAT_LON + np.rad2deg(np.arccos(cos_dlon))
    return float(lon) if np.ndim(lat_deg) == 0 else lon


def arc7_waypoints(lats: np.ndarray = LAT_GRID) -> np.ndarray:
    """Return array of shape (len(lats), 2) with columns [lat, lon] along 7th arc."""
    return np.column_stack([lats, arc7_lon(lats)])


@dataclass(frozen=True)
class WindageClassSpec:
    class_id: str
    name: str
    description: str
    # Model A: empirical NOAA GDP undrogued mixture weight w_c in [0, 1]
    gdp_undrogued_weight: float
    # Model B: physical Stokes + leeway speed fraction of U10 (dimensionless)
    windage_alpha: float
    # Model B: leeway angle in degrees (+ = left of wind in Southern Hemisphere)
    leeway_angle_deg: float
    # Model B: per-particle leeway angle scatter (1-sigma, degrees)
    leeway_scatter_deg: float


WINDAGE_CLASSES: Dict[str, WindageClassSpec] = {
    "C1_AIRFOIL": WindageClassSpec(
        class_id="C1_AIRFOIL",
        name="Thick Cambered Wing Control Surfaces (Airfoil/Hydrofoil)",
        description=(
            "Thick (~15-30 cm) cambered honeycomb-core wing control surfaces "
            "(flaperon, outboard flap). High freeboard + asymmetric airfoil "
            "profile calibrated to CSIRO Griffin et al. (2017) sea trials: "
            "~20 deg left-of-wind leeway + Stokes/windage ~2.2% U10."
        ),
        gdp_undrogued_weight=1.00,
        windage_alpha=0.022,
        leeway_angle_deg=20.0,
        leeway_scatter_deg=5.0,
    ),
    "C2_FLAT_PANEL": WindageClassSpec(
        class_id="C2_FLAT_PANEL",
        name="Thin Flat Honeycomb Composite Panels",
        description=(
            "Thin (~1-3 cm) flat carbon/fiberglass honeycomb exterior skin and "
            "stabilizer/fairing panels. Float nearly flush with surface; low "
            "freeboard, minimal sail area, symmetric (0 deg) leeway."
        ),
        gdp_undrogued_weight=0.25,
        windage_alpha=0.008,
        leeway_angle_deg=0.0,
        leeway_scatter_deg=4.0,
    ),
    "C3_CURVED_INTERIOR": WindageClassSpec(
        class_id="C3_CURVED_INTERIOR",
        name="Curved Engine Cowling & Buoyant Cabin Interior Fragments",
        description=(
            "Curved/contoured Rolls-Royce engine nacelle/cowling segments and "
            "thick buoyant decorative laminate cabin interior bulkhead panels. "
            "Moderate freeboard and bluff-body drag, symmetric mean leeway."
        ),
        gdp_undrogued_weight=0.70,
        windage_alpha=0.015,
        leeway_angle_deg=0.0,
        leeway_scatter_deg=8.0,
    ),
}

CLASS_ORDER: Tuple[str, str, str] = (
    "C1_AIRFOIL",
    "C2_FLAT_PANEL",
    "C3_CURVED_INTERIOR",
)


@dataclass(frozen=True)
class DebrisItem:
    item_id: str
    class_id: str
    location: str
    found_date: str  # YYYY-MM-DD
    days_since_crash: int
    lat: float
    lon: float
    status: str
    physical_notes: str


def _days(d_str: str) -> int:
    y, m, d = (int(x) for x in d_str.split("-"))
    return (date(y, m, d) - CRASH_DATE).days


def get_official_mh370_catalog() -> List[DebrisItem]:
    """Return the 12 official confirmed / almost-certain MH370 debris items (2015-2016)."""
    raw = [
        # --- Class 1: Thick cambered wing control surfaces (airfoils) ---
        (
            "REU_FLAPERON",
            "C1_AIRFOIL",
            "Saint-Andre, Reunion Island",
            "2015-07-29",
            -20.92,
            55.66,
            "Confirmed",
            "Right wing flaperon (~2.0m x 0.8m x 0.25m thick cambered airfoil).",
        ),
        (
            "PEMBA_OUTBOARD_FLAP",
            "C1_AIRFOIL",
            "Kojani, Pemba Island, Tanzania",
            "2016-06-20",
            -5.25,
            39.83,
            "Confirmed",
            "Right outboard wing flap (~2.0m x 1.0m x 0.25m thick airfoil section).",
        ),
        # --- Class 2: Thin flat honeycomb composite panels ---
        (
            "MOZ_FLAP_FAIRING",
            "C2_FLAT_PANEL",
            "Linga Linga / Inhambane, Mozambique",
            "2015-12-27",
            -23.72,
            35.40,
            "Almost certain",
            "Right flap track fairing segment ('NO STEP', thin composite panel).",
        ),
        (
            "MOZ_HORIZ_STAB",
            "C2_FLAT_PANEL",
            "Vilankulo (Paluma), Mozambique",
            "2016-02-27",
            -22.00,
            35.33,
            "Almost certain",
            "Right horizontal stabilizer panel ('NO STEP', thin flat honeycomb).",
        ),
        (
            "MAU_ILOT_BERNACHE",
            "C2_FLAT_PANEL",
            "Ilot Bernache, Mauritius",
            "2016-05-10",
            -20.04,
            57.69,
            "Confirmed",
            "Thin composite wing/flap skin panel segment.",
        ),
        (
            "MAD_SAINTE_MARIE",
            "C2_FLAT_PANEL",
            "Ile Sainte-Marie, Madagascar",
            "2016-06-06",
            -16.90,
            49.90,
            "Almost certain",
            "Thin flat wing-to-body/fairing honeycomb composite panel.",
        ),
        (
            "MAD_ANTSIRAKA",
            "C2_FLAT_PANEL",
            "Antsiraka, Madagascar",
            "2016-06-12",
            -15.50,
            50.45,
            "Almost certain",
            "Thin flat stabilizer/fairing composite panel.",
        ),
        (
            "ZAF_EAST_LONDON",
            "C2_FLAT_PANEL",
            "East London / Eastern Cape, South Africa",
            "2016-08-25",
            -33.02,
            27.91,
            "Almost certain",
            "Thin composite wing/fairing skin panel fragment.",
        ),
        # --- Class 3: Curved engine cowling & buoyant cabin interior fragments ---
        (
            "ZAF_MOSSEL_COWLING",
            "C3_CURVED_INTERIOR",
            "Mossel Bay, South Africa",
            "2016-03-22",
            -34.18,
            22.15,
            "Almost certain",
            "Curved Rolls-Royce engine cowling/nacelle segment (~70x60 cm).",
        ),
        (
            "ROD_CABIN_BULKHEAD",
            "C3_CURVED_INTERIOR",
            "Mourouk, Rodrigues Island, Mauritius",
            "2016-03-30",
            -19.72,
            63.42,
            "Almost certain",
            "Thick buoyant cabin interior laminate closet bulkhead panel (Door R1).",
        ),
        (
            "MAU_RIAMBEL_INTERIOR",
            "C3_CURVED_INTERIOR",
            "Riambel, Mauritius",
            "2016-05-12",
            -20.51,
            57.47,
            "Almost certain",
            "Curved/boxy fairing and interior composite fragment.",
        ),
        (
            "ZAF_KNYSNA_COWLING",
            "C3_CURVED_INTERIOR",
            "Knysna / Mossel Bay coast, South Africa",
            "2016-05-24",
            -34.05,
            23.05,
            "Almost certain",
            "Curved engine cowling/fairing fragment with acoustic lining.",
        ),
    ]
    items = []
    for iid, cid, loc, fdate, lat, lon, status, notes in raw:
        assert cid in WINDAGE_CLASSES
        items.append(
            DebrisItem(
                item_id=iid,
                class_id=cid,
                location=loc,
                found_date=fdate,
                days_since_crash=_days(fdate),
                lat=lat,
                lon=lon,
                status=status,
                physical_notes=notes,
            )
        )
    return items
