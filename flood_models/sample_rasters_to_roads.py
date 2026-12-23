# ================================================================
#  FLOOD HAZARD PIPELINE  v4  —  With Rainfall Integration
# ================================================================

import geopandas as gpd
import rasterio
import numpy as np
import pandas as pd
import os
from pyproj import Transformer

# ── PATHS ─────────────────────────────────────────────────────
INPUT_GPKG    = "chennai_roads_final_noflood.gpkg"
ELEVATION_TIF = "output_SRTMGL1.tif"
OUTPUT_GPKG   = "chennai_roads_final_hazard_v4.gpkg"
OUTPUT_CSV    = "chennai_roads_final_hazard_v4.csv"

# ── CYCLONES ─────────────────────────────────────────────────
CYCLONES = {
    "nivar":    {"extent": "flood_nivar_2020_SAR.tif",         "depth": "Chennai_FloodDepth_Nivar.tif"},
    "vardah":   {"extent": "flood_vardah_2016_SAR.tif",        "depth": "Chennai_FloodDepth_Vardah.tif"},
    "mandous":  {"extent": "flood_mandous_2022_SAR.tif",       "depth": "Chennai_FloodDepth_Mandous.tif"},
    "michaung": {"extent": "Chennai_FloodExtent_Michaung.tif", "depth": "Chennai_FloodDepth_Michaung.tif"},
}

# ── RAINFALL ─────────────────────────────────────────────────
RAINFALL = {
    "nivar":    "Chennai_RainIntensity_Nivar.tif",
    "vardah":   "Chennai_RainIntensity_Vardah.tif",
    "mandous":  "Chennai_RainIntensity_Mandous.tif",
    "michaung": "Chennai_RainIntensity_Michaung.tif",
}

MAX_FLOOD_DEPTH  = 3.5
SAMPLE_SPACING_M = 30
LOW_LYING_THRESH = 5.0

# ── HELPERS ──────────────────────────────────────────────────
def sample_along_line(geom, spacing_m):
    if geom is None or geom.is_empty:
        return [(0.0, 0.0)]
    if geom.geom_type in ("LineString", "MultiLineString"):
        length = geom.length
        if length == 0:
            return [(geom.centroid.x, geom.centroid.y)]
        distances = list(np.arange(0, length, spacing_m)) + [length]
        return [(geom.interpolate(d).x, geom.interpolate(d).y) for d in distances]
    c = geom.centroid
    return [(c.x, c.y)]


def aggregate_samples(raw_vals, nodata_val=None):
    vals = [float(v) for v in raw_vals
            if v is not None
            and (nodata_val is None or v != nodata_val)
            and not np.isnan(float(v))
            and float(v) >= 0]
    if not vals:
        return 0.0, 0.0
    return float(np.mean(vals)), float(np.max(vals))


# ── MAIN ─────────────────────────────────────────────────────
def main():

    print("\n[1] Loading roads...")
    roads = gpd.read_file(INPUT_GPKG)

    # ── CRS BASE ─────────────────────────────────────────────
    with rasterio.open(list(CYCLONES.values())[0]['extent']) as src:
        base_crs = src.crs

    roads_base = roads.to_crs(base_crs)

    # ── SAMPLE POINTS ────────────────────────────────────────
    print("\n[2] Generating sample points...")
    roads_utm = roads_base.to_crs("EPSG:32644")

    sample_pts_utm = [
        sample_along_line(geom, SAMPLE_SPACING_M)
        for geom in roads_utm.geometry
    ]

    transformer = Transformer.from_crs("EPSG:32644", base_crs, always_xy=True)

    sample_pts_base = [
        [transformer.transform(x, y) for x, y in seg]
        for seg in sample_pts_utm
    ]

    # ── ELEVATION ────────────────────────────────────────────
    print("\n[3] Elevation...")
    if os.path.exists(ELEVATION_TIF):
        with rasterio.open(ELEVATION_TIF) as src:
            nodata = src.nodata

            elev_means = []
            for seg in sample_pts_base:
                vals = [v[0] for v in src.sample(seg)]
                m, _ = aggregate_samples(vals, nodata)
                elev_means.append(m)

        roads['mean_elevation'] = elev_means
        roads['is_low_lying'] = (roads['mean_elevation'] < LOW_LYING_THRESH).astype(int)
    else:
        roads['mean_elevation'] = 0
        roads['is_low_lying'] = 0

    # ── RAINFALL ─────────────────────────────────────────────
    print("\n[4] Rainfall sampling...")

    for cyclone, path in RAINFALL.items():

        mean_col = f"rain_mean_{cyclone}"
        max_col  = f"rain_max_{cyclone}"

        means, maxs = [], []

        if os.path.exists(path):
            with rasterio.open(path) as src:
                nodata = src.nodata

                if src.crs != base_crs:
                    t = Transformer.from_crs(base_crs, src.crs, always_xy=True)
                    pts = [[t.transform(x, y) for x, y in seg] for seg in sample_pts_base]
                else:
                    pts = sample_pts_base

                for seg in pts:
                    vals = [v[0] for v in src.sample(seg)]
                    m, mx = aggregate_samples(vals, nodata)
                    means.append(m)
                    maxs.append(mx)
        else:
            means = [0]*len(roads)
            maxs  = [0]*len(roads)

        roads[mean_col] = means
        roads[max_col]  = maxs

    # ── FLOOD ────────────────────────────────────────────────
    print("\n[5] Flood sampling...")

    extent_cols = []
    depth_cols  = []

    for cyclone, files in CYCLONES.items():

        ext_col = f"flooded_{cyclone}"
        dep_col = f"depth_{cyclone}"

        ext_vals = []
        dep_vals = []

        # extent
        with rasterio.open(files['extent']) as src:
            for seg in sample_pts_base:
                raw = [v[0] for v in src.sample(seg)]
                ext_vals.append(1 if any(v > 0 for v in raw) else 0)

        # depth
        with rasterio.open(files['depth']) as src:
            for seg in sample_pts_base:
                raw = [v[0] for v in src.sample(seg)]
                _, mx = aggregate_samples(raw)
                dep_vals.append(min(mx, MAX_FLOOD_DEPTH))

        roads[ext_col] = ext_vals
        roads[dep_col] = dep_vals

        extent_cols.append(ext_col)
        depth_cols.append(dep_col)

    # ── IMPACT SCORE (WITH RAINFALL) ──────────────────────────
    print("\n[6] Impact score...")

    rain_cols = [f"rain_max_{c}" for c in CYCLONES.keys()]

    roads['flood_event_count'] = roads[extent_cols].sum(axis=1)

    roads['cumulative_impact_score'] = (
        (roads[depth_cols] ** 2).sum(axis=1)
        + 0.3 * roads[rain_cols].sum(axis=1)
    ) * np.log1p(roads['flood_event_count'])

    # ── DEPTH CATEGORY ───────────────────────────────────────
    worst = roads[depth_cols].max(axis=1)

    def cat(v):
        if v >= 1.5: return "deep"
        if v >= 0.5: return "moderate"
        if v > 0: return "shallow"
        return "none"

    roads['worst_depth_cat'] = worst.map(cat)

    # ── RISK ─────────────────────────────────────────────────
    print("\n[7] Risk classification...")

    def classify(r):
        if r['cumulative_impact_score'] >= 4 or r['worst_depth_cat']=="deep":
            return "critical"
        elif r['cumulative_impact_score'] >= 1:
            return "high"
        elif r['cumulative_impact_score'] > 0:
            return "moderate"
        return "safe"

    roads['hazard_status'] = roads.apply(classify, axis=1)

    # ── RAIN SUMMARY ─────────────────────────────────────────
    roads['rain_total']   = roads[rain_cols].sum(axis=1)
    roads['rain_max_all'] = roads[rain_cols].max(axis=1)

    # ── EXPORT ───────────────────────────────────────────────
    print("\n[8] Saving...")
    roads.to_file(OUTPUT_GPKG, driver="GPKG")
    roads.drop(columns='geometry').to_csv(OUTPUT_CSV, index=False)

    print("\n✓ DONE")


if __name__ == "__main__":
    main()
