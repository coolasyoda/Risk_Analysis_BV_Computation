import os
import csv
import numpy as np
import rasterio
from rasterio.enums import Resampling
import numba as nb

# ============================================================
# SETTINGS
# ============================================================

INPUT_TIF = "Maps/maps_to_save/Mexico_Corn_August_2019_Landsat8_Precipitation.tif"
OUTPUT_DIR = "Maps/Bivariate_Morans_I"

# DO NOT MODIFY FOR 2 SEPERATE FILES! This is a great way to ensure the dimensions and alignment of the bands are consistent.
# Band 1 = NDVI, Band 2 = LST
# Band 1 = Tmax, Band 2 = Precipitation

BAND_X = 2  
BAND_Y = 1 

AGGREGATION_FACTOR = 1 # Higher is faster but lower resolution
N_PERMUTATIONS = 199
RANDOM_SEED = 42
ALPHA = 0.05

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ============================================================
# READ & RESAMPLE SELECTED BANDS DIRECTLY
# ============================================================

with rasterio.open(INPUT_TIF) as src:
    if max(BAND_X, BAND_Y) > src.count or min(BAND_X, BAND_Y) < 1:
        raise ValueError(
            f"Requested bands ({BAND_X}, {BAND_Y}) are out of range. "
            f"The image contains {src.count} bands."
        )

    out_h = max(1, src.height // AGGREGATION_FACTOR)
    out_w = max(1, src.width // AGGREGATION_FACTOR)

    out_transform = src.transform * rasterio.Affine.scale(
        src.width / out_w,
        src.height / out_h
    )

    base_profile = src.profile.copy()

    # Read Band X (LST)
    x_raw = src.read(
        BAND_X,
        out_shape=(out_h, out_w),
        masked=True,
        resampling=Resampling.average
    ).astype(np.float32)

    # Read Band Y (NDVI)
    y_raw = src.read(
        BAND_Y,
        out_shape=(out_h, out_w),
        masked=True,
        resampling=Resampling.average
    ).astype(np.float32)

# Build valid mask across both selected bands
valid_mask = (
    ~np.ma.getmaskarray(x_raw) & ~np.ma.getmaskarray(y_raw) &
    np.isfinite(x_raw.data) & np.isfinite(y_raw.data)
)

x_vals = x_raw.data[valid_mask]
y_vals = y_raw.data[valid_mask]

# Standardize values (Z-scores) over valid pixels
zx_grid = np.zeros(valid_mask.shape, dtype=np.float32)
zy_grid = np.zeros(valid_mask.shape, dtype=np.float32)

zx_grid[valid_mask] = ((x_vals - x_vals.mean()) / x_vals.std()).astype(np.float32)
zy_grid[valid_mask] = ((y_vals - y_vals.mean()) / y_vals.std()).astype(np.float32)

valid_rows, valid_cols = np.where(valid_mask)
n_valid = len(valid_rows)
print(f"Computing Bivariate Moran's I for {n_valid:,} cells...")

NEIGHBORS = np.array([
    [-1, -1], [-1,  0], [-1,  1],
    [ 0, -1],           [ 0,  1],
    [ 1, -1], [ 1,  0], [ 1,  1]
], dtype=np.int32)

# ============================================================
# NUMBA PARALLEL ENGINE
# ============================================================
@nb.njit(parallel=True, fastmath=True)
def run_bivariate_moran(zx, zy, valid, rows, cols, offsets, n_perms, seed):
    np.random.seed(seed)
    h, w = zx.shape
    n = len(rows)

    lag_y = np.zeros(n, dtype=np.float32)
    n_count = np.zeros(n, dtype=np.int32)

    for i in nb.prange(n):
        r = rows[i]
        c = cols[i]
        s = 0.0
        k = 0
        for off in range(8):
            nr = r + offsets[off, 0]
            nc = c + offsets[off, 1]
            if 0 <= nr < h and 0 <= nc < w:
                if valid[nr, nc]:
                    s += zy[nr, nc]
                    k += 1
        n_count[i] = k
        if k > 0:
            lag_y[i] = s / k

    obs_I = np.zeros(n, dtype=np.float32)
    for i in nb.prange(n):
        if n_count[i] > 0:
            obs_I[i] = zx[rows[i], cols[i]] * lag_y[i]

    extreme_count = np.zeros(n, dtype=np.int32)
    zy_flat = np.empty(n, dtype=np.float32)
    for i in range(n):
        zy_flat[i] = zy[rows[i], cols[i]]

    for _ in range(n_perms):
        perm_vals = np.random.permutation(zy_flat)
        perm_grid = np.zeros((h, w), dtype=np.float32)
        for i in range(n):
            perm_grid[rows[i], cols[i]] = perm_vals[i]

        for i in nb.prange(n):
            if n_count[i] == 0:
                continue
            r = rows[i]
            c = cols[i]
            s = 0.0
            for off in range(8):
                nr = r + offsets[off, 0]
                nc = c + offsets[off, 1]
                if 0 <= nr < h and 0 <= nc < w:
                    if valid[nr, nc]:
                        s += perm_grid[nr, nc]
            sim_I = zx[r, c] * (s / n_count[i])
            if np.abs(sim_I) >= np.abs(obs_I[i]):
                extreme_count[i] += 1

    p_vals = (extreme_count + 1.0) / (n_perms + 1.0)
    return obs_I, lag_y, p_vals, n_count

obs_I, lag_y, p_vals, n_count = run_bivariate_moran(
    zx_grid, zy_grid, valid_mask, valid_rows, valid_cols, NEIGHBORS, N_PERMUTATIONS, RANDOM_SEED
)

# ============================================================
# CLASSIFY CLUSTERS & PREPARE RASTERS
# ============================================================
cluster_grid = np.zeros(valid_mask.shape, dtype=np.uint8)
cluster_grid[valid_mask] = 1  # 1: Not significant

p_values_grid = np.full(valid_mask.shape, -9999.0, dtype=np.float32)
for idx in range(n_valid):
    r = valid_rows[idx]
    c = valid_cols[idx]
    p_values_grid[r, c] = p_vals[idx]

sig = (p_vals < ALPHA) & (n_count > 0)

for idx in range(n_valid):
    if not sig[idx]:
        continue
    r = valid_rows[idx]
    c = valid_cols[idx]

    high_x = zx_grid[r, c] > 0
    high_lag = lag_y[idx] > 0

    if high_x and high_lag:
        cluster_grid[r, c] = 2    # High-High (High LST surrounded by High NDVI)
    elif high_x and not high_lag:
        cluster_grid[r, c] = 3    # High-Low  (High LST surrounded by Low NDVI)
    elif not high_x and high_lag:
        cluster_grid[r, c] = 4    # Low-High  (Low LST surrounded by High NDVI)
    else:
        cluster_grid[r, c] = 5    # Low-Low   (Low LST surrounded by Low NDVI)

# ============================================================
# CALCULATE & SAVE CELL COUNTS
# ============================================================
category_definitions = [
    (1, "Not Significant"),
    (2, "High-High"),
    (3, "High-Low"),
    (4, "Low-High"),
    (5, "Low-Low"),
]

counts = {}
for code, name in category_definitions:
    counts[name] = int(np.sum(cluster_grid == code))

csv_filename = f"Local_Bivariate_Moran_B{BAND_X}_B{BAND_Y}_Counts.csv"
csv_path = os.path.join(OUTPUT_DIR, csv_filename)

with open(csv_path, mode="w", newline="") as csvfile:
    writer = csv.writer(csvfile)
    writer.writerow(["Code", "Category", "Cell_Count", "Percentage_Valid"])
    for code, name in category_definitions:
        pct = (counts[name] / n_valid * 100) if n_valid > 0 else 0
        writer.writerow([code, name, counts[name], f"{pct:.2f}%"])

print("\nCluster Distribution:")
for code, name in category_definitions:
    pct = (counts[name] / n_valid * 100) if n_valid > 0 else 0
    print(f"  [{code}] {name:<17}: {counts[name]:>8,} ({pct:>6.2f}%)")

# ============================================================
# EXPORT GEOTIFFS
# ============================================================
out_profile = base_profile.copy()
out_profile.update(
    driver="GTiff",
    height=out_h,
    width=out_w,
    transform=out_transform,
    count=1,
    compress="lzw",
    dtype="uint8",
    nodata=0
)

# 1. Cluster GeoTIFF (uint8)
cluster_filename = f"Local_Bivariate_Moran_B{BAND_X}_B{BAND_Y}_Clusters.tif"
cluster_path = os.path.join(OUTPUT_DIR, cluster_filename)
with rasterio.open(cluster_path, "w", **out_profile) as dst:
    dst.write(cluster_grid, 1)

# 2. P-values GeoTIFF (float32)
p_profile = out_profile.copy()
p_profile.update(dtype="float32", nodata=-9999.0)
p_filename = f"Local_Bivariate_Moran_B{BAND_X}_B{BAND_Y}_PValues.tif"
p_path = os.path.join(OUTPUT_DIR, p_filename)
with rasterio.open(p_path, "w", **p_profile) as dst:
    dst.write(p_values_grid, 1)

print("\nFiles saved successfully:")
print(f"  - {csv_path}")
print(f"  - {cluster_path}")
print(f"  - {p_path}")