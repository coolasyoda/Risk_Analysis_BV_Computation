import os
import numpy as np
import rasterio
from rasterio.plot import plotting_extent
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import matplotlib.ticker as ticker

# ============================================================
# PATHS & FIGURE STYLE
# ============================================================
INPUT_DIR  = "Maps/Bivariate_Morans_I"
# Updated filenames to match the swapped LST (B2) and NDVI (B1) outputs
CLUSTER_TIF = os.path.join(INPUT_DIR, "Local_Bivariate_Moran_B2_B1_Clusters.tif")
PVAL_TIF    = os.path.join(INPUT_DIR, "Local_Bivariate_Moran_B1_B2_PValues.tif")

OUTPUT_PNG  = os.path.join(INPUT_DIR, "Morans_August_2019.png")

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
})


# Labels reflect LST as focal variable and NDVI as lag variable
class_labels = {
    1: "Not Significant",
    2: "High LST - High NDVI (HH)",
    3: "High LST - Low NDVI (HL)",
    4: "Low LST - High NDVI (LH)",
    5: "Low LST - Low NDVI (LL)",
}

# ============================================================
# READ PROCESSED DATA
# ============================================================
with rasterio.open(CLUSTER_TIF) as src:
    cluster_grid = src.read(1)
    extent = plotting_extent(src)

with rasterio.open(PVAL_TIF) as src:
    p_values_grid = src.read(1)

# Mask NoData values
masked_cluster = np.ma.masked_equal(cluster_grid, 0)
masked_pvals   = np.ma.masked_less_equal(p_values_grid, -9998.0)

# ============================================================
# PALETTES & LABELS
# ============================================================
# 1: Not Sig, 2: High-High, 3: High-Low, 4: Low-High, 5: Low-Low
lisa_colors = ["#e0e0e0", "#d7191c", "#fdae61", "#abd9e9", "#2c7bb6"]
lisa_cmap   = ListedColormap(lisa_colors)
lisa_norm   = BoundaryNorm(np.arange(0.5, 6.5, 1), lisa_cmap.N)

total_valid = np.sum(cluster_grid >= 1)

legend_handles = []
for code in range(1, 6):
    cnt = int(np.sum(cluster_grid == code))
    pct = (cnt / total_valid * 100) if total_valid > 0 else 0
    # Displays both formatted raw count and percentage
    label_text = f"{class_labels[code]}: {cnt:,} ({pct:.1f}%)"
    legend_handles.append(
        Patch(
            facecolor=lisa_colors[code - 1],
            edgecolor="#555555",
            linewidth=0.5,
            label=label_text
        )
    )

# ============================================================
# RENDER PLOT
# ============================================================
fig, ax1 = plt.subplots(figsize=(9, 8), dpi=300)

# Cluster Map
ax1.imshow(masked_cluster, cmap=lisa_cmap, norm=lisa_norm, extent=extent, interpolation="nearest")
ax1.set_title("Local Bivariate Moran's I August 2019 (LST vs. NDVI)", weight="bold", pad=10)
ax1.set_xlabel("Longitude")
ax1.set_ylabel("Latitude")
ax1.legend(
    handles=legend_handles,
    loc="lower center",
    bbox_to_anchor=(0.5, -0.28),
    ncol=2,
    frameon=True,
    fontsize=8
)

ax1.xaxis.set_major_formatter(ticker.ScalarFormatter(useOffset=False))
ax1.yaxis.set_major_formatter(ticker.ScalarFormatter(useOffset=False))

plt.tight_layout()
plt.savefig(OUTPUT_PNG, dpi=300, bbox_inches="tight")

plt.close()

print(f"Plot updated: {OUTPUT_PNG}")