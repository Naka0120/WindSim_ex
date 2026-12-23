"""Prepare a quiet-colored, map-only PNG from the calculated solar grid."""
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from PIL import Image
from scipy.ndimage import binary_erosion

root = Path(__file__).resolve().parents[1]
data = pd.read_csv(root / "output/solar_result.csv")
xs, ys = np.sort(data.x.unique()), np.sort(data.y.unique())
values = data.insolation_kwh_m2_day.to_numpy().reshape(len(xs), len(ys)).T[::-1]
palette = LinearSegmentedColormap.from_list("solar_soft", ["#697b88", "#8ba6a5", "#b9cbb7", "#e2dcb1", "#e5bb81"])
normalizer = Normalize(vmin=0, vmax=8.0, clip=True)
pixels = (palette(normalizer(np.nan_to_num(values))) * 255).astype(np.uint8)
pixels[~np.isfinite(values), 3] = 0
destination = root / "viewer" / "assets"
destination.mkdir(parents=True, exist_ok=True)
Image.fromarray(pixels).save(destination / "solar_winter.png")
print(destination / "solar_winter.png")

# The configured grid's upper surface approximates a building footprint wherever
# it is more than 1.5 m above the assumed flat ground. Keep only the inner
# one-cell edge so the underlying solar / comfort colors remain visible.
z = data.z.to_numpy().reshape(len(xs), len(ys)).T[::-1]
buildings = np.isfinite(z) & (z > 1.5)
edge = buildings & ~binary_erosion(buildings, border_value=0)
outline = np.zeros((*z.shape, 4), dtype=np.uint8)
outline[edge] = (47, 59, 59, 170)
Image.fromarray(outline).save(destination / "building_outline.png")
print(destination / "building_outline.png")

# In the comfort view, roofs carry no value: render them as muted context.
context = np.zeros((*z.shape, 4), dtype=np.uint8)
context[buildings] = (100, 113, 112, 115)
context[edge] = (57, 73, 72, 150)
Image.fromarray(context).save(destination / "comfort_context.png")
print(destination / "comfort_context.png")
