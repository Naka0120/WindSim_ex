"""Prepare a quiet-colored, map-only PNG from the calculated solar grid."""
from pathlib import Path
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from PIL import Image

root = Path(__file__).resolve().parents[1]
data = pd.read_csv(root / "output/solar_result.csv")
xs, ys = np.sort(data.x.unique()), np.sort(data.y.unique())
values = data.insolation_kwh_m2_day.to_numpy().reshape(len(xs), len(ys)).T[::-1]
palette = LinearSegmentedColormap.from_list("solar_soft", ["#697b88", "#8ba6a5", "#b9cbb7", "#e2dcb1", "#e5bb81"])
normalizer = Normalize(vmin=0, vmax=3.5, clip=True)
pixels = (palette(normalizer(np.nan_to_num(values))) * 255).astype(np.uint8)
pixels[~np.isfinite(values), 3] = 0
destination = root / "viewer" / "assets"
destination.mkdir(parents=True, exist_ok=True)
Image.fromarray(pixels).save(destination / "solar_winter.png")
print(destination / "solar_winter.png")
