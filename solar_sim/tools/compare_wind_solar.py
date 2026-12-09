"""Approximate wind screenshot alignment using common building silhouettes.

This does not establish a CRS or replace coordinates exported from the CFD.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage, signal

ROOT = Path(__file__).resolve().parents[1]
WIND = ROOT / "wind_image/output_images_range/Case_West_20ms_z1.5_U.png"
SOLAR = ROOT / "output/solar_result.csv"
OUT = ROOT / "output/wind_solar_alignment_preview.png"

# Measured from this ParaView screenshot: calculation rectangle, excluding UI.
# Its size is specified as 2000 m (X) by 2400 m (Y).
LEFT, TOP, RIGHT, BOTTOM = 632, 137, 1288, 924
WIDTH_M, HEIGHT_M = 2000.0, 2400.0


def main():
    screenshot = np.asarray(Image.open(WIND).convert("RGB"))
    wind = screenshot[TOP:BOTTOM, LEFT:RIGHT]
    data = pd.read_csv(SOLAR)
    xs = np.sort(data.x.unique())
    ys = np.sort(data.y.unique())
    dx = float(np.median(np.diff(xs)))
    dy = float(np.median(np.diff(ys)))
    roofs = (data.z.to_numpy().reshape(len(xs), len(ys)).T > 1.5)[::-1]
    values = data.insolation_kwh_m2_day.to_numpy().reshape(len(xs), len(ys)).T[::-1]

    scale_x = wind.shape[1] / WIDTH_M
    scale_y = wind.shape[0] / HEIGHT_M
    roof_pixels = ndimage.zoom(roofs.astype(float), (dy * scale_y, dx * scale_x), order=0) > 0.5
    solar_pixels = ndimage.zoom(values, (dy * scale_y, dx * scale_x), order=0)

    # Building interiors are the same background grey as the surrounding UI.
    grey = np.array([98, 93, 90])
    mask = np.max(np.abs(wind.astype(int) - grey), axis=2) <= 2
    # Match silhouette using binary overlap and an independent coverage penalty.
    kernel = roof_pixels.astype(float)
    overlap = signal.fftconvolve(mask.astype(float), kernel[::-1, ::-1], mode="valid")
    local_grey = signal.fftconvolve(mask.astype(float), np.ones(kernel.shape), mode="valid")
    score = 2 * overlap / np.maximum(local_grey + kernel.sum(), 1)
    row, col = np.unravel_index(np.argmax(score), score.shape)
    height, width = solar_pixels.shape
    overlay = np.full(wind.shape[:2], np.nan)
    overlay[row:row + height, col:col + width] = solar_pixels

    fig, axes = plt.subplots(1, 3, figsize=(17, 7), constrained_layout=True)
    axes[0].imshow(wind)
    axes[0].set_title("Wind: west 20 m/s")
    axes[1].imshow(wind)
    colored = axes[1].imshow(overlay, cmap="inferno", alpha=np.where(np.isfinite(overlay), 0.55, 0), interpolation="nearest")
    axes[1].set_title("Approximate overlay (55% solar)")
    axes[2].imshow(overlay, cmap="inferno", interpolation="nearest")
    axes[2].set_title("Solar: winter representative day")
    for ax in axes:
        ax.set_axis_off()
    fig.colorbar(colored, ax=axes[2], fraction=0.046, pad=0.02, label="Solar irradiation (kWh/m²/day)")
    fig.suptitle("PREVIEW: image-based alignment; ground assumed flat; verify coordinates", fontsize=14)
    fig.savefig(OUT, dpi=140)
    plt.close(fig)
    print(f"Saved {OUT}")
    print(f"Estimated pixel offset within wind rectangle: x={col}, y={row}; silhouette overlap={score[row, col]:.3f}")
    print(f"Solar area (approx): x={col / scale_x:.1f}..{(col + width) / scale_x:.1f} m from west edge; "
          f"y={row / scale_y:.1f}..{(row + height) / scale_y:.1f} m from north edge")


if __name__ == "__main__":
    main()
