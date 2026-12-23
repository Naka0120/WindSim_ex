"""Create explicitly illustrative wind/solar exposure maps on a shared grid.

The inputs are a single unvalidated west-wind scenario and clear-sky solar
positions. Output is not a heatstroke, cold-injury, ice, or comfort assessment.
"""
from pathlib import Path
import sys
import yaml

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.grid_generator import generate_surface_grid, load_mesh
from src.solar_calculator import calculate_solar_for_grid

WIND_PATH = ROOT / "wind_image/output_images_range/Case_West_20ms_z1.5_U.png"
OUTPUT = ROOT / "viewer/assets"
PALETTE = LinearSegmentedColormap.from_list("comfort_proxy", ["#c84c48", "#ec9354", "#f4d66d", "#84bf88", "#3388b5"])


def exposure(wind, sunlight_fraction, season):
    """Illustrative relative index on 0..1; 10 m/s is a tuning value, not a limit."""
    w = np.clip(wind / 10.0, 0, 1)
    s = np.clip(sunlight_fraction, 0, 1)
    if season == "winter":
        return np.sqrt(w * (1 - s))
    if season == "summer":
        return np.sqrt((1 - w) * s)
    raise ValueError(f"Unknown season: {season}")


def comfort_proxy(wind, sunlight_fraction, season):
    """Reverse the illustrative exposure; this is not measured thermal comfort."""
    return 1.0 - exposure(wind, sunlight_fraction, season)


def wind_from_image(screenshot, target_shape):
    """Estimate m/s by matching map RGB to the displayed 0..30 m/s legend.

    The screenshot uses a fixed 1920x1061 viewport and the solar crop was
    aligned by building silhouettes (not surveyed). Lighting, shading,
    antialiasing and color quantization make this an approximate inverse.
    Grey building pixels and colors too far from the legend are excluded.
    """
    if screenshot.shape != (1061, 1920, 3):
        raise ValueError("Wind screenshot dimensions do not match the alignment")
    cropped = screenshot[292:734, 675:1099]
    legend = screenshot[700:1049, 1810].astype(float)
    distance, nearest = cKDTree(legend).query(cropped.reshape(-1, 3).astype(float))
    background = np.max(np.abs(cropped.astype(int) - [98, 93, 90]), axis=2).ravel() <= 6
    values = 30.0 * (1 - nearest / (len(legend) - 1))
    valid = (~background) & (distance <= 50.0)
    values[~valid] = np.nan
    # Resize values AND validity using nearest-neighbor to prevent interpolation
    # across building masks or unknown colors.
    values = values.reshape(cropped.shape[:2]).astype(np.float32)
    height, width = target_shape
    resized = Image.fromarray(values).resize((width, height), Image.Resampling.NEAREST)
    return np.asarray(resized, dtype=float)


def main():
    mesh = load_mesh(str(ROOT / "data/input_model.stl"))
    config = yaml.safe_load((ROOT / "config/params.yaml").read_text(encoding="utf-8"))
    sim = config["simulation"]
    grid = generate_surface_grid(
        mesh, sim["mesh_resolution_m"], config.get("grid_bounds", {}),
        sim["z_offset_m"], sim.get("target_surface", "all"),
        sim.get("fallback_ground_z_m"),
    )
    xs, ys = np.unique(grid.x), np.unique(grid.y)
    screenshot = np.asarray(Image.open(WIND_PATH).convert("RGB"))
    wind_image = wind_from_image(screenshot, (len(ys), len(xs)))
    # Image rows run north-to-south while grid rows are indexed by x then y.
    wind = wind_image[::-1].T.ravel()
    # Exclude roofs and unknown colors, including clipped / antialiased regions.
    valid = np.isfinite(wind) & grid.valid & (grid.z < 1.5)
    grid.valid &= valid
    if not valid.any():
        raise ValueError("No comparable ground points")

    # Solar is recomputed for the wind project's USJ location, with the same
    # timezone, 30-minute time step and flat-ground assumption for both dates.
    location = {"latitude": 34.6654, "longitude": 135.4323, "timezone": "Asia/Tokyo"}
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for season, day in (("winter", "2026-12-22"), ("summer", "2026-06-21")):
        solar, _ = calculate_solar_for_grid(mesh, grid, {"date": day}, location, 30)
        solar_max = float(np.max(solar[valid]))
        if solar_max <= 0:
            raise ValueError("No daylight values")
        index = np.full(len(grid.x), np.nan)
        index[valid] = comfort_proxy(wind[valid], solar[valid] / solar_max, season)
        rendered = index.reshape(len(xs), len(ys)).T[::-1]
        pixels = (PALETTE(np.nan_to_num(rendered, nan=0)) * 255).astype(np.uint8)
        pixels[~np.isfinite(rendered), 3] = 0
        destination = OUTPUT / f"exposure_{season}.png"
        Image.fromarray(pixels).save(destination)
        print(f"{season}: {valid.sum()} of {len(valid)} cells estimated; max irradiance {solar_max:.3f} kWh/m2/day; {destination}")


if __name__ == "__main__":
    main()
