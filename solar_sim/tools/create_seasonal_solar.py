"""Generate four comparable daily irradiation layers for the local viewer."""
from pathlib import Path
import json
import sys

import numpy as np
import yaml
from matplotlib.colors import LinearSegmentedColormap, Normalize
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src.grid_generator import generate_surface_grid, load_mesh
from src.solar_calculator import calculate_solar_for_grid

PALETTE = LinearSegmentedColormap.from_list("solar_soft", ["#697b88", "#8ba6a5", "#b9cbb7", "#e2dcb1", "#e5bb81"])
SCALE_MAX = 8.0  # A common, fixed scale makes the four seasons comparable.


def main():
    config = yaml.safe_load((ROOT / "config/params.yaml").read_text(encoding="utf-8"))
    seasons = yaml.safe_load((ROOT / "config/solar_seasons.yaml").read_text(encoding="utf-8"))["seasons"]
    sim = config["simulation"]
    path = Path(config["input"]["stl_path"])
    mesh = load_mesh(str(path if path.is_absolute() else ROOT / path))
    grid = generate_surface_grid(mesh, sim["mesh_resolution_m"], config.get("grid_bounds", {}), sim["z_offset_m"], sim.get("target_surface", "all"), sim.get("fallback_ground_z_m"))
    nx, ny = len(np.unique(grid.x)), len(np.unique(grid.y))
    destination = ROOT / "viewer/assets"
    destination.mkdir(parents=True, exist_ok=True)
    metadata = {"location": config["location"], "time_step_min": sim["time_step_min"], "mesh_resolution_m": sim["mesh_resolution_m"], "grid_shape": [nx, ny], "scale_max_kwh_m2_day": SCALE_MAX, "seasons": []}
    for season in seasons:
        values, _ = calculate_solar_for_grid(mesh, grid, season, config["location"], sim["time_step_min"])
        array = np.where(grid.valid, values, np.nan).reshape(nx, ny).T[::-1]
        pixels = (PALETTE(Normalize(vmin=0, vmax=SCALE_MAX, clip=True)(np.nan_to_num(array))) * 255).astype(np.uint8)
        pixels[~np.isfinite(array), 3] = 0
        Image.fromarray(pixels).save(destination / f"solar_{season['id']}.png")
        metadata["seasons"].append({"id": season["id"], "label": season["label"], "date": str(season["date"]), "max_kwh_m2_day": float(np.nanmax(array))})
        print(f"{season['id']}: {season['date']}, max={np.nanmax(array):.3f} kWh/m2/day", flush=True)
    (destination / "solar_seasons.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")
    labels = {}
    for item in metadata["seasons"]:
        year, month, day = map(int, item["date"].split("-"))
        labels[item["id"]] = [item["label"], f"{year}年{month}月{day}日"]
    (destination / "solar_seasons.js").write_text("window.SOLAR_SEASONS = " + json.dumps(labels, ensure_ascii=False) + ";\n", encoding="utf-8")


if __name__ == "__main__":
    main()
