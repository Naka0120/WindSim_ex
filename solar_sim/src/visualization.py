"""Produce viewable maps using the same local XY bounds as the STL."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def export_maps(grid, insolation, sunshine, scenario, location, simulation, output_dir, stem):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    xs, ys = np.unique(grid.x), np.unique(grid.y)
    paths = []
    for values, suffix, title, unit in (
        (insolation, "insolation", "Daily solar irradiation", "kWh/m²/day"),
        (sunshine, "sunshine_hours", "Daily sunshine duration", "hours"),
    ):
        matrix = np.where(grid.valid, values, np.nan).reshape(len(xs), len(ys)).T
        fig, ax = plt.subplots(figsize=(10, 9), constrained_layout=True)
        half = simulation["mesh_resolution_m"] / 2
        img = ax.imshow(matrix, origin="lower", interpolation="nearest", aspect="equal",
                        extent=(xs[0] - half, xs[-1] + half, ys[0] - half, ys[-1] + half),
                        cmap="inferno")
        fig.colorbar(img, ax=ax, label=unit, shrink=0.8)
        ax.set(xlabel="X (m)", ylabel="Y (m)", title=title)
        note = (f"{scenario['date']} | {location['latitude']}°, {location['longitude']}° | "
                f"step {simulation['time_step_min']} min | clear sky")
        if simulation.get("fallback_ground_z_m") is not None:
            note += f"\nMissing ground assumed flat at Z={simulation['fallback_ground_z_m']} m"
        ax.text(0.5, -0.13, note, transform=ax.transAxes, ha="center", va="top", fontsize=9)
        target = output_dir / f"{stem}_{suffix}.png"
        fig.savefig(target, dpi=180)
        plt.close(fig)
        paths.append(target)
    return paths
