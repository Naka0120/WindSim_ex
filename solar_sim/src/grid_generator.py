"""Creation of the shared XY grid and its 2.5D top-surface elevations."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import trimesh


@dataclass
class Grid:
    """Evaluation grid shared with the wind-hazard pipeline.

    ``origins`` already includes the small positive Z offset used to avoid
    self-intersection when rays are subsequently cast toward the sun.
    """

    grid_ids: np.ndarray
    x: np.ndarray
    y: np.ndarray
    z: np.ndarray
    valid: np.ndarray
    origins: np.ndarray
    bounds: dict[str, float]


def load_mesh(path: str) -> trimesh.Trimesh:
    """Load a single STL (or concatenate an STL scene into one mesh)."""
    loaded = trimesh.load(path, force="mesh")
    if isinstance(loaded, trimesh.Scene):
        loaded = trimesh.util.concatenate(tuple(loaded.geometry.values()))
    if not isinstance(loaded, trimesh.Trimesh) or loaded.is_empty:
        raise ValueError(f"No usable mesh was found in STL: {path}")
    return loaded


def _resolved_bounds(mesh: trimesh.Trimesh, requested: dict[str, Any]) -> dict[str, float]:
    mesh_min, mesh_max = mesh.bounds
    result: dict[str, float] = {}
    for axis, index in (("x", 0), ("y", 1)):
        low = requested.get(f"{axis}_min")
        high = requested.get(f"{axis}_max")
        result[f"{axis}_min"] = float(mesh_min[index] if low is None else low)
        result[f"{axis}_max"] = float(mesh_max[index] if high is None else high)
        if result[f"{axis}_max"] <= result[f"{axis}_min"]:
            raise ValueError(f"Invalid {axis} bounds")
    return result


def _cell_centres(lower: float, upper: float, resolution: float) -> np.ndarray:
    """Return full-cell centres; this makes IDs stable across both simulators."""
    count = int(np.floor((upper - lower) / resolution))
    if count < 1:
        return np.array([(lower + upper) / 2.0])
    return lower + (np.arange(count, dtype=float) + 0.5) * resolution


def generate_surface_grid(
    mesh: trimesh.Trimesh,
    resolution_m: float,
    requested_bounds: dict[str, Any],
    z_offset_m: float,
    target_surface: str = "all",
    fallback_ground_z_m: float | None = None,
) -> Grid:
    """Project vertical rays down onto the uppermost surface at every XY cell.

    The mesh ray operation is executed once for all points. ``all`` selects
    the greatest hit Z, i.e. the first surface seen from above. ``ground``
    selects the lowest upward-facing hit, which excludes roofs for ordinary
    watertight ground/building STL components without requiring semantics.
    """
    if resolution_m <= 0:
        raise ValueError("mesh_resolution_m must be positive")
    bounds = _resolved_bounds(mesh, requested_bounds)
    xs = _cell_centres(bounds["x_min"], bounds["x_max"], resolution_m)
    ys = _cell_centres(bounds["y_min"], bounds["y_max"], resolution_m)
    xx, yy = np.meshgrid(xs, ys, indexing="ij")
    x, y = xx.ravel(), yy.ravel()
    n = len(x)
    grid_ids = np.array([f"{ix}_{iy}" for ix in range(len(xs)) for iy in range(len(ys))], dtype=object)

    ray_start_z = float(mesh.bounds[1, 2] + 10.0)
    ray_origins = np.column_stack((x, y, np.full(n, ray_start_z)))
    ray_directions = np.tile(np.array([0.0, 0.0, -1.0]), (n, 1))
    if target_surface not in {"all", "ground"}:
        raise ValueError("target_surface must be either 'all' or 'ground'")
    locations, ray_indices, triangle_indices = mesh.ray.intersects_location(
        ray_origins, ray_directions, multiple_hits=True
    )

    z = np.full(n, np.nan)
    if len(locations):
        if target_surface == "all":
            # np.maximum.at is vectorised grouping by source-ray index.
            upper_hits = np.full(n, -np.inf)
            np.maximum.at(upper_hits, ray_indices, locations[:, 2])
            z[upper_hits > -np.inf] = upper_hits[upper_hits > -np.inf]
        else:
            upward = mesh.face_normals[triangle_indices, 2] > 1e-8
            ground_hits = np.full(n, np.inf)
            np.minimum.at(ground_hits, ray_indices[upward], locations[upward, 2])
            z[ground_hits < np.inf] = ground_hits[ground_hits < np.inf]
    if fallback_ground_z_m is not None:
        # A fallback plane supplies the ground only where no STL surface exists.
        z[~np.isfinite(z)] = float(fallback_ground_z_m)
    valid = np.isfinite(z)
    origins = np.column_stack((x, y, np.where(valid, z + z_offset_m, np.nan)))
    return Grid(grid_ids, x, y, z, valid, origins, bounds)
