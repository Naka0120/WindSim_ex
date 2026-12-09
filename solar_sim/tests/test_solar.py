"""End-to-end checks using a dynamically generated ground plane and building."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
import trimesh

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.grid_generator import generate_surface_grid
from src.solar_calculator import calculate_solar_for_grid


def _test_mesh() -> trimesh.Trimesh:
    # A thin ground slab plus a 4 m tall building. x=east, y=north.
    ground = trimesh.creation.box(extents=(20, 20, 0.1), transform=trimesh.transformations.translation_matrix((0, 0, -0.05)))
    building = trimesh.creation.box(extents=(4, 4, 4), transform=trimesh.transformations.translation_matrix((0, 0, 2)))
    return trimesh.util.concatenate((ground, building))


def test_top_surface_uses_roof_and_southern_sun_casts_northern_shadow():
    mesh = _test_mesh()
    grid = generate_surface_grid(mesh, 2.0, {"x_min": -8, "x_max": 8, "y_min": -8, "y_max": 8}, 0.05)
    roof_index = int(np.argmin((grid.x - 1) ** 2 + (grid.y - 1) ** 2))
    assert grid.valid[roof_index]
    assert grid.z[roof_index] == pytest.approx(4.0)

    # At local noon in winter, points north of the building should receive less
    # direct sunlight than comparable open southern points.
    values, _ = calculate_solar_for_grid(
        mesh, grid, {"id": "test", "date": "2026-12-22"},
        {"latitude": 34.725, "longitude": 135.235, "timezone": "Asia/Tokyo"}, 60,
    )
    north = int(np.argmin((grid.x - 1) ** 2 + (grid.y - 7) ** 2))
    south = int(np.argmin((grid.x - 1) ** 2 + (grid.y + 7) ** 2))
    assert values[north] < values[south]


def test_invalid_grid_points_are_kept_for_stable_grid_ids():
    mesh = trimesh.creation.box(extents=(2, 2, 2))
    grid = generate_surface_grid(mesh, 2.0, {"x_min": -4, "x_max": 4, "y_min": -4, "y_max": 4}, 0.1)
    assert not grid.valid.all()
    assert len(grid.grid_ids) == len(grid.x)


def test_missing_ground_is_filled_without_replacing_roof():
    mesh = trimesh.creation.box(extents=(2, 2, 2), transform=trimesh.transformations.translation_matrix((0, 0, 1)))
    grid = generate_surface_grid(mesh, 2.0, {"x_min": -4, "x_max": 4, "y_min": -4, "y_max": 4}, 0.1, fallback_ground_z_m=0)
    assert grid.valid.all()
    assert grid.z.min() == pytest.approx(0)
    assert grid.z.max() == pytest.approx(2)
