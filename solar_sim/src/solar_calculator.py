"""Solar position, clear-sky irradiance, and batched shadow calculations."""
from __future__ import annotations

from datetime import date
from typing import Any

import numpy as np
import pandas as pd
import pvlib
import trimesh

from .grid_generator import Grid


def _timestamps(day: str | date, timezone: str, step_minutes: int) -> pd.DatetimeIndex:
    if step_minutes <= 0:
        raise ValueError("time_step_min must be positive")
    start = pd.Timestamp(day).tz_localize(timezone)
    return pd.date_range(start, start + pd.Timedelta(days=1), freq=f"{step_minutes}min", inclusive="left")


def _sun_direction(elevation_deg: float, azimuth_deg: float) -> np.ndarray:
    """Direction toward the sun for X=east, Y=north, Z=up coordinates.

    pvlib azimuth is degrees clockwise from north.
    """
    elevation, azimuth = np.deg2rad([elevation_deg, azimuth_deg])
    return np.array([
        np.cos(elevation) * np.sin(azimuth),
        np.cos(elevation) * np.cos(azimuth),
        np.sin(elevation),
    ])


def calculate_solar_for_grid(
    mesh: trimesh.Trimesh,
    grid: Grid,
    scenario: dict[str, Any],
    location_config: dict[str, Any],
    time_step_min: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return daily kWh/m² and direct-sun hours for every grid record.

    Each illuminated time step receives ``DNI * sin(elevation) + DHI``;
    shaded cells receive DHI only. Shadow tests are batched per time step.
    """
    timestamps = _timestamps(scenario["date"], location_config["timezone"], time_step_min)
    site = pvlib.location.Location(
        latitude=location_config["latitude"], longitude=location_config["longitude"],
        tz=location_config["timezone"],
    )
    solar_position = site.get_solarposition(timestamps)
    clear_sky = site.get_clearsky(timestamps, model="ineichen")
    insolation = np.zeros(len(grid.x), dtype=float)
    sunshine_hours = np.zeros(len(grid.x), dtype=float)
    valid_indices = np.flatnonzero(grid.valid)
    duration_h = time_step_min / 60.0

    for timestamp in timestamps:
        elevation = float(solar_position.at[timestamp, "apparent_elevation"])
        if elevation <= 0.0:
            continue
        dni = max(0.0, float(clear_sky.at[timestamp, "dni"]))
        dhi = max(0.0, float(clear_sky.at[timestamp, "dhi"]))
        direction = _sun_direction(elevation, float(solar_position.at[timestamp, "azimuth"]))
        origins = grid.origins[valid_indices]
        directions = np.broadcast_to(direction, origins.shape)
        # One vectorised ray query for every valid grid point at this timestep.
        shaded = mesh.ray.intersects_any(origins, directions)
        horizontal_direct = dni * np.sin(np.deg2rad(elevation))
        received_wm2 = dhi + np.where(shaded, 0.0, horizontal_direct)
        insolation[valid_indices] += received_wm2 * duration_h / 1000.0
        sunshine_hours[valid_indices] += (~shaded) * duration_h
    return insolation, sunshine_hours
