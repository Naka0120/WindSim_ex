"""Export the common solar/wind grid schema to JSON and flat CSV."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

from .grid_generator import Grid


CoordinateTransformer = Callable[[float, float, float], tuple[float, float, float]]


def build_payload(
    grid: Grid, insolation: np.ndarray, sunshine_hours: np.ndarray, scenario: dict[str, Any], resolution_m: float,
    coordinate_transformer: CoordinateTransformer | None = None,
) -> dict[str, Any]:
    """Build the integration schema. A pyproj transformer can be injected later.

    The optional hook intentionally does not alter ``x/y/z`` today: these are
    the local metre coordinates needed for exact joins with wind results.
    """
    records = []
    for index, grid_id in enumerate(grid.grid_ids):
        valid = bool(grid.valid[index])
        record = {
            "grid_id": str(grid_id), "x": float(grid.x[index]), "y": float(grid.y[index]),
            "z": float(grid.z[index]) if valid else None, "valid": valid,
            "values": {
                "insolation": round(float(insolation[index]), 6) if valid else None,
                "sunshine_hours": round(float(sunshine_hours[index]), 6) if valid else None,
            },
        }
        if coordinate_transformer and valid:
            # Extension hook for callers that want to add transformed attributes.
            lon, lat, altitude = coordinate_transformer(record["x"], record["y"], record["z"])
            record["coordinates_wgs84"] = {"longitude": lon, "latitude": lat, "altitude": altitude}
        records.append(record)
    return {
        "metadata": {
            "domain": "solar", "scenario_id": scenario["id"], "scenario_label": scenario.get("label", scenario["id"]),
            "mesh_resolution_m": resolution_m, "bounds": grid.bounds,
            "units": {"insolation": "kWh/m2/day", "sunshine_hours": "hours"},
        },
        "grid_data": records,
    }


def export_payload(payload: dict[str, Any], output_dir: str | Path, formats: list[str], filename_stem: str = "solar_result") -> list[Path]:
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    formats = [item.lower() for item in formats]
    if "json" in formats:
        target = output_path / f"{filename_stem}.json"
        target.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        written.append(target)
    if "csv" in formats:
        rows = [{
            "grid_id": item["grid_id"], "x": item["x"], "y": item["y"], "z": item["z"], "valid": item["valid"],
            "insolation_kwh_m2_day": item["values"]["insolation"], "sunshine_hours": item["values"]["sunshine_hours"],
        } for item in payload["grid_data"]]
        target = output_path / f"{filename_stem}.csv"
        pd.DataFrame(rows).to_csv(target, index=False, encoding="utf-8-sig")
        written.append(target)
    unknown = set(formats) - {"json", "csv"}
    if unknown:
        raise ValueError(f"Unsupported output format(s): {', '.join(sorted(unknown))}")
    return written
