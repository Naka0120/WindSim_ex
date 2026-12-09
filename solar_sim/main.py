"""Command line entry point for the STL solar simulation."""
from __future__ import annotations

import argparse
from pathlib import Path

import yaml

from src.exporter import build_payload, export_payload
from src.visualization import export_maps
from src.grid_generator import generate_surface_grid, load_mesh
from src.solar_calculator import calculate_solar_for_grid


PROJECT_ROOT = Path(__file__).resolve().parent


def _resolve_project_path(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else PROJECT_ROOT / path


def run(config_path: str | Path) -> list[Path]:
    """Run every configured scenario and return all output paths."""
    config_path = Path(config_path)
    with config_path.open(encoding="utf-8") as stream:
        config = yaml.safe_load(stream)
    mesh = load_mesh(str(_resolve_project_path(config["input"]["stl_path"])))
    simulation = config["simulation"]
    grid = generate_surface_grid(
        mesh, simulation["mesh_resolution_m"], config.get("grid_bounds", {}), simulation["z_offset_m"],
        simulation.get("target_surface", "all"),
        simulation.get("fallback_ground_z_m"),
    )
    scenarios = config["project"]["scenarios"]
    output = config["output"]
    output_dir = _resolve_project_path(output["dir"])
    all_outputs: list[Path] = []
    multi_scenario = len(scenarios) > 1
    for scenario in scenarios:
        insolation, sunshine = calculate_solar_for_grid(mesh, grid, scenario, config["location"], simulation["time_step_min"])
        payload = build_payload(grid, insolation, sunshine, scenario, simulation["mesh_resolution_m"])
        payload["metadata"].update({
            "date": str(scenario["date"]), "location": config["location"],
            "time_step_min": simulation["time_step_min"],
            "fallback_ground_z_m": simulation.get("fallback_ground_z_m"),
            "model": "clear sky; horizontal irradiance",
        })
        stem = f"solar_result_{scenario['id']}" if multi_scenario else "solar_result"
        formats = output["format"]
        all_outputs.extend(export_payload(payload, output_dir, [f for f in formats if f != "png"], stem))
        if "png" in formats:
            all_outputs.extend(export_maps(grid, insolation, sunshine, scenario, config["location"], simulation, output_dir, stem))
    return all_outputs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="STL-based solar insolation simulation")
    parser.add_argument("--config", default=str(PROJECT_ROOT / "config" / "params.yaml"), help="Path to YAML settings")
    args = parser.parse_args()
    for written_file in run(args.config):
        print(f"Wrote {written_file}")
