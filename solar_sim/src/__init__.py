"""STL-based solar insolation simulation modules."""

from .grid_generator import Grid, generate_surface_grid, load_mesh
from .solar_calculator import calculate_solar_for_grid

__all__ = ["Grid", "calculate_solar_for_grid", "generate_surface_grid", "load_mesh"]
