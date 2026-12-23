"""Common internal geometry model (Module 3 output, Module 4 input).

All coordinates are metres in the local model frame (x=grid east, y=grid north,
z=height above the flat ground datum). Source-specific readers (box primitives
now; GeoJSON/CityGML/STL/OBJ later) must produce this model, so the CFD module
never depends on any particular data source.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import trimesh
from shapely.geometry import Polygon


@dataclass
class Building:
    name: str
    mesh: trimesh.Trimesh          # closed solid, metres, local frame
    footprint: Polygon             # ground-level outline (for masking)
    height: float                  # roof height above ground [m]
    source: str                    # provenance label, e.g. "synthetic:box"
    assumptions: list[str] = field(default_factory=list)


@dataclass
class SiteModel:
    buildings: list[Building]
    terrain: str = "flat"          # "flat" (z=0) for now
    ground_elevation: float = 0.0

    @property
    def is_empty(self) -> bool:
        return not self.buildings

    @property
    def max_height(self) -> float:
        if self.is_empty:
            raise ValueError("site has no buildings")
        return max(b.height for b in self.buildings)

    def bounds_xy(self) -> tuple[float, float, float, float]:
        if self.is_empty:
            return 0.0, 0.0, 0.0, 0.0
        xs = np.concatenate([b.mesh.vertices[:, 0] for b in self.buildings])
        ys = np.concatenate([b.mesh.vertices[:, 1] for b in self.buildings])
        return float(xs.min()), float(xs.max()), float(ys.min()), float(ys.max())

    def combined_mesh(self) -> trimesh.Trimesh:
        if self.is_empty:
            return trimesh.Trimesh()
        return trimesh.util.concatenate([b.mesh for b in self.buildings])

    def footprints(self) -> list[Polygon]:
        return [b.footprint for b in self.buildings]
