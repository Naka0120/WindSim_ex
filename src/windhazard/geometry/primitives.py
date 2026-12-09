"""Synthetic building primitives (Phase 2 minimal model)."""

from __future__ import annotations

import math

import trimesh
from shapely.affinity import rotate as shp_rotate
from shapely.geometry import box as shp_box

from ..config import BoxBuilding, GeometryConfig
from .model import Building, SiteModel

# Buildings are extended this far below ground so their base does not coincide
# with the ground patch (coincident faces confuse snappyHexMesh).
BURY_DEPTH = 1.0


def box_building(spec: BoxBuilding) -> Building:
    lx, ly, h = spec.size
    z_bottom = spec.base_elevation - BURY_DEPTH
    z_top = spec.base_elevation + h
    mesh = trimesh.creation.box(extents=(lx, ly, z_top - z_bottom))
    mesh.apply_translation((0.0, 0.0, (z_top + z_bottom) / 2))
    if spec.rotation_deg:
        mesh.apply_transform(
            trimesh.transformations.rotation_matrix(math.radians(spec.rotation_deg), (0, 0, 1))
        )
    mesh.apply_translation((spec.center[0], spec.center[1], 0.0))
    fp = shp_box(-lx / 2, -ly / 2, lx / 2, ly / 2)
    if spec.rotation_deg:
        fp = shp_rotate(fp, spec.rotation_deg, origin=(0, 0))
    from shapely.affinity import translate

    fp = translate(fp, spec.center[0], spec.center[1])
    return Building(
        name=spec.name, mesh=mesh, footprint=fp, height=h, source="synthetic:box",
        assumptions=[f"base extended {BURY_DEPTH} m below ground to avoid coincident faces"],
    )


def build_site(geom: GeometryConfig) -> SiteModel:
    if geom.terrain != "flat":
        raise NotImplementedError("only flat terrain is implemented")
    return SiteModel(buildings=[box_building(b) for b in geom.buildings], terrain="flat")
