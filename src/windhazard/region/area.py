"""Evaluation area, input-data extent and their geographic export.

Three areas are kept distinct (requirements Module 1):

* evaluation area  - where the wind map is produced (``target.target_area``)
* data extent      - where input geometry is needed: evaluation area plus
                     ``target.data_extent_buffer_m`` (buildings outside the
                     evaluation area still shape the flow inside it)
* CFD domain       - sized separately from building height and wind direction
                     (``cfd.domain``), never taken from these areas directly

All areas are handled as shapely polygons in the local frame (metres).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import Polygon, box, mapping, shape

from ..config import Config, ConfigError
from .crs import LocalFrame


def evaluation_area(cfg: Config, frame: LocalFrame | None) -> Polygon:
    """Evaluation area as a polygon in the local frame."""
    ta = cfg.target.target_area
    if ta is None:
        raise ConfigError("target.target_area is not defined")
    if ta.type == "bbox_local":
        return box(ta.xmin, ta.ymin, ta.xmax, ta.ymax)  # type: ignore[arg-type]
    if frame is None:
        raise ConfigError(f"target_area type '{ta.type}' needs a geographic frame")
    if ta.type == "center_rect":
        lat = ta.center_lat if ta.center_lat is not None else cfg.target.center_lat
        lon = ta.center_lon if ta.center_lon is not None else cfg.target.center_lon
        if lat is None or lon is None:
            raise ConfigError("center_rect needs a centre (target_area.center_* or target.center_*)")
        cx, cy = frame.lonlat_to_local(lon, lat)
        hx, hy = ta.width_ew_m / 2, ta.width_ns_m / 2  # type: ignore[operator]
        # axis-aligned with the projected grid (grid north), see LocalFrame
        return box(cx - hx, cy - hy, cx + hx, cy + hy)
    # geojson: polygon in WGS84 lon/lat
    path = Path(ta.path)  # type: ignore[arg-type]
    if not path.is_absolute():
        path = Path(cfg.source_files[-1]).parent.parent / path
    if not path.is_file():
        raise ConfigError(f"evaluation area GeoJSON not found: {path}")
    gj = json.loads(path.read_text())
    feats = gj["features"] if gj.get("type") == "FeatureCollection" else [gj]
    polys = [shape(f["geometry"] if "geometry" in f else f) for f in feats]
    polys = [p for p in polys if p.geom_type == "Polygon"]
    if len(polys) != 1:
        raise ConfigError(f"{path} must contain exactly one Polygon (found {len(polys)})")
    return shapely.transform(polys[0], lambda c: np.column_stack(frame.lonlat_to_local(c[:, 0], c[:, 1])))


def data_extent(cfg: Config, eval_area: Polygon) -> Polygon:
    """Input-data extent: evaluation area grown by the configured buffer (square corners)."""
    b = cfg.target.data_extent_buffer_m
    return eval_area.buffer(b, join_style="mitre") if b > 0 else eval_area


def to_lonlat(poly: Polygon, frame: LocalFrame) -> Polygon:
    return shapely.transform(poly, lambda c: np.column_stack(frame.local_to_lonlat(c[:, 0], c[:, 1])))


def write_areas_geojson(path: Path, cfg: Config, frame: LocalFrame, areas: dict[str, Polygon]) -> None:
    """Write the areas (local polygons) as a WGS84 GeoJSON FeatureCollection."""
    feats = []
    for name, poly in areas.items():
        minx, miny, maxx, maxy = poly.bounds
        feats.append({
            "type": "Feature",
            "properties": {
                "name": name,
                "region": cfg.target.region_name,
                "width_ew_m": round(maxx - minx, 3),
                "width_ns_m": round(maxy - miny, 3),
                "area_m2": round(poly.area, 1),
                "local_crs": frame.crs.to_string(),
                "note": "rectangle aligned with projected grid north",
            },
            "geometry": mapping(to_lonlat(poly, frame)),
        })
    gj = {"type": "FeatureCollection",
          "properties": {"confirmed": cfg.target.target_area_confirmed},
          "features": feats}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(gj, indent=2, ensure_ascii=False))
