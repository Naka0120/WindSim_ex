"""CityGML (PLATEAU) LOD1 building reader -> common ``SiteModel``.

Input: PLATEAU ``bldg`` CityGML 2.0 files (EPSG:6697 = JGD2011 lat/lon + TP height,
``posList`` order lat lon h). For each ``bldg:Building``:

* geometry is taken from ``bldg:lod1Solid`` (an extruded prism with a flat roof),
* footprint = the bottom faces of the solid (z == min z), rings incl. holes,
* height above ground = max z - min z of the solid.

Terrain is treated as flat (``geometry.terrain: flat``): each building stands on z = 0
in the model frame with its own LOD1 height. The TP elevation of each building base
is recorded in the statistics so the size of that simplification is visible.

Horizontal datum: JGD2011 is treated as WGS84 when projecting to UTM (the two
differ by well under 1 m in Japan, far below the CFD mesh size).

Buildings are never modified silently: every exclusion, simplification or split is
counted in the returned statistics and listed as an assumption on the building.
"""

from __future__ import annotations

import logging
import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import shapely
import trimesh
from shapely.geometry import MultiPolygon, Polygon
from shapely.geometry.polygon import orient

from ..config import CityGMLOptions
from .model import Building, SiteModel
from .primitives import BURY_DEPTH

log = logging.getLogger(__name__)

NS = {
    "gml": "http://www.opengis.net/gml",
    "bldg": "http://www.opengis.net/citygml/building/2.0",
    "core": "http://www.opengis.net/citygml/2.0",
}
GML_ID = "{http://www.opengis.net/gml}id"
BOTTOM_TOL = 0.01  # [m] faces within this of the solid's min z are bottom faces


@dataclass
class RawBuilding:
    gml_id: str
    source_file: str
    footprint_lonlat: list[Polygon]   # bottom faces, lon/lat (x=lon, y=lat)
    z_min: float                      # TP [m]
    z_max: float                      # TP [m]
    measured_height: float | None
    building_class: str | None
    problems: list[str] = field(default_factory=list)


def _poslist(el: ET.Element) -> np.ndarray:
    v = np.array(el.text.split(), dtype=float)  # type: ignore[union-attr]
    if v.size % 3:
        raise ValueError("posList length is not a multiple of 3")
    return v.reshape(-1, 3)  # lat, lon, h


def _ring(lr: ET.Element) -> np.ndarray:
    pl = lr.find("gml:posList", NS)
    if pl is None:
        raise ValueError("LinearRing without posList (gml:pos not supported)")
    return _poslist(pl)


def parse_file(path: Path) -> list[RawBuilding]:
    out: list[RawBuilding] = []
    for _, el in ET.iterparse(path, events=("end",)):
        if el.tag != f"{{{NS['bldg']}}}Building":
            continue
        gid = el.get(GML_ID) or f"{path.stem}#{len(out)}"
        mh = el.find("bldg:measuredHeight", NS)
        bc = el.find("bldg:class", NS)
        rb = RawBuilding(gid, path.name, [], np.nan, np.nan,
                         float(mh.text) if mh is not None and mh.text else None,
                         bc.text if bc is not None else None)
        if el.find("bldg:consistsOfBuildingPart", NS) is not None:
            rb.problems.append("has BuildingPart (not supported)")
        solid = el.find("bldg:lod1Solid", NS)
        if solid is None:
            rb.problems.append("no lod1Solid")
            out.append(rb)
            el.clear()
            continue
        polys: list[tuple[np.ndarray, list[np.ndarray]]] = []
        try:
            for pg in solid.iter(f"{{{NS['gml']}}}Polygon"):
                ext = pg.find("gml:exterior/gml:LinearRing", NS)
                if ext is None:
                    raise ValueError("Polygon without exterior")
                holes = [_ring(r) for r in pg.findall("gml:interior/gml:LinearRing", NS)]
                polys.append((_ring(ext), holes))
        except ValueError as exc:
            rb.problems.append(f"geometry parse error: {exc}")
        if polys:
            zs = np.concatenate([p[0][:, 2] for p in polys])
            rb.z_min, rb.z_max = float(zs.min()), float(zs.max())
            for ext, holes in polys:
                if np.all(np.abs(ext[:, 2] - rb.z_min) < BOTTOM_TOL):
                    rb.footprint_lonlat.append(
                        Polygon(ext[:, [1, 0]], [h[:, [1, 0]] for h in holes]))
            if not rb.footprint_lonlat:
                rb.problems.append("no bottom face in lod1Solid")
        elif not rb.problems:
            rb.problems.append("empty lod1Solid")
        out.append(rb)
        el.clear()
    return out


def extrude(poly: Polygon, z_bottom: float, z_top: float) -> trimesh.Trimesh:
    """Closed prism over ``poly`` (holes allowed), outward normals."""
    poly = orient(poly, 1.0)  # exterior CCW, holes CW
    tris = shapely.constrained_delaunay_triangles(poly)
    verts: list[tuple[float, float, float]] = []
    faces: list[tuple[int, int, int]] = []
    index: dict[tuple[float, float, float], int] = {}

    def vid(x: float, y: float, z: float) -> int:
        k = (x, y, z)
        if k not in index:
            index[k] = len(verts)
            verts.append(k)
        return index[k]

    for t in tris.geoms:
        (x0, y0), (x1, y1), (x2, y2) = list(t.exterior.coords)[:3]
        if (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0) < 0:  # make CCW (seen from +z)
            (x1, y1), (x2, y2) = (x2, y2), (x1, y1)
        faces.append((vid(x0, y0, z_top), vid(x1, y1, z_top), vid(x2, y2, z_top)))
        faces.append((vid(x0, y0, z_bottom), vid(x2, y2, z_bottom), vid(x1, y1, z_bottom)))
    for ring in [poly.exterior, *poly.interiors]:
        c = list(ring.coords)[:-1]
        for i in range(len(c)):
            (xa, ya), (xb, yb) = c[i], c[(i + 1) % len(c)]
            a0, b0 = vid(xa, ya, z_bottom), vid(xb, yb, z_bottom)
            a1, b1 = vid(xa, ya, z_top), vid(xb, yb, z_top)
            faces.append((a0, b0, b1))
            faces.append((a0, b1, a1))
    return trimesh.Trimesh(np.array(verts), np.array(faces), process=False)


def _clean(poly: Polygon | MultiPolygon, tol: float) -> list[Polygon]:
    g = shapely.make_valid(poly)
    if tol > 0:
        g = g.simplify(tol, preserve_topology=True)
        g = shapely.make_valid(g)
    parts = [p for p in getattr(g, "geoms", [g]) if isinstance(p, Polygon)]
    return [p for p in parts if not p.is_empty and p.area > 1e-6]


def load_site(files: list[Path], to_local, keep_area: Polygon, opts: CityGMLOptions,  # type: ignore[no-untyped-def]
              source_label: str) -> tuple[SiteModel, dict[str, object]]:
    """Read ``files`` and build a SiteModel of buildings intersecting ``keep_area`` (local frame).

    ``to_local(lon, lat) -> (x, y)`` converts geographic to local coordinates (arrays).
    """
    excluded: Counter[str] = Counter()
    buildings: list[Building] = []
    seen: set[str] = set()
    base_tp: list[float] = []
    h_diff: list[float] = []
    area_before = area_after = 0.0
    n_read = n_split = n_kept = n_no_mh = 0

    def local(p: Polygon) -> Polygon:
        return shapely.transform(p, lambda c: np.column_stack(to_local(c[:, 0], c[:, 1])))

    for path in files:
        raws = parse_file(path)
        n_read += len(raws)
        for rb in raws:
            if rb.problems:
                excluded["; ".join(rb.problems)] += 1
                continue
            if rb.gml_id in seen:  # same building listed in two mesh files
                excluded["duplicate gml:id across files"] += 1
                continue
            fp = shapely.union_all([local(p) for p in rb.footprint_lonlat])
            if not fp.intersects(keep_area):
                excluded["outside data extent"] += 1
                continue
            seen.add(rb.gml_id)
            height = rb.z_max - rb.z_min
            if height < max(opts.min_height_m, 1e-3):
                excluded[f"height < {opts.min_height_m} m"] += 1
                continue
            parts = _clean(fp, opts.simplify_tolerance_m)
            area_before += fp.area
            parts_kept = [p for p in parts if p.area >= opts.min_footprint_area_m2]
            if not parts_kept:
                excluded[f"footprint < {opts.min_footprint_area_m2} m2 or invalid"] += 1
                continue
            area_after += sum(p.area for p in parts_kept)
            base_tp.append(rb.z_min)
            if rb.measured_height is not None:
                h_diff.append(height - rb.measured_height)
            else:
                n_no_mh += 1
            n_kept += 1
            if len(parts_kept) > 1:
                n_split += 1
            for k, part in enumerate(parts_kept):
                name = rb.gml_id if len(parts_kept) == 1 else f"{rb.gml_id}_p{k}"
                assumptions = [
                    f"flat terrain: base at TP {rb.z_min:.2f} m placed on z=0",
                    f"base extended {BURY_DEPTH} m below ground to avoid coincident faces",
                ]
                if rb.measured_height is None:
                    assumptions.append(f"no measuredHeight in source; LOD1 height {height:.2f} m used as given")
                if len(parts_kept) > 1:
                    assumptions.append(f"footprint split into {len(parts_kept)} parts")
                buildings.append(Building(
                    name=name, mesh=extrude(part, -BURY_DEPTH, height), footprint=part,
                    height=height, source=f"{source_label}:{rb.source_file}", assumptions=assumptions))

    hs = np.array([b.height for b in buildings]) if buildings else np.zeros(0)
    stats: dict[str, object] = {
        "files": [p.name for p in files],
        "n_buildings_read": n_read,
        "n_buildings_kept": n_kept,
        "n_solids": len(buildings),
        "n_split_footprints": n_split,
        "excluded": dict(excluded),
        "height_m": _summary(hs),
        "base_elevation_tp_m": _summary(np.array(base_tp)),
        "lod1_minus_measuredHeight_m": _summary(np.array(h_diff)),
        # LOD1 height not backed by a measured height (PLATEAU then uses a uniform default)
        "n_without_measuredHeight": n_no_mh,
        "footprint_area_change_by_cleaning_pct": round(100 * (area_after - area_before) / area_before, 3)
        if area_before else None,
        "options": opts.model_dump(),
    }
    return SiteModel(buildings=buildings, terrain="flat"), stats


def _summary(a: np.ndarray) -> dict[str, float] | None:
    if a.size == 0:
        return None
    q = np.percentile(a, [5, 50, 95])
    return {"n": int(a.size), "min": round(float(a.min()), 3), "p5": round(float(q[0]), 3),
            "median": round(float(q[1]), 3), "p95": round(float(q[2]), 3), "max": round(float(a.max()), 3)}
