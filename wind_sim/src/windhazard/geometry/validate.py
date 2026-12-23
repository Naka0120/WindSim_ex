"""Geometry quality checks run before meshing (requirements §5.1)."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

import numpy as np
import trimesh
from shapely.strtree import STRtree

from .model import SiteModel

OVERLAP_TOL_M2 = 0.01


@dataclass
class Issue:
    severity: str          # "error" | "warning" | "info"
    building: str
    check: str
    message: str


@dataclass
class QualityReport:
    issues: list[Issue] = field(default_factory=list)
    stats: dict[str, object] = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return not any(i.severity == "error" for i in self.issues)

    def add(self, severity: str, building: str, check: str, message: str) -> None:
        self.issues.append(Issue(severity, building, check, message))

    def to_dict(self) -> dict[str, object]:
        return {"ok": self.ok, "stats": self.stats, "issues": [asdict(i) for i in self.issues]}


def check_mesh(name: str, mesh: trimesh.Trimesh, report: QualityReport) -> None:
    if len(mesh.faces) == 0:
        report.add("error", name, "empty", "mesh has no faces")
        return
    areas = mesh.area_faces
    n_degen = int(np.sum(areas < 1e-10))
    if n_degen:
        report.add("error", name, "degenerate_faces", f"{n_degen} zero-area faces")
    if not mesh.is_watertight:
        report.add("error", name, "watertight", "surface is not closed (holes or non-manifold edges)")
    if not mesh.is_winding_consistent:
        report.add("error", name, "winding", "face winding is inconsistent")
    elif mesh.is_watertight and mesh.volume <= 0:
        report.add("error", name, "normals", "normals point inward (negative volume)")
    # self-intersection: approximate test via duplicate faces / broken volume consistency
    unique = trimesh.grouping.unique_rows(np.sort(mesh.faces, axis=1))[0]
    if len(unique) != len(mesh.faces):
        report.add("error", name, "duplicate_faces", f"{len(mesh.faces) - len(unique)} duplicate faces")


def validate_site(site: SiteModel, max_height: float) -> QualityReport:
    rep = QualityReport()
    names = [b.name for b in site.buildings]
    if len(set(names)) != len(names):
        rep.add("error", "*", "duplicate_names", "building names are not unique")
    for b in site.buildings:
        check_mesh(b.name, b.mesh, rep)
        if not (0 < b.height <= max_height):
            rep.add("error", b.name, "height", f"height {b.height} m outside (0, {max_height}]")
        if not b.footprint.is_valid:
            rep.add("error", b.name, "footprint", "footprint polygon is invalid (self-intersecting?)")
        for a in b.assumptions:
            rep.add("info", b.name, "assumption", a)
    # overlap / duplicate detection between buildings (footprint intersection)
    # (adjacent PLATEAU buildings share walls: touching / sub-OVERLAP_TOL slivers are ignored)
    fps = [b.footprint for b in site.buildings]
    tree = STRtree(fps)
    n_overlap = 0
    # an empty site (ABL verification without buildings) has nothing to compare; shapely 2.2
    # rejects an empty query list
    pairs = tree.query(fps, predicate="intersects") if fps else ([], [])
    for i, j in zip(*pairs, strict=True):
        if j <= i:
            continue
        bi, bj = site.buildings[i], site.buildings[j]
        inter = bi.footprint.intersection(bj.footprint).area
        if inter > OVERLAP_TOL_M2:
            n_overlap += 1
            smaller = min(bi.footprint.area, bj.footprint.area)
            sev = "error" if inter > 0.5 * smaller else "warning"
            rep.add(sev, f"{bi.name}/{bj.name}", "overlap",
                    f"footprints overlap by {inter:.2f} m2 (possible duplicate model)")
    rep.stats = {
        "n_buildings": len(site.buildings),
        "max_height_m": None if site.is_empty else site.max_height,
        "bounds_xy_m": site.bounds_xy() if site.buildings else None,
        "terrain": site.terrain,
        "n_overlapping_pairs": n_overlap,
    }
    return rep
