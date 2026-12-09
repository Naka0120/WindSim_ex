"""Computational domain sizing and background (blockMesh) grid design.

All quantities here are in the CFD frame: the local frame rotated so that the
flow is +x (see ``abl.local_to_cfd_angle``). Inlet = x_min, outlet = x_max.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import shapely
import trimesh
from shapely.geometry import Polygon
from shapely.geometry import box as shp_box

from ..config import Config, GapRefinement, NotchRefinement, RefinementBox
from ..geometry.model import SiteModel
from .abl import rotate_xy
from .cell_estimate import CellEstimate, estimate


class DomainError(ValueError):
    pass


def solve_grading(first: float, n: int, length: float) -> float:
    """Geometric ratio r with first*(r^n-1)/(r-1) == length (r>=1)."""
    if first * n >= length:  # uniform cells are already at least as fine
        return 1.0
    lo, hi = 1.0 + 1e-9, 2.0
    while first * (hi**n - 1) / (hi - 1) < length:
        hi *= 1.5
        if hi > 100:
            raise DomainError("vertical grading cannot be solved; increase vertical_cells")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if first * (mid**n - 1) / (mid - 1) < length:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@dataclass
class Domain:
    phi: float                                  # local -> CFD rotation [rad]
    H: float                                    # representative height [m]
    xmin: float
    xmax: float
    ymin: float
    ymax: float
    zmin: float
    zmax: float
    nx: int
    ny: int
    nz: int
    z_ratio: float                              # cell-to-cell ratio
    first_cell_height: float
    buildings_cfd: trimesh.Trimesh              # geometry in CFD frame
    refinement_boxes: list[RefinementBox]
    building_level: tuple[int, int]
    inside_point: tuple[float, float, float]
    blockage_ratio: float
    estimated_cells: int
    warnings: list[str] = field(default_factory=list)
    # closed refinement volumes for narrow spaces (CFD frame): (surface name, level, mesh)
    narrow_regions_cfd: list[tuple[str, int, trimesh.Trimesh]] = field(default_factory=list)
    # the same volumes as prisms (level, footprint polygon, top height) and the building
    # footprints with their heights, CFD frame; used by the cell estimate
    narrow_prisms_cfd: list[tuple[int, Polygon, float]] = field(default_factory=list)
    footprints_cfd: list[tuple[Polygon, float]] = field(default_factory=list)
    cell_estimate: "CellEstimate | None" = None
    cell_estimate_margin: float = 0.0
    gap_stats: dict[str, object] = field(default_factory=dict)
    notch_stats: dict[str, object] = field(default_factory=dict)

    @property
    def cells_before_removal_upper(self) -> int:
        """Upper estimate of the snappyHexMesh peak (before cells inside buildings are removed)."""
        if self.cell_estimate is None:
            return self.estimated_cells
        return math.ceil(self.cell_estimate.cells_before_removal * (1 + self.cell_estimate_margin))

    @property
    def expansion_ratio(self) -> float:
        """blockMesh simpleGrading value (last cell / first cell)."""
        return self.z_ratio ** (self.nz - 1)

    def z_faces(self) -> np.ndarray:
        r, h = self.z_ratio, self.first_cell_height
        if r == 1.0:
            return np.linspace(self.zmin, self.zmax, self.nz + 1)
        sizes = h * r ** np.arange(self.nz)
        sizes *= (self.zmax - self.zmin) / sizes.sum()
        return self.zmin + np.concatenate([[0.0], np.cumsum(sizes)])

    def min_ground_cell_center(self) -> float:
        """Smallest ground-adjacent cell-centre height after snappy refinement."""
        levels = [b.level for b in self.refinement_boxes if b.min[2] <= self.zmin]
        # narrow-space volumes reach below ground, so their level applies to ground cells too
        levels += [lv for lv, _, _ in self.narrow_prisms_cfd]
        max_level = max([0, *levels, self.building_level[1]])
        return self.first_cell_height / 2 ** max_level / 2

    def describe(self) -> dict[str, object]:
        return {
            "rotation_deg": math.degrees(self.phi), "H": self.H,
            "extent": [self.xmin, self.xmax, self.ymin, self.ymax, self.zmin, self.zmax],
            "cells_blockMesh": [self.nx, self.ny, self.nz],
            "first_cell_height": self.first_cell_height, "z_ratio": self.z_ratio,
            "blockage_ratio": self.blockage_ratio, "estimated_cells": self.estimated_cells,
            "cell_estimate": None if self.cell_estimate is None else {
                **self.cell_estimate.to_dict(), "margin": self.cell_estimate_margin,
                "cells_upper": self.estimated_cells,
                "cells_before_removal_upper": self.cells_before_removal_upper},
            "min_ground_cell_center": self.min_ground_cell_center(),
            "inside_point": self.inside_point, "warnings": self.warnings,
            "gap_refinement": self.gap_stats or None,
            "notch_refinement": self.notch_stats or None,
            "narrow_space_surfaces": [
                {"name": n, "level": lv, "volume_m3": round(float(abs(m.volume)))}
                for n, lv, m in self.narrow_regions_cfd],
        }


def _rotated_mesh(mesh: trimesh.Trimesh, phi: float) -> trimesh.Trimesh:
    m = mesh.copy()
    m.apply_transform(trimesh.transformations.rotation_matrix(phi, (0, 0, 1)))
    return m


def build_domain(cfg: Config, site: SiteModel, phi: float, eval_area: Polygon | None = None,
                 data_area: Polygon | None = None) -> Domain:
    """CFD domain in the CFD frame. ``eval_area`` (local frame) must fit inside;
    if omitted, a ``bbox_local`` target area is used. ``data_area`` (local frame) is
    needed only for ``mesh.area_refinements`` on the data extent."""
    d, m = cfg.domain, cfg.mesh
    warnings: list[str] = []
    if site.is_empty:
        # verification run without buildings: domain sized from domain.reference_height
        if d.reference_height is None:
            raise DomainError("empty site requires domain.reference_height")
        bmesh = trimesh.Trimesh()
        bx0 = by0 = bx1 = by1 = 0.0
        H = d.reference_height
    else:
        bmesh = _rotated_mesh(site.combined_mesh(), phi)
        (bx0, by0, _), (bx1, by1, _) = bmesh.bounds
        H = site.max_height

    xmin, xmax = bx0 - d.upstream_H * H, bx1 + d.downstream_H * H
    ymin, ymax = by0 - d.lateral_H * H, by1 + d.lateral_H * H
    zmin, zmax = site.ground_elevation, site.ground_elevation + H + d.top_H * H

    # the evaluation area must lie inside the domain with at least 2 cells margin
    ta = cfg.target.target_area
    if eval_area is None and ta is not None and ta.type == "bbox_local":
        eval_area = shp_box(ta.xmin, ta.ymin, ta.xmax, ta.ymax)  # type: ignore[arg-type]
    if eval_area is not None:
        ex, ey = eval_area.exterior.xy
        rx, ry = rotate_xy(np.asarray(ex, dtype=float), np.asarray(ey, dtype=float), phi)
        margin = 2 * m.base_cell_size
        if rx.min() - margin < xmin or rx.max() + margin > xmax or ry.min() - margin < ymin or ry.max() + margin > ymax:
            warnings.append("domain enlarged to contain the evaluation area")
        xmin, xmax = min(xmin, rx.min() - margin), max(xmax, rx.max() + margin)
        ymin, ymax = min(ymin, ry.min() - margin), max(ymax, ry.max() + margin)

    dx = m.base_cell_size
    nx, ny = math.ceil((xmax - xmin) / dx), math.ceil((ymax - ymin) / dx)
    # extend symmetrically so the cell size is exact
    xmax = xmin + nx * dx
    ycen = 0.5 * (ymin + ymax)
    ymin, ymax = ycen - ny * dx / 2, ycen + ny * dx / 2
    nz = m.vertical_cells
    r = solve_grading(m.first_cell_height, nz, zmax - zmin)

    # blockage ratio: projected frontal (y-z) silhouette of all buildings / domain cross-section.
    # Each building contributes its rotated y-extent x height; overlaps in projection are
    # counted once (union), so buildings hidden behind others do not add blockage.
    frontal = 0.0
    if not site.is_empty:
        sil = []
        for b in site.buildings:
            fy = np.asarray(b.footprint.exterior.xy, dtype=float)
            _, ry = rotate_xy(fy[0], fy[1], phi)
            sil.append(shp_box(float(ry.min()), 0.0, float(ry.max()), b.height))
        frontal = shapely.union_all(sil).area
    blockage = frontal / ((ymax - ymin) * (zmax - zmin))
    if blockage > d.max_blockage_ratio:
        warnings.append(f"blockage ratio {blockage:.3f} exceeds {d.max_blockage_ratio}")

    # inside point: inside the first background cell near the top corner (never in a building)
    zf_top = zmax - 0.37 * (zmax - zmin) / nz
    inside = (xmin + 0.513 * dx, ymin + 0.517 * dx, zf_top)

    dom = Domain(
        phi=phi, H=H, xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, zmin=zmin, zmax=zmax,
        nx=nx, ny=ny, nz=nz, z_ratio=r, first_cell_height=m.first_cell_height,
        buildings_cfd=bmesh,
        refinement_boxes=list(m.refinement_boxes) + _area_boxes(cfg, phi, zmin, eval_area, data_area),
        building_level=m.building_level, inside_point=inside, blockage_ratio=blockage,
        estimated_cells=0, warnings=warnings,
    )
    if not site.is_empty:
        prisms: list[tuple[int, Polygon, float]] = []
        surfaces, dom.gap_stats, dom.notch_stats = narrow_space_regions(site, m.gap_refinement, m.notch_refinement,
                                                                        prisms_out=prisms)
        dom.narrow_regions_cfd = [(n, lv, _rotated_mesh(mesh, phi)) for n, lv, mesh in surfaces]
        dom.narrow_prisms_cfd = [(lv, _rotated_polygon(pg, phi), top) for lv, pg, top in prisms]
        dom.footprints_cfd = [(_rotated_polygon(b.footprint, phi), site.ground_elevation + b.height)
                              for b in site.buildings]
    dom.cell_estimate = estimate(dom, m.n_cells_between_levels)
    dom.cell_estimate_margin = m.cell_estimate_margin
    # resource checks use the upper estimate (estimate + margin): never plan on an underestimate
    dom.estimated_cells = math.ceil(dom.cell_estimate.cells * (1 + m.cell_estimate_margin))
    if dom.estimated_cells > m.max_cells:
        raise DomainError(
            f"estimated cell count {dom.estimated_cells:,} (incl. margin {m.cell_estimate_margin:.0%}) exceeds "
            f"mesh.max_cells {m.max_cells:,}; coarsen the mesh or enlarge max_cells"
        )
    return dom


def _rotated_polygon(poly: Polygon, phi: float) -> Polygon:
    from shapely import affinity

    return affinity.rotate(poly, phi, origin=(0.0, 0.0), use_radians=True)


def _area_boxes(cfg: Config, phi: float, z0: float, eval_area: Polygon | None,
                data_area: Polygon | None) -> list[RefinementBox]:
    out = []
    for a in cfg.mesh.area_refinements:
        poly = eval_area if a.area == "evaluation_area" else data_area
        if poly is None:
            raise DomainError(f"mesh.area_refinements '{a.name}' needs the {a.area} polygon")
        g = poly.buffer(a.margin_m, join_style="mitre") if a.margin_m > 0 else poly
        x, y = g.exterior.xy
        rx, ry = rotate_xy(np.asarray(x, dtype=float), np.asarray(y, dtype=float), phi)
        out.append(RefinementBox(name=a.name, level=a.level,
                                 min=(float(rx.min()), float(ry.min()), z0 - 1.0),
                                 max=(float(rx.max()), float(ry.max()), z0 + a.z_max)))
    return out


def gap_regions(site: SiteModel, opts: GapRefinement) -> tuple[trimesh.Trimesh | None, dict[str, object]]:
    """Closed prisms (local frame) covering every gap narrower than ``opts.max_gap_m``
    between two buildings. Each gap region is the overlap of the two footprints grown by
    max_gap_m, grown by margin_m, from below ground to the lower roof + height_margin_m.
    Overlapping regions are merged (height = the highest of the merged regions) so the
    surfaces never intersect."""
    regions, widths = _gap_polygons(site, opts)
    if not regions:
        return None, {"n_gaps": 0}
    mesh, n, vol = _merge_extrude(regions)
    stats = {"n_gaps": len(regions), "n_regions": n, "volume_m3": round(vol),
             "gap_width_m": {"min": round(min(widths), 3), "max": round(max(widths), 3)},
             "max_gap_m": opts.max_gap_m, "level": opts.level}
    return mesh, stats


def _gap_polygons(site: SiteModel, opts: GapRefinement) -> tuple[list[tuple[Polygon, float]], list[float]]:
    """(region polygon, region top height) per building pair closer than max_gap_m."""
    from shapely.strtree import STRtree

    fps = [b.footprint for b in site.buildings]
    tree = STRtree(fps)
    g = opts.max_gap_m
    regions: list[tuple[Polygon, float]] = []
    widths = []
    for i, f in enumerate(fps):
        for j in tree.query(f.buffer(g)):
            if j <= i:
                continue
            d = f.distance(fps[j])
            if not 0 < d < g:
                continue
            r = f.buffer(g).intersection(fps[j].buffer(g))
            if opts.margin_m > 0:
                r = r.buffer(opts.margin_m)
            top = min(site.buildings[i].height, site.buildings[int(j)].height) + opts.height_margin_m
            regions.append((r, top))
            widths.append(d)
    return regions, widths


def notch_polygons(site: SiteModel, opts: NotchRefinement) -> tuple[list[tuple[Polygon, float]], list[Polygon]]:
    """Narrow re-entrant notches of each building footprint.

    notch = closing(footprint, disc of diameter max_width_m) - all footprints: the parts
    of the footprint's surroundings that a disc of that diameter cannot enter, i.e.
    openings narrower than max_width_m. Spaces between *different* buildings are the
    gap refinement's job and are excluded here by subtracting every footprint.
    Returns (region polygon grown by margin_m, region top height) and the bare notches."""
    from shapely.strtree import STRtree

    fps = [b.footprint for b in site.buildings]
    tree = STRtree(fps)
    r = opts.max_width_m / 2
    regions: list[tuple[Polygon, float]] = []
    notches: list[Polygon] = []
    for i, b in enumerate(site.buildings):
        f = b.footprint
        closed = f.buffer(r, quad_segs=16).buffer(-r, quad_segs=16)
        pocket = closed.difference(f)
        if pocket.is_empty:
            continue
        near = [fps[j] for j in tree.query(closed) if j != i]
        if near:
            pocket = pocket.difference(shapely.union_all(near))
        for p in getattr(pocket, "geoms", [pocket]):
            # area filter plus a thickness filter: drop slivers thinner than 0.5 m
            if not isinstance(p, Polygon) or p.area < opts.min_area_m2 or p.buffer(-0.25).is_empty:
                continue
            notches.append(p)
            g = p.buffer(opts.margin_m, join_style="mitre") if opts.margin_m > 0 else p
            regions.append((g, b.height + opts.height_margin_m))
    return regions, notches


def _merge_extrude(regions: list[tuple[Polygon, float]], parts_out: list[tuple[Polygon, float]] | None = None
                   ) -> tuple[trimesh.Trimesh, int, float]:
    """Union overlapping region polygons and extrude each merged part from below ground to
    the highest top of the regions it contains (so refinement surfaces never intersect)."""
    from shapely.strtree import STRtree

    from ..geometry.citygml import extrude

    merged = shapely.union_all([r for r, _ in regions])
    parts = list(getattr(merged, "geoms", [merged]))
    rtree = STRtree([r for r, _ in regions])
    meshes, vol = [], 0.0
    for part in parts:
        if not isinstance(part, Polygon) or part.area < 1e-6:
            continue
        h = max(regions[k][1] for k in rtree.query(part, predicate="intersects"))
        part = part.simplify(0.25, preserve_topology=True)
        meshes.append(extrude(part, -1.0, h))
        vol += part.area * (h + 1.0)
        if parts_out is not None:
            parts_out.append((part, h))
    return trimesh.util.concatenate(meshes), len(meshes), vol


def narrow_space_regions(site: SiteModel, gap: GapRefinement | None, notch: NotchRefinement | None,
                         prisms_out: list[tuple[int, Polygon, float]] | None = None) -> tuple[list[tuple[str, int, trimesh.Trimesh]], dict[str, object], dict[str, object]]:
    """Refinement surfaces for narrow gaps between buildings ("gaps") and narrow notches
    within a building footprint ("notches"), local frame.

    The two kinds are separate closed surfaces: merging them into one would raise a low gap
    region to the roof of a tall notched building next to it (one height per merged part)
    and refine far more volume than needed. Parts of a notch region already covered by a gap
    region of the same or a higher level reaching at least as high are removed from the
    notch region, so no space is described twice; where the two surfaces still overlap,
    snappyHexMesh refines each cell once to the higher level. Returns
    ([(surface name, level, closed mesh)], gap stats, notch stats). ``prisms_out`` receives the
    same volumes as (level, polygon, top height) prisms (bottom 1 m below ground)."""
    from shapely.strtree import STRtree

    surfaces: list[tuple[str, int, trimesh.Trimesh]] = []
    gap_stats: dict[str, object] = {}
    notch_stats: dict[str, object] = {}
    gap_regs: list[tuple[Polygon, float]] = []
    if gap is not None:
        gap_regs, widths = _gap_polygons(site, gap)
        gap_stats = {"n_gaps": len(gap_regs), "max_gap_m": gap.max_gap_m, "level": gap.level,
                     "margin_m": gap.margin_m, "height_margin_m": gap.height_margin_m}
        if gap_regs:
            parts: list[tuple[Polygon, float]] = []
            mesh, n, vol = _merge_extrude(gap_regs, parts)
            surfaces.append(("gaps", gap.level, mesh))
            if prisms_out is not None:
                prisms_out += [(gap.level, pg, h) for pg, h in parts]
            gap_stats.update({"gap_width_m": {"min": round(min(widths), 3), "max": round(max(widths), 3)},
                              "n_regions": n, "volume_m3": round(vol)})
    if notch is not None and notch.enabled:
        regs, bare = notch_polygons(site, notch)
        notch_stats = {"n_notches": len(bare), "max_width_m": notch.max_width_m, "level": notch.level,
                       "margin_m": notch.margin_m, "height_margin_m": notch.height_margin_m,
                       "min_area_m2": notch.min_area_m2, "notch_area_m2": round(sum(p.area for p in bare), 1)}
        covering = gap_regs if gap is not None and gap.level >= notch.level else []
        n_covered = 0
        if covering:
            ctree = STRtree([p for p, _ in covering])
            kept = []
            for p, top in regs:
                cov = [covering[k][0] for k in ctree.query(p) if covering[k][1] >= top]
                q = p.difference(shapely.union_all(cov)) if cov else p
                if q.is_empty or q.area < 1e-3:
                    n_covered += 1
                    continue
                kept.append((q, top))
            regs = kept
        notch_stats["n_regions_fully_inside_gap_regions"] = n_covered
        if regs:
            parts = []
            mesh, n, vol = _merge_extrude(regs, parts)
            surfaces.append(("notches", notch.level, mesh))
            if prisms_out is not None:
                prisms_out += [(notch.level, pg, h) for pg, h in parts]
            notch_stats.update({"n_regions": n, "volume_m3": round(vol)})
    return surfaces, gap_stats, notch_stats
