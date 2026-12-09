"""A-priori cell count of a snappyHexMesh mesh (resource check before meshing).

Model (generic geometry rules, no coefficients fitted to a region): every background
(blockMesh) cell ends up split into 8^L cells, L = the final refinement level of its volume.
The level of a point is the highest level of the refinement zones containing it:

* refinement regions (``mesh.refinement_boxes``, ``mesh.area_refinements`` and the closed
  gap / notch volumes): snappy splits a cell when its *centre* lies inside, level by level.
  A cell therefore reaches level L only if the centres of all its ancestors (levels 0..L-1)
  are inside. This rule is evaluated exactly in the vertical (graded background layers) and
  for boxes also horizontally; for the narrow-space prisms it is approximated by the pixel
  centre (their width is a few cells).
* building surfaces (``building_level`` max): snappy splits every cell cut by a wall or a
  roof. For walls at arbitrary positions a cut parent cell straddles the wall, i.e. the
  refined band reaches about half a parent cell (level L-1) to each side of the wall; the
  roof gives a slab of half a parent layer above and below the roof.
* transition shells: ``n_cells_between_levels`` cells of every intermediate level around
  each finer zone (square dilation: slightly overestimates).

Cells inside buildings are refined first and removed afterwards: ``cells_before_removal``
(snappy peak, snappy memory) counts them, ``cells`` (final mesh: solver memory, disk) does not.
Levels are evaluated on a horizontal raster (finest cell width, coarsened if too large) and
per background layer. The estimate is used with a safety margin (``mesh.cell_estimate_margin``,
see ``domain.build_domain``); its accuracy on meshed cases is recorded in docs/development_plan.md.
Not modelled: snapping/feature refinement, ``resolveFeatureAngle`` curvature refinement
(building_level min = max is assumed), grid-aligned walls (both neighbours cut: more cells).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from scipy import ndimage

if TYPE_CHECKING:
    from shapely.geometry import Polygon

    from .domain import Domain

MAX_PIXELS = 12_000_000


@dataclass
class CellEstimate:
    cells: int                                   # fluid cells after removing building interiors
    cells_before_removal: int                    # incl. cells inside buildings (snappy peak)
    by_level: dict[int, int] = field(default_factory=dict)   # fluid cells per level
    pixel_m: float = 0.0
    method: str = "level raster v2 (centre rule for regions, wall band + roof slab, transition shells)"

    def to_dict(self) -> dict[str, object]:
        return {"cells": self.cells, "cells_before_removal": self.cells_before_removal,
                "by_level": {str(k): v for k, v in sorted(self.by_level.items())},
                "pixel_m": self.pixel_m, "method": self.method}


@dataclass
class _Region:
    """Refinement region (cell-centre rule). tops[l]: per-pixel top where a level-l cell may
    exist horizontally (-inf elsewhere), for l = 1..level."""
    level: int
    tops: dict[int, np.ndarray]
    bottom: float


@dataclass
class _Band:
    """Zone counted by volume overlap (surface bands, transition shells)."""
    level: int
    top: np.ndarray
    bottom: np.ndarray | float


def _raster(polys: list[tuple["Polygon", float]], shape: tuple[int, int], transform: object,
            all_touched: bool = False) -> np.ndarray:
    """Max of the values of the polygons covering each pixel centre (-inf elsewhere)."""
    from rasterio.features import rasterize

    out = np.full(shape, -np.inf, dtype=np.float32)
    shapes = [(p, float(v)) for p, v in sorted(polys, key=lambda t: t[1]) if not p.is_empty]
    if shapes:   # ascending: the largest value wins where polygons overlap
        rasterize(shapes, out=out, transform=transform, all_touched=all_touched)
    return out


def _centre_mask(c: np.ndarray, origin: float, size0: float, lo: float, hi: float, level: int) -> np.ndarray:
    """Pixels (centres c) whose ancestors at levels 0..level-1 all have centres in [lo, hi]."""
    ok = np.ones(c.shape, dtype=bool)
    for m in range(level):
        h = size0 / 2**m
        cm = origin + (np.floor((c - origin) / h) + 0.5) * h
        ok &= (cm >= lo) & (cm <= hi)
    return ok


def _ancestor_centres(lo: float, hi: float, level: int) -> tuple[np.ndarray, np.ndarray]:
    """For the 2^level sub-intervals of a layer: max and min of their ancestors' centres."""
    n = 2**level
    j = np.arange(n)
    cmax = np.full(n, -np.inf)
    cmin = np.full(n, np.inf)
    for m in range(level):
        k = 2**m
        idx = j // (n // k)
        c = lo + (idx + 0.5) * (hi - lo) / k
        cmax, cmin = np.maximum(cmax, c), np.minimum(cmin, c)
    return cmax, cmin


def estimate(dom: "Domain", n_between: int, max_pixels: int = MAX_PIXELS) -> CellEstimate:
    from rasterio.transform import from_origin
    from shapely.geometry import MultiPolygon, Polygon

    dx = (dom.xmax - dom.xmin) / dom.nx
    zf = dom.z_faces()
    z0 = dom.zmin
    levels = [b.level for b in dom.refinement_boxes] + [lv for lv, _, _ in dom.narrow_prisms_cfd]
    if dom.footprints_cfd:
        levels.append(dom.building_level[1])
    lmax = max([0, *levels])

    k = 2**lmax
    while k > 1 and dom.nx * dom.ny * k * k > max_pixels:
        k //= 2
    p = dx / k
    shape = (dom.ny * k, dom.nx * k)                  # rows: y from ymax downwards
    tr = from_origin(dom.xmin, dom.ymax, p, p)
    xc = dom.xmin + (np.arange(shape[1]) + 0.5) * p
    yc = dom.ymax - (np.arange(shape[0]) + 0.5) * p

    regions: list[_Region] = []
    for b in dom.refinement_boxes:
        tops = {}
        for lv in range(1, b.level + 1):
            mx = _centre_mask(xc, dom.xmin, dx, b.min[0], b.max[0], lv)
            my = _centre_mask(yc, dom.ymin, dx, b.min[1], b.max[1], lv)
            t = np.full(shape, -np.inf, dtype=np.float32)
            t[np.ix_(my, mx)] = b.max[2]
            tops[lv] = t
        regions.append(_Region(b.level, tops, b.min[2]))
    by_lv: dict[int, list[tuple["Polygon", float]]] = {}
    for lv, poly, top_h in dom.narrow_prisms_cfd:
        by_lv.setdefault(lv, []).append((poly, top_h))
    for lv, polys in by_lv.items():
        t = _raster(polys, shape, tr)
        regions.append(_Region(lv, {m: t for m in range(1, lv + 1)}, z0 - 1.0))

    bands: list[_Band] = []
    solid = np.zeros(shape, dtype=np.float32)        # building height above ground per pixel
    if dom.footprints_cfd:
        hb = _raster(list(dom.footprints_cfd), shape, tr)
        solid = np.where(np.isfinite(hb), hb - z0, 0.0).astype(np.float32)
        ls = dom.building_level[1]
        half = dx / 2 ** max(ls - 1, 0) / 2                     # half a parent cell
        rings = []
        for f, h in dom.footprints_cfd:
            r = f.buffer(half, join_style="mitre").difference(f.buffer(-half, join_style="mitre"))
            if isinstance(r, (Polygon, MultiPolygon)) and not r.is_empty:
                rings.append((r, h))
        wall = _raster(rings, shape, tr, all_touched=True)
        # half a parent layer at the roof height of each pixel
        sizes = np.diff(zf)
        idx = np.clip(np.searchsorted(zf, np.where(np.isfinite(hb), hb, z0)) - 1, 0, len(sizes) - 1)
        roof_half = (sizes[idx] / 2 ** max(ls - 1, 0) / 2).astype(np.float32)
        wall_top = np.where(np.isfinite(wall), wall + roof_half, -np.inf).astype(np.float32)
        bands.append(_Band(ls, wall_top, z0 - 1.0))
        roof = np.where(np.isfinite(hb), hb + roof_half, -np.inf).astype(np.float32)
        bands.append(_Band(ls, roof, np.where(np.isfinite(hb), hb - roof_half, np.inf).astype(np.float32)))

    # transition shells around every zone (regions: their finest-level footprint)
    shells: list[_Band] = []
    zones = [(r.level, r.tops[r.level], r.bottom) for r in regions] + [(b.level, b.top, b.bottom) for b in bands]
    for lv0, top, bottom in zones:
        if not np.isfinite(top).any():
            continue
        tl = _layer_size(zf, float(top[np.isfinite(top)].max()))
        dist = vert = 0.0
        for lv in range(lv0 - 1, 0, -1):
            dist += n_between * dx / 2**lv
            vert += n_between * tl / 2**lv
            r = math.ceil(dist / p)
            t = _dilate(top, r)
            if isinstance(bottom, np.ndarray):
                b = -_dilate(-np.where(np.isfinite(bottom), bottom, np.inf), r) - vert
            else:
                b = bottom - vert
            shells.append(_Band(lv, np.where(np.isfinite(t), t + vert, -np.inf).astype(np.float32), b))
    bands += shells

    # merge ground-based zones per level (coverage is monotone in the top height)
    reg_top: dict[int, np.ndarray] = {}
    reg_elev: list[tuple[int, np.ndarray, float]] = []
    for r in regions:
        for lv, t in r.tops.items():
            if r.bottom <= z0:
                reg_top[lv] = t if lv not in reg_top else np.maximum(reg_top[lv], t)
            else:
                reg_elev.append((lv, t, r.bottom))
    band_top: dict[int, np.ndarray] = {}
    band_elev: list[_Band] = []
    for b in bands:
        if not isinstance(b.bottom, np.ndarray) and b.bottom <= z0:
            band_top[b.level] = b.top if b.level not in band_top else np.maximum(band_top[b.level], b.top)
        else:
            band_elev.append(b)

    ppc = k * k
    total_all = total_fluid = 0.0
    by_level = np.zeros(lmax + 1)
    for i in range(dom.nz):
        lo, hi = float(zf[i]), float(zf[i + 1])
        dz = hi - lo
        cov = [np.ones(shape, dtype=np.float32)] + [np.zeros(shape, dtype=np.float32) for _ in range(lmax)]
        for lv, t in reg_top.items():
            cmax, _ = _ancestor_centres(lo, hi, lv)
            cs = np.sort(cmax)
            cov[lv] = np.maximum(cov[lv], (np.searchsorted(cs, t, side="left") / cs.size).astype(np.float32))
        for lv, t, bot in reg_elev:
            cmax, cmin = _ancestor_centres(lo, hi, lv)
            ok = cmin > bot
            cs = np.sort(cmax[ok])
            if cs.size:
                cov[lv] = np.maximum(cov[lv], (np.searchsorted(cs, t, side="left") / cmax.size).astype(np.float32))
        for lv, t in band_top.items():
            cov[lv] = np.maximum(cov[lv], np.clip((np.minimum(t, hi) - lo) / dz, 0.0, 1.0))
        for b in band_elev:
            f = np.clip((np.minimum(b.top, hi) - np.maximum(b.bottom, lo)) / dz, 0.0, 1.0)
            cov[b.level] = np.maximum(cov[b.level], f)
        for lv in range(lmax - 1, 0, -1):            # a finer level implies the coarser ones
            cov[lv] = np.maximum(cov[lv], cov[lv + 1])
        fluid = 1.0 - np.clip((solid - (lo - z0)) / dz, 0.0, 1.0)
        for lv in range(lmax + 1):
            n = (cov[lv] - (cov[lv + 1] if lv < lmax else 0.0)) * 8.0**lv
            total_all += float(n.sum()) / ppc
            nf = float((n * fluid).sum()) / ppc
            total_fluid += nf
            by_level[lv] += nf
    return CellEstimate(cells=int(round(total_fluid)), cells_before_removal=int(round(total_all)),
                        by_level={lv: int(round(v)) for lv, v in enumerate(by_level) if v > 0.5},
                        pixel_m=p)


def _layer_size(zf: np.ndarray, z: float) -> float:
    i = int(np.clip(np.searchsorted(zf, z) - 1, 0, len(zf) - 2))
    return float(zf[i + 1] - zf[i])


def _dilate(top: np.ndarray, r: int) -> np.ndarray:
    """Square (Chebyshev) grey dilation by r pixels; -inf stays absent."""
    if r <= 0:
        return top
    return ndimage.maximum_filter(top, size=2 * r + 1, mode="constant", cval=-np.inf)
