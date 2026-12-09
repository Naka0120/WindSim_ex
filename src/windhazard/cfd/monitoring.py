"""Automatic monitor points (probes recorded every iteration).

Region-agnostic: points are derived from the building data (``SiteModel``), the evaluation
area, the wind direction and, optionally, a preliminary map result - never from
region-specific coordinates. Categories (MonitoringConfig.categories):

- narrow_spaces: gaps between buildings and re-entrant notches narrower than
  ``narrow_space_max_width_m`` (the centre of the largest inscribed circle), at the evaluation
  height and at fractions of the building height (numerical blow-ups started high up in a
  narrow notch, USJ 2026-12-01)
- corners: the two lateral extremes (with respect to the flow) of the tallest buildings,
  offset outwards - the separation corners
- wakes: downstream of the tallest buildings at multiples of their height
- open: points of the evaluation area farthest from any building (stable reference)
- high_speed / high_sigma: local maxima of |U| / of the iteration std in a preliminary map CSV

Monitoring is mainly inside the evaluation area; outside it only buildings at least
``outside_min_building_height_m`` tall (narrow spaces, corners) are monitored, as places where
a numerical blow-up can start. Points inside buildings are dropped here; whether each point
lies in a fluid cell of the actual mesh is checked with OpenFOAM after meshing
(:func:`parse_probe_check`). The points are only recorded: the convergence criteria are not
changed (``use_for_convergence`` must stay false).
"""

from __future__ import annotations

import csv
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import Point, Polygon
from shapely.ops import polylabel

from ..config import MonitoringConfig, NotchRefinement
from ..geometry.model import SiteModel
from .abl import flow_vector, rotate_xy

CATEGORY_ORDER = ("narrow_spaces", "high_sigma", "high_speed", "corners", "wakes", "open")


@dataclass
class MonitorPoint:
    name: str
    category: str
    x: float                 # local frame (x east, y north) [m]
    y: float
    z_agl: float             # height above ground [m]
    inside_evaluation_area: bool
    source: str              # "geometry" | "preliminary_result"
    note: str = ""


@dataclass
class _Site:
    """Horizontal location with the heights to monitor there."""
    category: str
    x: float
    y: float
    heights: list[float]
    score: float
    inside: bool
    source: str
    note: str


@dataclass
class MonitorPlan:
    points: list[MonitorPoint]
    stats: dict[str, object] = field(default_factory=dict)

    def to_json(self) -> dict[str, object]:
        return {"points": [asdict(p) for p in self.points], "stats": self.stats}


def _largest(geom: shapely.Geometry) -> Polygon | None:
    parts = [g for g in getattr(geom, "geoms", [geom]) if isinstance(g, Polygon) and not g.is_empty]
    return max(parts, key=lambda g: g.area) if parts else None


def _narrow_space_sites(site: SiteModel, ea: Polygon, opts: MonitoringConfig, eval_h: float) -> list[_Site]:
    from shapely.strtree import STRtree

    from .domain import notch_polygons

    w = opts.narrow_space_max_width_m
    fps = site.footprints()
    tree = STRtree(fps)
    out: list[_Site] = []

    def keep(c: Point, h: float) -> bool | None:
        inside = bool(ea.contains(c))
        if not inside and not (opts.outside_evaluation_area and h >= opts.outside_min_building_height_m):
            return None
        return inside

    def heights(h: float) -> list[float]:
        return [eval_h] + [f * h for f in opts.narrow_space_height_fractions if f * h > eval_h + 1.0]

    # gaps between two buildings: centre of the strip where both footprints, grown by half the
    # gap width (+ a small margin), overlap - i.e. the middle of the gap itself
    for i, f in enumerate(fps):
        for j in tree.query(f.buffer(w)):
            j = int(j)
            if j <= i:
                continue
            d = f.distance(fps[j])
            if not 0 < d < w:
                continue
            r = d / 2 + max(0.25, 0.1 * d)
            strip = f.buffer(r).intersection(fps[j].buffer(r))
            strip = _largest(strip.difference(shapely.union_all([fps[k] for k in tree.query(strip)])))
            if strip is None:
                continue
            c = polylabel(strip, tolerance=0.05)
            h = min(site.buildings[i].height, site.buildings[j].height)
            inside = keep(c, h)
            if inside is None:
                continue
            out.append(_Site("narrow_spaces", c.x, c.y, heights(h), h, inside, "geometry",
                             f"gap between buildings, width {d:.1f} m, lower building {h:.1f} m"))

    # notches of one footprint: centre of the largest inscribed circle
    def add(poly: Polygon, h: float, kind: str) -> None:
        if poly is None or poly.area < opts.narrow_space_min_area_m2:
            return
        c = polylabel(poly, tolerance=0.1)
        inside = keep(c, h)
        if inside is None:
            return
        out.append(_Site("narrow_spaces", c.x, c.y, heights(h), h, inside, "geometry",
                         f"{kind}, width < {w:g} m, building height {h:.1f} m"))

    _, notches = notch_polygons(site, NotchRefinement(max_width_m=w, level=0, margin_m=0, height_margin_m=0,
                                                      min_area_m2=opts.narrow_space_min_area_m2))
    for n in notches:
        owner = max((site.buildings[j] for j in tree.query(n) if fps[j].distance(n) < 1e-6),
                    key=lambda b: b.height, default=None)
        add(n, owner.height if owner else 0.0, "notch")
    return out


def _tallest(site: SiteModel, ea: Polygon, opts: MonitoringConfig) -> list[tuple[object, bool]]:
    inside = sorted((b for b in site.buildings if b.footprint.intersects(ea)), key=lambda b: -b.height)
    out = [(b, True) for b in inside[: opts.n_tallest_buildings]]
    if opts.outside_evaluation_area:
        outside = sorted((b for b in site.buildings if not b.footprint.intersects(ea)
                          and b.height >= opts.outside_min_building_height_m), key=lambda b: -b.height)
        out += [(b, False) for b in outside[: opts.n_tallest_buildings]]
    return out


def _corner_wake_sites(site: SiteModel, ea: Polygon, opts: MonitoringConfig, direction: float,
                       heights: list[float]) -> tuple[list[_Site], list[_Site]]:
    fx, fy = flow_vector(direction)
    nx, ny = -fy, fx                      # crosswind unit vector
    corners, wakes = [], []
    for b, inside in _tallest(site, ea, opts):
        xy = np.asarray(b.footprint.exterior.coords)
        s = xy @ np.array([fx, fy]); n = xy @ np.array([nx, ny])
        for sign, i in ((1, int(np.argmax(n))), (-1, int(np.argmin(n)))):
            x = xy[i, 0] + sign * opts.corner_offset_m * nx
            y = xy[i, 1] + sign * opts.corner_offset_m * ny
            corners.append(_Site("corners", x, y, heights, b.height, inside or bool(ea.contains(Point(x, y))),
                                 "geometry", f"separation corner of a {b.height:.1f} m building"))
        if not inside:
            continue                       # wakes are monitored for buildings in the evaluation area
        c = b.footprint.centroid
        sc = c.x * fx + c.y * fy
        for k in opts.wake_distances_H:
            d = s.max() - sc + k * b.height
            x, y = c.x + d * fx, c.y + d * fy
            wakes.append(_Site("wakes", x, y, heights, b.height, bool(ea.contains(Point(x, y))), "geometry",
                               f"{k:g} H downstream of a {b.height:.1f} m building"))
    return corners, wakes


def _open_sites(site: SiteModel, ea: Polygon, opts: MonitoringConfig, heights: list[float]) -> list[_Site]:
    if opts.n_open == 0:
        return []
    x0, y0, x1, y1 = ea.bounds
    res = max(2.0, (x1 - x0) / 200)
    X, Y = np.meshgrid(np.arange(x0 + res / 2, x1, res), np.arange(y0 + res / 2, y1, res))
    ok = shapely.contains_xy(ea, X, Y)
    pts = shapely.points(X[ok], Y[ok])
    u = shapely.union_all(site.footprints()) if site.buildings else None
    dist = shapely.distance(u, pts) if u is not None else np.full(len(pts), 1e9)
    order = np.argsort(-dist)
    return [_Site("open", float(X[ok][i]), float(Y[ok][i]), heights, float(dist[i]), True, "geometry",
                  f"{dist[i]:.0f} m from the nearest building") for i in order[: 50 * max(opts.n_open, 1)]]


def read_map_csv(path: Path) -> dict[str, np.ndarray]:
    with open(path, newline="") as fh:
        r = csv.DictReader(fh)
        rows = list(r)
    cols: dict[str, np.ndarray] = {}
    for k in (rows[0].keys() if rows else []):
        cols[k] = np.array([float(v) if v not in ("", None) else np.nan for v in (row[k] for row in rows)])
    return cols


def _local_maxima(x: np.ndarray, y: np.ndarray, v: np.ndarray, radius: float) -> np.ndarray:
    """True where v is the maximum within ``radius`` (map CSVs are on a regular grid)."""
    from scipy import ndimage

    xs, ys = np.unique(x), np.unique(y)
    res = float(np.min(np.diff(xs))) if xs.size > 1 else 1.0
    ix = np.rint((x - xs[0]) / res).astype(int); iy = np.rint((y - ys[0]) / res).astype(int)
    g = np.full((iy.max() + 1, ix.max() + 1), -np.inf)
    g[iy, ix] = np.where(np.isfinite(v), v, -np.inf)
    r = max(1, int(round(radius / res)))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    mx = ndimage.maximum_filter(g, footprint=(xx**2 + yy**2) <= r * r, mode="constant", cval=-np.inf)
    return np.isfinite(v) & (g[iy, ix] >= mx[iy, ix])


def _result_sites(path: Path, ea: Polygon, opts: MonitoringConfig, heights: list[float]) -> list[_Site]:
    c = read_map_csv(path)
    if "x_local_m" not in c:
        raise ValueError(f"{path}: not a map CSV of this system (no x_local_m column)")
    x, y = c["x_local_m"], c["y_local_m"]
    out: list[_Site] = []
    for cat, col, n in (("high_speed", next((k for k in ("V_iter_mean_m_s", "V_m_s") if k in c), None), opts.n_high_speed),
                        ("high_sigma", "sigma_V_iter_m_s" if "sigma_V_iter_m_s" in c else None, opts.n_high_sigma)):
        if col is None or n == 0 or not getattr(opts.categories, cat):
            continue
        v = c[col]
        ok = np.isfinite(v) & shapely.contains_xy(ea, x, y)
        peak = _local_maxima(x, y, v, opts.result_peak_radius_m) & ok
        idx = np.where(peak)[0][np.argsort(-v[peak])]
        for i in idx[: 20 * max(n, 1)]:
            out.append(_Site(cat, float(x[i]), float(y[i]), heights, float(v[i]), True, "preliminary_result",
                             f"local maximum (r = {opts.result_peak_radius_m:g} m) of {col} = {v[i]:.3g} "
                             f"in {path.name}"))
    return out


def plan_monitor_points(site: SiteModel, ea: Polygon, direction: float, eval_h: float,
                        opts: MonitoringConfig, base_dir: Path | None = None) -> MonitorPlan:
    """Monitor points in the local frame (see module docstring). Points inside a building
    (below its roof) are dropped; the actual-mesh fluid check is done after meshing."""
    heights = [eval_h] + sorted(h for h in opts.heights_m if h > eval_h)
    # plan max_points plus a reserve (in priority order); the mesh check keeps the first
    # max_points that lie in fluid cells
    n_plan = int(round(opts.max_points * (1 + opts.reserve_fraction)))
    cand: dict[str, list[_Site]] = {k: [] for k in CATEGORY_ORDER}
    prelim: dict[str, str] | None = None
    cat = opts.categories
    if cat.narrow_spaces:
        cand["narrow_spaces"] = _narrow_space_sites(site, ea, opts, eval_h)
    corners, wakes = _corner_wake_sites(site, ea, opts, direction, heights) if (cat.corners or cat.wakes) else ([], [])
    cand["corners"] = corners if cat.corners else []
    cand["wakes"] = wakes if cat.wakes else []
    if cat.open:
        cand["open"] = _open_sites(site, ea, opts, heights)
    if opts.preliminary_result and (cat.high_speed or cat.high_sigma):
        p = Path(opts.preliminary_result)
        if not p.is_absolute() and base_dir is not None:
            p = base_dir / p
        if not p.is_file():
            raise FileNotFoundError(f"monitoring.preliminary_result not found: {p}")
        import hashlib

        prelim = {"path": str(p), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
        for s in _result_sites(p, ea, opts, heights):
            cand[s.category].append(s)

    fps = site.footprints()
    from shapely.strtree import STRtree
    tree = STRtree(fps) if fps else None

    def solid(x: float, y: float, z: float) -> bool:
        if tree is None:
            return False
        pt = Point(x, y)
        return any(fps[j].buffer(0.5).contains(pt) and z < site.buildings[j].height + 0.5
                   for j in tree.query(pt.buffer(0.5)))

    accepted: list[_Site] = []
    points: list[MonitorPoint] = []
    stats: dict[str, object] = {"candidates": {k: len(v) for k, v in cand.items()}, "accepted": {},
                                "dropped_inside_building": 0, "preliminary_result": prelim}
    n_out = 0
    # candidates per category by score; inside and outside the evaluation area alternate so the
    # (capped) outside points - tall buildings where a blow-up can start - are not crowded out
    def interleave(v: list[_Site]) -> list[_Site]:
        ins = sorted((s for s in v if s.inside), key=lambda s: -s.score)
        outs = sorted((s for s in v if not s.inside), key=lambda s: -s.score)
        out: list[_Site] = []
        for i in range(max(len(ins), len(outs))):
            out += ins[i:i + 1] + outs[i:i + 1]
        return out

    queues = {k: interleave(v) for k, v in cand.items()}
    limits = {k: opts.max_points_per_category for k in CATEGORY_ORDER}
    share_cap = int(math.floor(opts.max_category_share * n_plan))   # points per category
    limits.update(open=opts.n_open, high_speed=min(opts.n_high_speed, opts.max_points_per_category),
                  high_sigma=min(opts.n_high_sigma, opts.max_points_per_category))
    n_cat = {k: 0 for k in CATEGORY_ORDER}
    n_pts = {k: 0 for k in CATEGORY_ORDER}
    skipped = {"outside_evaluation_area_cap": 0, "too_close_to_accepted_point": 0,
               "all_heights_inside_building": 0}
    open_spacing = max(4 * opts.min_spacing_m, 20.0)

    def take(name: str) -> bool:
        """Accept the next acceptable location of a category; False when none is left."""
        nonlocal n_out
        q = queues[name]
        while q:
            s = q.pop(0)
            if not s.inside and (not opts.outside_evaluation_area or n_out >= opts.max_points_outside):
                skipped["outside_evaluation_area_cap"] += 1
                continue
            # min_spacing_m to every accepted location; open points also keep a wider
            # spacing among themselves so they spread over the area
            if any(math.hypot(s.x - a.x, s.y - a.y) < (open_spacing if name == "open" == a.category
                                                         else opts.min_spacing_m) for a in accepted):
                skipped["too_close_to_accepted_point"] += 1
                continue
            hs = [h for h in s.heights if not solid(s.x, s.y, h)]
            stats["dropped_inside_building"] = int(stats["dropped_inside_building"]) + len(s.heights) - len(hs)  # type: ignore[arg-type]
            hs = hs[: max(0, min(n_plan - len(points), share_cap - n_pts[name]))]
            if not hs:
                skipped["all_heights_inside_building"] += 1
                continue
            accepted.append(s)
            n_cat[name] += 1
            n_pts[name] += len(hs)
            n_out += 0 if s.inside else 1
            for h in hs:
                points.append(MonitorPoint(f"{name}_{n_cat[name]:03d}_z{h:g}".replace(".", "p"), name,
                                           round(s.x, 3), round(s.y, 3), round(h, 3), s.inside, s.source, s.note))
            return True
        return False

    # balanced allocation: the next location always goes to the category with the fewest points
    # so far (ties: CATEGORY_ORDER), so a category with several heights per location (narrow
    # spaces) does not crowd out the others before they are exhausted
    active = [k for k in CATEGORY_ORDER if queues[k] and limits[k] > 0]
    while active and len(points) < n_plan:
        name = min(active, key=lambda k: (n_pts[k], CATEGORY_ORDER.index(k)))
        if n_cat[name] >= limits[name] or n_pts[name] >= share_cap or not take(name):
            active.remove(name)
    stats["accepted"] = dict(n_cat)
    stats["points_by_category"] = dict(n_pts)
    stats["points_inside_evaluation_area"] = sum(p.inside_evaluation_area for p in points)
    stats["points_outside_evaluation_area"] = sum(not p.inside_evaluation_area for p in points)
    stats["candidates_skipped"] = skipped
    stats["max_category_share"] = opts.max_category_share
    stats["selection_order"] = "fewest points first (category priority on ties): " + ", ".join(CATEGORY_ORDER)
    stats["n_points"] = len(points)
    stats["max_points"] = opts.max_points
    stats["n_reserve"] = max(0, len(points) - opts.max_points)
    stats["n_locations_outside_evaluation_area"] = n_out
    stats["use_for_convergence"] = opts.use_for_convergence
    return MonitorPlan(points, stats)


def to_cfd(points: list[MonitorPoint], phi: float, ground_z: float = 0.0) -> list[tuple[float, float, float]]:
    """Local frame -> CFD frame (flow = +x) coordinates."""
    if not points:
        return []
    x, y = rotate_xy(np.array([p.x for p in points]), np.array([p.y for p in points]), phi)
    return [(float(a), float(b), ground_z + p.z_agl) for a, b, p in zip(x, y, points)]


def probe_locations_text(pts: list[tuple[float, float, float]]) -> str:
    body = "\n".join(f"    ({x:.6g} {y:.6g} {z:.6g})" for x, y, z in pts)
    return f"probeLocations\n(\n{body}\n);\n"


def parse_probe_check(text: str) -> list[bool]:
    """Probe output file of a one-time probes run (time 0): True where the location was
    found in a cell. OpenFOAM writes -VGREAT (about -1.8e307) for locations outside the mesh."""
    rows = [ln.split() for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not rows:
        raise ValueError("probe check output has no data row")
    vals = rows[0][1:]
    return [abs(float(v)) < 1e300 for v in vals]


def monitor_statistics(times: np.ndarray, U: np.ndarray, points: list[dict[str, object]],
                       first_iteration: float, threshold: float) -> dict[str, object]:
    """Per monitor point: mean and std of |U| over iterations >= first_iteration (pseudo-time,
    not physical time), and the difference of the means of the two halves of that window.
    Recording only - not a convergence criterion."""
    sel = times >= first_iteration
    if sel.sum() < 2:
        return {"n_iterations": int(sel.sum()), "points": []}
    sp = np.linalg.norm(U[sel], axis=2)
    valid = np.all(np.abs(sp) < 1e30, axis=0)
    h = sp.shape[0] // 2
    out = []
    for j, p in enumerate(points):
        if j >= sp.shape[1]:
            break
        if not valid[j]:
            out.append({"name": p.get("name"), "valid": False})
            continue
        s = sp[:, j]
        out.append({"name": p.get("name"), "category": p.get("category"),
                    "inside_evaluation_area": p.get("inside_evaluation_area"),
                    "x": p.get("x"), "y": p.get("y"), "z_agl": p.get("z_agl"),
                    "mean": float(s.mean()), "std": float(s.std()),
                    "half_diff": float(s[h:].mean() - s[:h].mean()), "max": float(s.max())})
    ok = [o for o in out if o.get("valid", True)]
    return {"window": [float(times[sel][0]), float(times[sel][-1])], "n_iterations": int(sel.sum()),
            "note": "iterations are pseudo-time (SIMPLE), not physical time; not used for convergence",
            "n_points": len(out), "n_invalid": len(out) - len(ok),
            "n_std_above_threshold": sum(o["std"] > threshold for o in ok), "threshold_m_s": threshold,
            "points": out}
