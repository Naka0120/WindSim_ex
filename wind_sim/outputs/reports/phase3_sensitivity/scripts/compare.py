"""Phase 3 sensitivity comparison (mesh dependence, z0) on the common 1.5 m evaluation grid.

Iterations are SIMPLE pseudo-time: iteration means / stds are NOT physical time statistics.
All runs are NOT CONVERGED by the (unchanged) residual criteria; values are provisional.

usage: compare.py <spec.json> <out dir>
spec: {"config": "config/usj.yaml", "direction": 270, "start": 2001, "end": 3000,
       "reference": {"name", "snap_dir", "inflow_1p5"},
       "variants": [{"name", "snap_dir", "inflow_1p5", "monitors": "<case>/postProcessing/monitors/0/U",
                     "case_json": "<case>/windhazard_case.json"}],
       "reference_monitors": {...same keys, optional, "note"}}
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import shapely
from scipy import ndimage

from windhazard.cfd.abl import local_to_cfd_angle, rotate_xy
from windhazard.cfd.checks import parse_probes
from windhazard.config import load_config
from windhazard.pipeline import prepare
from windhazard.postprocessing.sample import EvalGrid, read_raw_surface, to_grid
from windhazard.postprocessing.snapshots import snapshot_times
from windhazard.region.area import evaluation_area

spec = json.loads(Path(sys.argv[1]).read_text())
OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
cfg = load_config(spec["config"])
direction = float(spec["direction"]); phi = local_to_cfd_angle(direction)
site, frame = prepare(cfg, OUT / "tmp")
ea = evaluation_area(cfg, frame)
x0, y0, x1, y1 = ea.bounds
grid = EvalGrid.from_bbox(x0, x1, y0, y1, cfg.output.map_resolution)
fps = site.footprints()
X, Y = grid.centers()
inside = shapely.contains_xy(ea, X, Y)
fp_union = shapely.union_all(fps)
in_bld = shapely.contains_xy(fp_union, X, Y)
# distance to the nearest building (outside buildings), on the grid
dist = ndimage.distance_transform_edt(~in_bld) * grid.res
THR = cfg.output.unsteady_sigma_threshold
S, E = int(spec["start"]), int(spec["end"])


def stats(snap_dir, every=None):
    base = Path(snap_dir)
    ts = snapshot_times(base, S, E)
    if every:
        ts = [t for t in ts if t % every == 0]
    ref = None; Vs = []; Us = []
    for t in ts:
        c = read_raw_surface(base / str(t))
        if ref is None:
            ref = c
        u = np.column_stack([c["U_x"], c["U_y"], c["U_z"]])
        Us.append(u); Vs.append(np.linalg.norm(u, axis=1))
    V = np.array(Vs); h = (len(ts) + 1) // 2; um = np.mean(Us, axis=0)
    cols = {"x": ref["x"], "y": ref["y"], "z": ref["z"], "U_x": um[:, 0], "U_y": um[:, 1], "U_z": um[:, 2]}
    sf = to_grid(cols, phi, grid, fps, apply_mask=cfg.output.building_mask, vector="U",
                 extra={"m": V.mean(0), "s": V.std(0), "a": V[:h].mean(0), "b": V[h:].mean(0)})
    bad = ~inside | np.isnan(sf.speed)
    g = {k: np.where(bad, np.nan, sf.extras[k]) for k in "msab"}
    return {"times": ts, **g}


def dstats(d):
    d = d[np.isfinite(d)]
    a = np.abs(d)
    return {"n": int(d.size), "mean": float(d.mean()), "mean_abs": float(a.mean()), "median_abs": float(np.median(a)),
            "p95_abs": float(np.percentile(a, 95)), "max_abs": float(a.max())}


def caution(s):
    f = np.where(np.isfinite(s), s > THR, False)
    lab, n = ndimage.label(f)
    cl = [{"n": int((lab == i).sum()), "x": float(X[lab == i].mean()), "y": float(Y[lab == i].mean())}
          for i in range(1, n + 1)]
    return {"n_points": int(f.sum()), "area_m2": float(f.sum() * grid.res ** 2),
            "fraction": float(f.sum() / np.isfinite(s).sum()), "clusters": sorted(cl, key=lambda c: -c["n"])[:5]}


def strong(m, thr):
    f = np.where(np.isfinite(m), m >= thr, False)
    return {"threshold": thr, "area_m2": float(f.sum() * grid.res ** 2), "fraction": float(f.sum() / np.isfinite(m).sum()),
            "centroid": [float(X[f].mean()), float(Y[f].mean())] if f.any() else None}


def local_max_near_buildings(m, radius=6.0, size=9):
    """Local maxima of the mean speed within ``radius`` m of a building (corner / side accelerations)."""
    mm = np.where(np.isfinite(m), m, -1)
    peak = (mm == ndimage.maximum_filter(mm, size=size)) & np.isfinite(m) & (dist <= radius) & (mm > 0)
    return peak


def monitor_series(path, case_json, s, e):
    t, U = parse_probes(Path(path))
    sel = (t >= s) & (t <= e)
    pts = json.loads(Path(case_json).read_text())["monitors"]["points"]
    return t[sel].astype(int), np.linalg.norm(U[sel], axis=2), pts


ref = spec["reference"]
R = stats(ref["snap_dir"]); R100 = stats(ref["snap_dir"], 100)
res = {"note": "iterations are SIMPLE pseudo-time: iteration means/stds are not physical time statistics; "
               "all runs NOT CONVERGED by the unchanged residual criteria; provisional values",
       "window": [S, E], "grid_res_m": grid.res, "n_eval_points": int(inside.sum()),
       "reference": {"name": ref["name"], "n_snapshots": len(R["times"]), "interval": int(np.diff(R["times"]).min()),
                     "n_snapshots_every_100": len(R100["times"])},
       "variants": {}}
fig, axs = plt.subplots(len(spec["variants"]) + 1, 3, figsize=(16, 5.2 * (len(spec["variants"]) + 1)))
vm = cfg.output.vmax or 14.0


def panel(ax, a, title, cmap="viridis", vmin=0, vmax=vm):
    im = ax.imshow(np.flipud(a), extent=[x0, x1, y0, y1], cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_title(title, fontsize=9); plt.colorbar(im, ax=ax, shrink=0.8)


panel(axs[0, 0], R["m"], f"{ref['name']}: mean |U| [m/s]")
panel(axs[0, 1], R["s"], f"{ref['name']}: σ_V [m/s]", "magma", 0, 0.8)
panel(axs[0, 2], R["m"] / ref["inflow_1p5"], f"{ref['name']}: mean |U| / inflow U(1.5 m)", "viridis", 0, 1.2)
for k, v in enumerate(spec["variants"], 1):
    Vv = stats(v["snap_dir"]); V100 = stats(v["snap_dir"], 100)
    both = np.isfinite(R["m"]) & np.isfinite(Vv["m"])
    only_ref = np.isfinite(R["m"]) & ~np.isfinite(Vv["m"]) & inside & ~in_bld
    only_var = ~np.isfinite(R["m"]) & np.isfinite(Vv["m"]) & inside & ~in_bld
    d = np.where(both, Vv["m"] - R["m"], np.nan)
    rel = np.where(both & (R["m"] > 1.0), d / R["m"], np.nan)
    amp_r, amp_v = R["m"] / ref["inflow_1p5"], Vv["m"] / v["inflow_1p5"]
    da = np.where(both, amp_v - amp_r, np.nan)
    by_dist = {}
    for lo, hi in ((0, 4), (4, 10), (10, 30), (30, 1e9)):
        sel = both & (dist > lo) & (dist <= hi)
        by_dist[f"{lo}-{hi if hi < 1e9 else 'inf'} m"] = dstats(np.where(sel, d, np.nan)) if sel.any() else None
    # local maxima near buildings in the reference, compared at the same grid point and within 4 m
    pk = local_max_near_buildings(R["m"])
    vmax_near = ndimage.maximum_filter(np.where(np.isfinite(Vv["m"]), Vv["m"], -1), size=5)
    pk_ok = pk & (vmax_near > 0)
    corner = {"n_peaks": int(pk_ok.sum()),
              "ref_mean": float(R["m"][pk_ok].mean()), "var_mean_within_4m": float(vmax_near[pk_ok].mean()),
              "diff_within_4m": dstats(vmax_near[pk_ok] - R["m"][pk_ok]),
              "rel_diff_within_4m_mean": float(np.mean((vmax_near[pk_ok] - R["m"][pk_ok]) / R["m"][pk_ok])),
              "top10_ref": sorted([{"x": float(X[i]), "y": float(Y[i]), "ref": float(R["m"][i]),
                                    "var_within_4m": float(vmax_near[i])}
                                   for i in zip(*np.where(pk_ok))], key=lambda r: -r["ref"])[:10]}
    imax_r = np.nanargmax(R["m"]); imax_v = np.nanargmax(Vv["m"])
    out = {"n_snapshots": len(Vv["times"]), "n_snapshots_every_100": len(V100["times"]),
           "inflow_1p5_m_s": v["inflow_1p5"], "reference_inflow_1p5_m_s": ref["inflow_1p5"],
           "valid_points": {"both": int(both.sum()), "only_reference": int(only_ref.sum()),
                            "only_variant": int(only_var.sum()),
                            "note": "outside the building mask but without a sample on one grid (no fluid cell at "
                                    "1.5 m / interpolation gap, e.g. narrow gaps); building mask is identical"},
           "mean_diff_m_s": dstats(d), "mean_rel_diff": dstats(rel),
           "amplification_diff": dstats(da), "mean_diff_by_distance_to_building": by_dist,
           "max_mean": {"reference": [float(R["m"].flat[imax_r]), float(X.flat[imax_r]), float(Y.flat[imax_r])],
                        "variant": [float(Vv["m"].flat[imax_v]), float(X.flat[imax_v]), float(Y.flat[imax_v])]},
           "strong_wind_absolute": {str(t): {"reference": strong(R["m"], t), "variant": strong(Vv["m"], t)}
                                    for t in spec.get("strong_thresholds", [10.0, 12.0])},
           "strong_wind_amplification": {str(t): {"reference": strong(amp_r, t), "variant": strong(amp_v, t)}
                                         for t in spec.get("amplification_thresholds", [0.8, 1.0])},
           "local_maxima_near_buildings": corner,
           "sigma": {"reference": {"mean": float(np.nanmean(R["s"])), "p99": float(np.nanpercentile(R["s"], 99)),
                                   "max": float(np.nanmax(R["s"]))},
                     "variant": {"mean": float(np.nanmean(Vv["s"])), "p99": float(np.nanpercentile(Vv["s"], 99)),
                                 "max": float(np.nanmax(Vv["s"]))},
                     "variant_every_100": {"max": float(np.nanmax(V100["s"]))},
                     "reference_every_100": {"max": float(np.nanmax(R100["s"]))}},
           "caution": {"reference": caution(R["s"]), "variant": caution(Vv["s"]),
                       "reference_every_100": caution(R100["s"]), "variant_every_100": caution(V100["s"])},
           "halves_abs_diff": {"reference": dstats(R["b"] - R["a"]), "variant": dstats(Vv["b"] - Vv["a"])},
           "mean_every_100_vs_all": {"reference": dstats(R100["m"] - R["m"]), "variant": dstats(V100["m"] - Vv["m"])}}
    # monitors: every iteration in the window; std vs the map (same 20-iteration snapshots), sub-sampling
    if v.get("monitors"):
        t, Sv, pts = monitor_series(v["monitors"], v["case_json"], S, E)
        ev = np.array([shapely.contains_xy(ea, p["x"], p["y"]) and abs(p["z_agl"] - cfg.output.evaluation_height) < 1e-6
                       for p in pts])
        full = Sv.std(0)
        cats = sorted({p["category"] for p in pts})
        out["monitors"] = {
            "n_points": len(pts), "n_eval_1p5": int(ev.sum()), "iterations": [int(t[0]), int(t[-1]), int(len(t))],
            "by_category": {c: {"n": int(sum(p["category"] == c for p in pts)),
                                "mean_of_means": float(np.mean([Sv[:, j].mean() for j, p in enumerate(pts) if p["category"] == c])),
                                "std_median": float(np.median([full[j] for j, p in enumerate(pts) if p["category"] == c])),
                                "std_max": float(max(full[j] for j, p in enumerate(pts) if p["category"] == c))}
                            for c in cats},
            "n_std_gt_thr": int((full > THR).sum()),
            "subsample": {str(N): {"ratio_median": float(np.median((Sv[t % N == 0].std(0) / full)[full > 1e-3])),
                                   "ratio_min": float(np.min((Sv[t % N == 0].std(0) / full)[full > 1e-3])),
                                   "flag_changes": int(((Sv[t % N == 0].std(0) > THR) != (full > THR)).sum())}
                          for N in (20, 50, 100)},
            "halves_max_abs": float(np.abs(Sv[: len(t) // 2].mean(0) - Sv[len(t) // 2:].mean(0)).max()),
        }
        # location / interpolation: monitor (cell value) vs map (interpolated) at the same points, same snapshots
        from scipy.interpolate import griddata
        ok = np.isfinite(Vv["m"])
        q = np.array([[p["x"], p["y"]] for j, p in enumerate(pts) if ev[j]])
        mm = griddata(np.column_stack([X[ok], Y[ok]]), Vv["m"][ok], q, method="linear")
        snap = np.isin(t, Vv["times"])
        mon = Sv[snap][:, ev].mean(0)
        g = np.isfinite(mm)
        out["monitors"]["map_vs_monitor_mean_abs_diff"] = dstats(mm[g] - mon[g])
    res["variants"][v["name"]] = out
    panel(axs[k, 0], Vv["m"], f"{v['name']}: mean |U| [m/s]")
    panel(axs[k, 1], d, f"{v['name']} − {ref['name']}: mean |U| [m/s]", "RdBu_r", -2, 2)
    panel(axs[k, 2], Vv["m"] / v["inflow_1p5"], f"{v['name']}: mean |U| / inflow U(1.5 m)", "viridis", 0, 1.2)
fig.suptitle(f"{cfg.target.region_name} {direction:g}°, 1.5 m, iteration snapshots {S}-{E} "
             "(pseudo-time, NOT a physical time average; NOT CONVERGED)")
fig.tight_layout(); fig.savefig(OUT / "compare_maps.png", dpi=90); plt.close(fig)
(OUT / "compare.json").write_text(json.dumps(res, indent=1, default=float))
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("mean_diff_m_s", "valid_points", "max_mean")}
                  for k, v in res["variants"].items()}, indent=1, default=float))
