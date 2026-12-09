"""Iteration-snapshot statistics of |U| at 1.5 m (2001-3000, snapshots every 50 iterations) for the
notch-refined USJ 270 deg run, plus a check of the 50-iteration sampling with per-iteration probes.
No new computation: uses saved data only. Iterations are SIMPLE pseudo-time, NOT physical time."""
import json, re, sys
from pathlib import Path
import numpy as np
import shapely
from scipy.interpolate import griddata
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

from windhazard.config import load_config
from windhazard.region.crs import LocalFrame
from windhazard.region.area import evaluation_area
from windhazard.geometry.loader import load_site
from windhazard.cfd.abl import local_to_cfd_angle, rotate_xy
from windhazard.postprocessing.sample import EvalGrid, to_grid
from windhazard.postprocessing.snapshots import snapshot_speed_stats, subsample_std_ratio
from windhazard.visualization.maps import write_png, write_csv, write_geotiff

PP = Path(sys.argv[1]); OUT = Path(sys.argv[2]); T0, T1, STEP = 2001, 3000, 50
cfg = load_config(Path("config/usj.yaml")); frame = LocalFrame.from_config(cfg)
site = load_site(cfg, frame); site = site[0] if isinstance(site, tuple) else site
direction = 270.0; phi = local_to_cfd_angle(direction)
thr = cfg.output.unsteady_sigma_threshold
st = snapshot_speed_stats(PP / "sample_eval", T0, T1)
n = len(st.times)
ea = evaluation_area(cfg, frame); ex0, ey0, ex1, ey1 = ea.bounds
grid = EvalGrid.from_bbox(ex0, ex1, ey0, ey1, cfg.output.map_resolution)
fps = site.footprints()
extra = {"v_mean": st.v_mean, "v_std": st.v_std, "v_first": st.v_mean_first, "v_second": st.v_mean_second}
sf = to_grid(st.cols, phi, grid, fps, apply_mask=cfg.output.building_mask, vector="U", extra=extra)
outside = ~shapely.contains_xy(ea, *grid.centers())
for a in (sf.speed, *sf.extras.values()):
    a[outside] = np.nan
Vm, sig, V1, V2 = (sf.extras[k] for k in ("v_mean", "v_std", "v_first", "v_second"))
# the masking of to_grid applies to `speed`; carry the same mask to the extras
for a in (Vm, sig, V1, V2):
    a[np.isnan(sf.speed)] = np.nan
ok = ~np.isnan(Vm)
flag = np.where(ok, sig > thr, False)
dh = V2 - V1

label = "USJ_270W_snapavg2001-3000"; h = "1p5m"
note = (f"mean of |U| over {n} snapshots every {STEP} iterations ({st.times[0]}-{st.times[-1]}); "
        "iterations are pseudo-time - NOT a physical time average; run NOT CONVERGED by the residual criteria")
title = f"USJ: iteration-snapshot mean of wind speed |U| at 1.5 m AGL, wind from 270° (W) [NOT CONVERGED] - {note}"
mp = Path("outputs/maps"); fd = Path("outputs/fields")
write_png(mp / f"{label}_{h}.png", grid, Vm, fps, title=title, uref=20, zref=10, eval_h=1.5, direction=direction,
          cmap=cfg.output.colormap, vmax=cfg.output.vmax, hatch_mask=flag,
          hatch_label=f"low confidence: iteration std σ_V > {thr:g} m/s",
          label="Iteration-snapshot mean of |U| [m/s] at 1.5 m")
write_png(mp / f"{label}_{h}_sigma.png", grid, sig, fps,
          title=f"USJ 270°: std of |U| over iteration snapshots at 1.5 m (σ_V; spread over pseudo-time iterations, "
                f"not turbulence, not physical gusts). Hatched: σ_V > {thr:g} m/s. {n} snapshots every {STEP} it.",
          uref=20, zref=10, eval_h=1.5, direction=direction, cmap="magma", vmax=None, hatch_mask=flag,
          hatch_label=f"σ_V > {thr:g} m/s", label="Iteration std of |U|, σ_V [m/s]")
write_csv(fd / f"{label}_{h}.csv", grid, {"V_iter_mean_m_s": Vm, "sigma_V_iter_m_s": sig,
          "V_mean_first_half_m_s": V1, "V_mean_second_half_m_s": V2,
          "low_confidence_sigma_gt_thr": np.where(ok, flag.astype(float), np.nan)}, frame)
write_geotiff(fd / f"{label}_{h}.tif", grid, Vm, frame, {
    "units": "m/s", "metric": "iteration_snapshot_mean_of_speed", "evaluation_height_m_agl": 1.5,
    "wind_direction_deg_from": direction, "reference_wind_speed": 20.0, "reference_height": 10.0,
    "converged": False, "method": "iteration_snapshot_statistics", "snapshots": st.times,
    "note": note, "unsteady_sigma_threshold_m_s": thr,
    "disclaimer": "steady RANS scenario, mean speed, not peak gust, not validated"},
    extra_bands={"sigma_V_iter_m_s": sig, "low_confidence_sigma_gt_thr": np.where(ok, flag.astype(float), np.nan),
                 "V_mean_first_half_m_s": V1, "V_mean_second_half_m_s": V2})

# half comparison figure
X, Y = grid.centers()
fig, ax = plt.subplots(1, 2, figsize=(15, 6.5))
im = ax[0].imshow(dh, origin="lower", extent=(grid.xmin, grid.xmax, grid.ymin, grid.ymax), cmap="RdBu_r", vmin=-0.3, vmax=0.3)
plt.colorbar(im, ax=ax[0], shrink=.8, label="second - first half mean of |U| [m/s]")
ax[0].set_title(f"half comparison: mean({st.times[(n + 1) // 2]}-{st.times[-1]}) - mean({st.times[0]}-{st.split_time})")
im = ax[1].imshow(np.where(ok, flag, np.nan), origin="lower", extent=(grid.xmin, grid.xmax, grid.ymin, grid.ymax), cmap="Reds", vmin=0, vmax=1)
ax[1].set_title(f"low-confidence area: σ_V > {thr:g} m/s ({int(flag.sum())} grid points)")
for a in ax:
    for fp in fps:
        a.fill(*fp.exterior.xy, facecolor="0.7", edgecolor="k", lw=.4)
    a.set_xlim(grid.xmin, grid.xmax); a.set_ylim(grid.ymin, grid.ymax); a.set_aspect("equal")
fig.suptitle("USJ 270°, 1.5 m: iteration snapshots (pseudo-time), not physical time", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "snapavg_halves.png", dpi=110); plt.close(fig)

res = {"snapshots": st.times, "n_snapshots": n, "split_after": st.split_time, "sigma_threshold_m_s": thr,
       "grid_points_valid": int(ok.sum()), "grid_res_m": grid.res,
       "V_iter_mean": dict(mean=float(np.nanmean(Vm)), max=float(np.nanmax(Vm))),
       "sigma_V": dict(mean=float(np.nanmean(sig)), p95=float(np.nanpercentile(sig, 95)), p99=float(np.nanpercentile(sig, 99)),
                       max=float(np.nanmax(sig)), max_xy=[float(X[np.nanargmax(sig) // grid.nx, 0]) if False else float(X.ravel()[np.nanargmax(sig)]), float(Y.ravel()[np.nanargmax(sig)])]),
       "low_confidence": dict(n_points=int(flag.sum()), area_m2=float(flag.sum() * grid.res ** 2),
                              area_fraction=float(flag.sum() / ok.sum())),
       "half_difference": dict(mean_abs=float(np.nanmean(np.abs(dh))), p95_abs=float(np.nanpercentile(np.abs(dh), 95)),
                               max_abs=float(np.nanmax(np.abs(dh))), frac_abs_gt_0p1=float(np.nanmean(np.abs(dh[ok]) > 0.1)),
                               mean_rel=float(np.nanmean(np.abs(dh[ok]) / np.maximum(Vm[ok], 0.5)))),
       "V_iter_mean_vs_snapshot_3000": None}
# vs the last snapshot (what the steady pipeline maps)
last = to_grid(__import__("windhazard.postprocessing.sample", fromlist=["read_raw_surface"]).read_raw_surface(PP / "sample_eval" / "3000"),
               phi, grid, fps, apply_mask=True)
d3 = Vm - last.speed; d3[outside] = np.nan
res["V_iter_mean_vs_snapshot_3000"] = dict(mean_abs=float(np.nanmean(np.abs(d3))), max_abs=float(np.nanmax(np.abs(d3))))
# clusters of the low-confidence area
from scipy import ndimage
lab, nl = ndimage.label(flag)
cl = []
for i in range(1, nl + 1):
    m = lab == i
    cl.append(dict(n=int(m.sum()), x=float(X[m].mean()), y=float(Y[m].mean()), sigma_max=float(sig[m].max()), V_mean=float(Vm[m].mean())))
res["low_confidence_clusters"] = sorted(cl, key=lambda c: -c["n"])

# ---- per-iteration probes: does sampling every 50 iterations capture the spread? ----
def probes(field):
    f = PP / "probesC" / "2000" / field
    pts, rows = [], []
    for ln in f.read_text().splitlines():
        m = re.match(r"# Probe \d+ \(([^)]*)\)", ln)
        if m: pts.append(tuple(map(float, m.group(1).split()))); continue
        if ln.startswith("#"): continue
        t, rest = ln.split(None, 1)
        rows.append((int(float(t)), [tuple(map(float, g.split())) for g in re.findall(r"\(([^)]*)\)", rest)]))
    return np.array(pts), np.array([r[0] for r in rows]), np.array([r[1] for r in rows])
pts, t, U = probes("U")
sel = (t >= T0) & (t <= T1); t, U = t[sel], U[sel]
S = np.linalg.norm(U, axis=2)
valid = np.all(np.abs(U) < 1e30, axis=(0, 2))
snap = np.isin(t, st.times)
full = S[:, valid].std(0); sub = S[snap][:, valid].std(0)
ratio = np.where(full > 1e-3, sub / np.maximum(full, 1e-12), np.nan)
p15 = valid.copy(); p15[valid] = pts[valid, 2] == 1.5
res["probes_per_iteration"] = dict(
    n_probes=int(valid.sum()), n_probes_1p5m=int(p15.sum()), iterations=[int(t[0]), int(t[-1])],
    region_xy="x 440-600, y 300-420 (diagnostic probes from the divergence study; not a general monitor set)",
    std_full_max=float(full.max()), std_full_p95=float(np.percentile(full, 95)),
    std_snap_max=float(sub.max()),
    ratio_snap_over_full=dict(median=float(np.nanmedian(ratio)), p05=float(np.nanpercentile(ratio, 5)),
                              min=float(np.nanmin(ratio)), max=float(np.nanmax(ratio))),
    n_full_gt_thr=int((full > thr).sum()), n_snap_gt_thr=int((sub > thr).sum()),
    mean_diff_snap_vs_full_max=float(np.abs(S[snap][:, valid].mean(0) - S[:, valid].mean(0)).max()))
# dominant period of the probe with the largest spread
j = np.argmax(full); s = S[:, valid][:, j] - S[:, valid][:, j].mean()
P = np.abs(np.fft.rfft(s)) ** 2; f = np.fft.rfftfreq(s.size, 1.0); k = np.argsort(P[1:])[::-1][:3] + 1
res["probes_per_iteration"]["largest_spread_probe"] = dict(xyz=pts[valid][j].tolist(), std_full=float(full[j]), std_snap=float(sub[j]),
                                                           top_periods_iter=[float(1 / f[i]) for i in k])
# map sigma at the 1.5 m probe points (cross-check of the snapshot map against the probes)
q = pts[p15]
gs = griddata(np.column_stack([X.ravel(), Y.ravel()])[ok.ravel()], sig.ravel()[ok.ravel()], q[:, :2])
inside = ~np.isnan(gs)
res["probes_per_iteration"]["map_sigma_vs_probe_snapshot_std_1p5m"] = dict(
    n_probes_inside_map=int(inside.sum()),
    max_abs_diff=float(np.abs(gs[inside] - S[snap][:, p15].std(0)[inside]).max()) if inside.any() else None)
# 3 pipeline monitor probes (outside the evaluation area) + inlet/far, all per iteration
meta = json.load(open("cases/USJ_270deg_80994664/windhazard_case.json"))
txt = (PP / "probes/2000/U").read_text().splitlines()
rows = [(int(float(l.split(None, 1)[0])), [tuple(map(float, g.split())) for g in re.findall(r"\(([^)]*)\)", l.split(None, 1)[1])])
        for l in txt if not l.startswith("#")]
tm = np.array([r[0] for r in rows]); Um = np.array([r[1] for r in rows]); m = (tm >= T0) & (tm <= T1)
sm = np.linalg.norm(Um[m], axis=2)
res["pipeline_probes"] = [dict(group=g, xyz=xyz, mean=float(sm[:, i].mean()), std=float(sm[:, i].std()))
                          for i, (g, xyz) in enumerate(zip(meta["probe_order"], meta["probe_groups"]["inlet"] + meta["probe_groups"]["far"] + meta["probe_groups"]["monitor"]))
                          if g == "monitor"]
json.dump(res, open(OUT / "snapavg.json", "w"), indent=1)
print(json.dumps(res, indent=1))
