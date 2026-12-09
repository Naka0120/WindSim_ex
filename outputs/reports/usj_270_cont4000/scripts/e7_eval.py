"""USJ 270 deg: continuation 3001-4000 vs previous 2001-3000 (same mesh, same settings).
Iterations are SIMPLE pseudo-time: iteration means / stds are NOT physical time statistics.

usage: e7_eval.py <new case dir> <previous solver log (.gz ok)> <prev map csv> <new map csv> <out dir>
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import ndimage
from scipy.interpolate import griddata

from windhazard.cfd.checks import parse_probes

CASE, PREV_LOG, PREV_MAP, NEW_MAP, OUT = (Path(a) for a in sys.argv[1:6])
OUT.mkdir(parents=True, exist_ok=True)
THR = 0.5


def read(p: Path) -> str:
    return gzip.open(p, "rt").read() if p.suffix == ".gz" else p.read_text()


def parse_log(text: str) -> dict:
    it = None; R = {}; sl = {}; gl = {}; um = {}; loc = {}
    for ln in text.splitlines():
        m = re.match(r"^Time = (\d+)s?\s*$", ln)
        if m: it = int(m.group(1)); continue
        m = re.search(r"Solving for (\w+), Initial residual = ([^,]+),", ln)
        if m and it is not None: R.setdefault(m.group(1), {}).setdefault(it, float(m.group(2)))
        m = re.search(r"sum local = ([^,]+), global = ([^,\s]+)", ln)
        if m and it is not None: sl[it] = float(m.group(1)); gl[it] = float(m.group(2))
        m = re.search(r"maxMag\(all\) of U = (\S+) at location \(([^)]*)\)", ln)
        if m and it is not None: um[it] = float(m.group(1)); loc[it] = m.group(2)
    return {"R": R, "sl": sl, "gl": gl, "um": um, "loc": loc}


def window_stats(L: dict, a: int, b: int) -> dict:
    r = {}
    for f in ("p", "Ux", "Uy", "Uz", "k", "epsilon"):
        v = np.array([L["R"][f][i] for i in range(a, b + 1) if i in L["R"].get(f, {})])
        r[f"res_{f}"] = dict(min=float(v.min()), mean=float(v.mean()), max=float(v.max()),
                             first100_mean=float(v[:100].mean()), last100_mean=float(v[-100:].mean()))
    s = np.array([L["sl"][i] for i in range(a, b + 1) if i in L["sl"]])
    g = np.array([L["gl"][i] for i in range(a, b + 1) if i in L["gl"]])
    u = np.array([L["um"][i] for i in range(a, b + 1) if i in L["um"]])
    locs = sorted({L["loc"][i] for i in range(a, b + 1) if i in L["loc"]})
    imax = max((i for i in range(a, b + 1) if i in L["um"]), key=lambda i: L["um"][i])
    r.update(sum_local=dict(min=float(s.min()), max=float(s.max()), mean=float(s.mean())),
             global_abs_max=float(np.abs(g).max()),
             max_U=dict(min=float(u.min()), max=float(u.max()), at_iteration=imax, location=L["loc"][imax],
                        n_distinct_locations=len(locs), locations=locs[:5]),
             n_iterations=int(len(u)))
    return r


res = {"note": "iterations are pseudo-time (SIMPLE); iteration means/stds are not physical time statistics; "
               "the run is NOT CONVERGED by the residual criteria (unchanged)"}
Ln = parse_log((CASE / "logs/log.solver").read_text())
Lp = parse_log(read(PREV_LOG))
res["prev_2001_3000"] = window_stats(Lp, 2001, 3000)
res["new_3001_4000"] = window_stats(Ln, 3001, 4000)

# ---------------------------------------------------------------- figure: residuals, continuity, max |U|
fig, ax = plt.subplots(3, 1, figsize=(11, 10), sharex=False)
for f, c in (("p", "C0"), ("Ux", "C1"), ("Uy", "C4"), ("Uz", "C5"), ("k", "C2"), ("epsilon", "C3")):
    for L, ls in ((Lp, ":"), (Ln, "-")):
        d = L["R"].get(f, {}); i = sorted(k for k in d if 2001 <= k <= 4000)
        ax[0].semilogy(i, [d[k] for k in i], c=c, ls=ls, lw=.6, label=f if L is Ln else None)
ax[0].set_title("initial residuals (dotted: 2001-3000 previous run, solid: 3001-4000 continuation)")
ax[0].legend(ncol=6, fontsize=8)
for L, c in ((Lp, "C7"), (Ln, "C0")):
    i = sorted(k for k in L["sl"] if 2001 <= k <= 4000)
    ax[1].plot(i, [L["sl"][k] for k in i], c=c, lw=.6)
    i = sorted(k for k in L["um"] if 2001 <= k <= 4000)
    ax[2].plot(i, [L["um"][k] for k in i], c=c, lw=.8)
ax[1].set_title("continuity error, sum local"); ax[2].set_title("domain max |U| [m/s] (threshold 110.8, not shown)")
for a in ax: a.grid(alpha=.3); a.set_xlabel("iteration (pseudo-time)")
fig.tight_layout(); fig.savefig(OUT / "residuals_continuity_maxU.png", dpi=110); plt.close(fig)

# ---------------------------------------------------------------- monitor points (every iteration)
meta = json.loads((CASE / "windhazard_case.json").read_text())
pts = meta["monitors"]["points"]
files = sorted((CASE / "postProcessing/monitors").glob("*/U"), key=lambda p: float(p.parent.name))
t, U = parse_probes(files[-1])
assert U.shape[1] == len(pts), (U.shape, len(pts))
sel = (t >= 3001) & (t <= 4000)
t, S = t[sel].astype(int), np.linalg.norm(U[sel], axis=2)
assert len(t) == 1000 and np.all(np.diff(t) == 1), "every iteration 3001-4000 expected"
h = len(t) // 2
rows = []
for j, p in enumerate(pts):
    s = S[:, j]; d = s - s.mean()
    P = np.abs(np.fft.rfft(d)) ** 2; f = np.fft.rfftfreq(d.size, 1.0)
    k = int(np.argmax(P[1:]) + 1)
    rows.append(dict(name=p["name"], category=p["category"], inside=p["inside_evaluation_area"], x=p["x"], y=p["y"],
                     z=p["z_agl"], mean=float(s.mean()), std=float(s.std()), max=float(s.max()), min=float(s.min()),
                     half_diff=float(s[h:].mean() - s[:h].mean()),
                     period_iter=float(1 / f[k]) if s.std() > 1e-3 else None,
                     period_power_share=float(P[k] / P[1:].sum()) if s.std() > 1e-3 else None))
import csv
with open(OUT / "monitor_stats_3001_4000.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
std = np.array([r["std"] for r in rows])
cats = sorted({r["category"] for r in rows})
res["monitors"] = dict(
    n_points=len(rows), iterations=[int(t[0]), int(t[-1])], interpolation="probes: cell value (no interpolationScheme set)",
    by_category={c: dict(n=sum(r["category"] == c for r in rows),
                         std_median=float(np.median([r["std"] for r in rows if r["category"] == c])),
                         std_max=float(max(r["std"] for r in rows if r["category"] == c)),
                         mean_range=[float(min(r["mean"] for r in rows if r["category"] == c)),
                                     float(max(r["mean"] for r in rows if r["category"] == c))]) for c in cats},
    n_std_gt_thr=int((std > THR).sum()), std_max=float(std.max()),
    std_max_point={k: rows[int(std.argmax())][k] for k in ("name", "category", "x", "y", "z", "mean", "period_iter")},
    half_diff_abs_max=float(max(abs(r["half_diff"]) for r in rows)),
    half_diff_abs_median=float(np.median([abs(r["half_diff"]) for r in rows])),
    periods_of_points_with_std_gt_0p05=sorted(round(r["period_iter"], 1) for r in rows if r["std"] > 0.05),
)
# key targets (found by category / note, no coordinates)
res["monitors"]["top5_std"] = sorted(({k: r[k] for k in ("name", "category", "x", "y", "z", "mean", "std", "period_iter")}
                                      for r in rows), key=lambda r: -r["std"])[:5]
fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
for i, c in enumerate(cats):
    v = [r["std"] for r in rows if r["category"] == c]
    ax[0].scatter(np.full(len(v), i) + np.random.default_rng(0).uniform(-.2, .2, len(v)), v, s=10)
ax[0].set_xticks(range(len(cats))); ax[0].set_xticklabels(cats, rotation=20); ax[0].set_yscale("log")
ax[0].axhline(THR, c="r", lw=.8); ax[0].set_ylabel("std of |U| over 3001-4000 [m/s]")
ax[0].set_title("monitor points: iteration std by category")
for j in np.argsort(-std)[:5]:
    ax[1].plot(t, S[:, j], lw=.6, label=f"{rows[j]['name']} (σ={rows[j]['std']:.2f})")
ax[1].legend(fontsize=7); ax[1].set_xlabel("iteration (pseudo-time)"); ax[1].set_ylabel("|U| [m/s]")
ax[1].set_title("five monitor points with the largest spread")
fig.tight_layout(); fig.savefig(OUT / "monitors.png", dpi=110); plt.close(fig)

# ---------------------------------------------------------------- sampling interval check (monitors)
ev = np.array([r["inside"] and abs(r["z"] - meta["eval_z"]) < 1e-6 for r in rows])   # evaluation area, 1.5 m
samp = {}
for name, m in (("eval_area_1p5m", ev), ("all_points", np.ones(len(rows), bool))):
    full = S[:, m].std(0); ok = full > 1e-3
    out = {"n_points": int(m.sum()), "n_with_std_gt_1e-3": int(ok.sum())}
    for N in (5, 10, 20, 50):
        sub = S[t % N == 0][:, m].std(0)
        r_ = sub[ok] / full[ok]
        # all phases: worst case over the choice of the first sampled iteration
        ph = np.array([S[off::N][:, m].std(0)[ok] / full[ok] for off in range(N)])
        out[f"every_{N}"] = dict(n_samples=int((t % N == 0).sum()), ratio_median=float(np.median(r_)),
                                 ratio_p05=float(np.percentile(r_, 5)), ratio_min=float(r_.min()),
                                 ratio_max=float(r_.max()),
                                 ratio_min_over_phases=float(ph.min()), ratio_p05_over_phases=float(np.percentile(ph, 5)),
                                 flag_changes=int(((full > THR) != (sub > THR)).sum()),
                                 n_full_gt_thr=int((full > THR).sum()), n_sub_gt_thr=int((sub > THR).sum()))
    samp[name] = out
res["sampling_check_monitors"] = samp

# spatial / interpolation: monitor (cell value) vs map (cutPlane cellPoint + 2 m grid), SAME 20 times
mp = np.genfromtxt(NEW_MAP, delimiter=",", names=True)
okm = np.isfinite(mp["sigma_V_iter_m_s"])
xy = np.column_stack([mp["x_local_m"][okm], mp["y_local_m"][okm]])
q = np.array([[rows[j]["x"], rows[j]["y"]] for j in np.where(ev)[0]])
map_sig = griddata(xy, mp["sigma_V_iter_m_s"][okm], q, method="linear")
map_mean = griddata(xy, mp["V_iter_mean_m_s"][okm], q, method="linear")
snap = (t % 50 == 0)
mon_sig50 = S[snap][:, ev].std(0); mon_mean50 = S[snap][:, ev].mean(0)
v = np.isfinite(map_sig)
res["monitor_vs_map_same_20_snapshots"] = dict(
    n=int(v.sum()), n_outside_map_valid=int((~v).sum()),
    sigma_abs_diff_median=float(np.median(np.abs(map_sig[v] - mon_sig50[v]))),
    sigma_abs_diff_max=float(np.abs(map_sig[v] - mon_sig50[v]).max()),
    mean_abs_diff_median=float(np.median(np.abs(map_mean[v] - mon_mean50[v]))),
    mean_abs_diff_max=float(np.abs(map_mean[v] - mon_mean50[v]).max()),
    note="difference due to location/interpolation only (probe cell value vs cutPlane cellPoint interpolated "
         "and linearly gridded to 2 m); same iterations")

fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
m = ev; full = S[:, m].std(0); ok = full > 1e-3
for N in (5, 10, 20, 50):
    ax[0].scatter(full[ok], S[t % N == 0][:, m].std(0)[ok] / full[ok], s=12, label=f"every {N}")
ax[0].set_xscale("log"); ax[0].axhline(1, c="k", lw=.6); ax[0].set_xlabel("std from every iteration [m/s]")
ax[0].set_ylabel("std (sub-sampled) / std (every iteration)"); ax[0].legend(fontsize=8)
ax[0].set_title("monitors in the evaluation area at 1.5 m: time sub-sampling")
ax[1].scatter(mon_sig50[v], map_sig[v], s=12); lim = max(mon_sig50[v].max(), map_sig[v].max()) * 1.1
ax[1].plot([1e-4, lim], [1e-4, lim], "k", lw=.6); ax[1].set_xscale("log"); ax[1].set_yscale("log")
ax[1].set_xlabel("σ monitor (cell value), 20 snapshots"); ax[1].set_ylabel("σ map (cutPlane, 2 m grid), same 20 snapshots")
ax[1].set_title("same times: location / interpolation effect")
fig.tight_layout(); fig.savefig(OUT / "sampling_check.png", dpi=110); plt.close(fig)

# ---------------------------------------------------------------- 1.5 m maps: previous vs this run
pm = np.genfromtxt(PREV_MAP, delimiter=",", names=True)
assert np.array_equal(pm["x_local_m"], mp["x_local_m"]) and np.array_equal(pm["y_local_m"], mp["y_local_m"])
X, Y = mp["x_local_m"], mp["y_local_m"]
xs, ys = np.unique(X), np.unique(Y); ix, iy = np.searchsorted(xs, X), np.searchsorted(ys, Y)
res_m = float(xs[1] - xs[0])


def caution(c):
    f = c["low_confidence_sigma_gt_thr"]; ok = np.isfinite(f); fl = ok & (f > 0.5)
    G = np.zeros((ys.size, xs.size), bool); G[iy[fl], ix[fl]] = True
    lab, n = ndimage.label(G)
    cl = [dict(n=int((lab == i).sum()), x=float(xs[np.where(lab == i)[1]].mean()), y=float(ys[np.where(lab == i)[0]].mean()))
          for i in range(1, n + 1)]
    return dict(n_points=int(fl.sum()), area_m2=float(fl.sum() * res_m ** 2), fraction=float(fl.sum() / ok.sum()),
                n_valid=int(ok.sum()), clusters=sorted(cl, key=lambda c: -c["n"]))


ok2 = np.isfinite(pm["V_iter_mean_m_s"]) & np.isfinite(mp["V_iter_mean_m_s"])
dV = mp["V_iter_mean_m_s"] - pm["V_iter_mean_m_s"]; dS = mp["sigma_V_iter_m_s"] - pm["sigma_V_iter_m_s"]
hn = mp["V_mean_second_half_m_s"] - mp["V_mean_first_half_m_s"]
hp = pm["V_mean_second_half_m_s"] - pm["V_mean_first_half_m_s"]
res["maps"] = dict(
    caution_prev_2001_3000=caution(pm), caution_new_3001_4000=caution(mp),
    sigma_prev=dict(mean=float(np.nanmean(pm["sigma_V_iter_m_s"])), p99=float(np.nanpercentile(pm["sigma_V_iter_m_s"], 99)),
                    max=float(np.nanmax(pm["sigma_V_iter_m_s"]))),
    sigma_new=dict(mean=float(np.nanmean(mp["sigma_V_iter_m_s"])), p99=float(np.nanpercentile(mp["sigma_V_iter_m_s"], 99)),
                   max=float(np.nanmax(mp["sigma_V_iter_m_s"]))),
    mean_new_minus_prev=dict(mean=float(dV[ok2].mean()), mean_abs=float(np.abs(dV[ok2]).mean()),
                             p95_abs=float(np.percentile(np.abs(dV[ok2]), 95)), max_abs=float(np.abs(dV[ok2]).max()),
                             max_abs_xy=[float(X[ok2][np.abs(dV[ok2]).argmax()]), float(Y[ok2][np.abs(dV[ok2]).argmax()])],
                             frac_abs_gt_0p1=float((np.abs(dV[ok2]) > 0.1).mean())),
    sigma_new_minus_prev=dict(mean=float(dS[ok2].mean()), mean_abs=float(np.abs(dS[ok2]).mean()),
                              max_abs=float(np.abs(dS[ok2]).max()),
                              max_abs_xy=[float(X[ok2][np.abs(dS[ok2]).argmax()]), float(Y[ok2][np.abs(dS[ok2]).argmax()])]),
    halves_new=dict(window="mean(3550-4000) - mean(3050-3500)", mean_abs=float(np.nanmean(np.abs(hn))),
                    p95_abs=float(np.nanpercentile(np.abs(hn), 95)), max_abs=float(np.nanmax(np.abs(hn))),
                    frac_abs_gt_0p1=float(np.nanmean(np.abs(hn[ok2]) > 0.1))),
    halves_prev=dict(window="mean(2550-3000) - mean(2050-2500)", mean_abs=float(np.nanmean(np.abs(hp))),
                     p95_abs=float(np.nanpercentile(np.abs(hp), 95)), max_abs=float(np.nanmax(np.abs(hp)))),
)
fig, ax = plt.subplots(2, 3, figsize=(18, 11))
for a, (v, ttl, cm, lo, hi) in zip(ax.flat, [
        (pm["V_iter_mean_m_s"], "mean |U| 2001-3000", "viridis", 0, 14), (mp["V_iter_mean_m_s"], "mean |U| 3001-4000", "viridis", 0, 14),
        (dV, "mean |U|: (3001-4000) - (2001-3000) [m/s]", "RdBu_r", -0.3, 0.3),
        (pm["sigma_V_iter_m_s"], "σ_V 2001-3000", "magma", 0, 0.8), (mp["sigma_V_iter_m_s"], "σ_V 3001-4000", "magma", 0, 0.8),
        (dS, "σ_V: (3001-4000) - (2001-3000) [m/s]", "RdBu_r", -0.3, 0.3)]):
    G = np.full((ys.size, xs.size), np.nan); G[iy, ix] = v
    im = a.imshow(G, origin="lower", extent=(xs[0] - 1, xs[-1] + 1, ys[0] - 1, ys[-1] + 1), cmap=cm, vmin=lo, vmax=hi)
    plt.colorbar(im, ax=a, shrink=.8); a.set_title(ttl, fontsize=10); a.set_aspect("equal")
fig.suptitle("USJ 270°, 1.5 m, iteration-snapshot statistics (20 snapshots each, pseudo-time; NOT CONVERGED)")
fig.tight_layout(); fig.savefig(OUT / "maps_prev_vs_new.png", dpi=100); plt.close(fig)

# storage for finer plane snapshots (measured file size)
sz = [f.stat().st_size for f in (CASE / "postProcessing/sample_snapshots").glob("*/*") if f.is_file()]
per = float(np.median(sz))
res["plane_snapshot_storage"] = {"bytes_per_snapshot_median": per,
                                 **{f"per_1000_iterations_every_{N}_GB": round(1000 / N * per / 1024**3, 3) for N in (5, 10, 20, 50)}}
json.dump(res, open(OUT / "eval_3001_4000.json", "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float)[:6000])
