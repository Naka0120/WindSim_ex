"""Residual history, probe time series, 1.5 m snapshot differences (existing data only)."""
import re, sys, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
res = {}
log = (C / "logs/log.solver").read_text().splitlines()
it = 0; R = {}
for ln in log:
    m = re.match(r"^Time = (\d+)s", ln)
    if m: it = int(m.group(1)); continue
    m = re.search(r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", ln)
    if m: R.setdefault(m.group(1), {}).setdefault(it, float(m.group(2)))
    m = re.search(r"continuity errors : sum local = ([\d.eE+-]+)", ln)
    if m: R.setdefault("contLocal", {})[it] = float(m.group(1))
ser = {k: np.array([v[i] for i in sorted(v)]) for k, v in R.items()}
its = np.array(sorted(R["p"]))
fig, ax = plt.subplots(figsize=(9, 5))
for k in ["Ux", "Uy", "Uz", "p", "k", "epsilon"]:
    ax.semilogy(its, ser[k], lw=.7, label=k)
ax.axhline(1e-4, c="k", ls=":"); ax.set_xlabel("iteration"); ax.set_ylabel("initial residual"); ax.legend(); ax.grid(alpha=.3)
fig.savefig(OUT / "residuals.png", dpi=120); plt.close(fig)
tail = its >= 1000
out = {"residual_last1000": {}}
for k in ["Ux", "Uy", "Uz", "p", "k", "epsilon", "contLocal"]:
    s = ser[k][tail]
    out["residual_last1000"][k] = dict(mean=float(s.mean()), min=float(s.min()), max=float(s.max()),
                                       cv=float(s.std() / s.mean()))
    # trend: ratio mean(1800-2000)/mean(1000-1200)
    a = ser[k][(its >= 1000) & (its < 1200)].mean(); b = ser[k][its >= 1800].mean()
    out["residual_last1000"][k]["ratio_end_vs_1000"] = float(b / a)
# periodicity of p residual (1000-2000)
s = np.log(ser["p"][tail]); s = s - s.mean()
f = np.fft.rfftfreq(s.size, 1.0); P = np.abs(np.fft.rfft(s)) ** 2
top = np.argsort(P[1:])[::-1][:5] + 1
out["p_residual_spectrum_top_periods_iter"] = [float(1 / f[i]) for i in top]
out["p_residual_spectrum_power_share_top5"] = float(P[top].sum() / P[1:].sum())
fig, ax = plt.subplots(figsize=(9, 3.5))
ax.semilogy(its[its >= 1500], ser["p"][its >= 1500], lw=.7, label="p"); ax.semilogy(its[its >= 1500], ser["Ux"][its >= 1500], lw=.7, label="Ux")
ax.legend(); ax.grid(alpha=.3); ax.set_xlabel("iteration"); fig.tight_layout(); fig.savefig(OUT / "residuals_zoom.png", dpi=120); plt.close(fig)

# probes
meta = json.loads((C / "windhazard_case.json").read_text())
txt = (C / "postProcessing/probes/0/U").read_text().splitlines()
rows = []
for ln in txt:
    if ln.startswith("#"): continue
    t, rest = ln.split(None, 1)
    v = [tuple(map(float, g.split())) for g in re.findall(r"\(([^)]*)\)", rest)]
    rows.append((int(float(t)), v))
T = np.array([r[0] for r in rows]); U = np.array([r[1] for r in rows])  # (nt, np, 3)
names = [f"{g}{i}" for i, g in enumerate(meta["probe_order"])]
pts = meta["probe_groups"]["inlet"] + meta["probe_groups"]["far"] + meta["probe_groups"]["monitor"]
sp = np.linalg.norm(U, axis=2); dirn = np.degrees(np.arctan2(U[..., 1], U[..., 0]))
out["probes"] = []
fig, axs = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
for j, (n, p) in enumerate(zip(names, pts)):
    w = T >= 1000
    d = dict(name=n, xyz=p, speed_mean=float(sp[w, j].mean()), speed_std=float(sp[w, j].std()),
             speed_range=float(np.ptp(sp[w, j])), dir_std_deg=float(dirn[w, j].std()))
    out["probes"].append(d)
    if n.startswith("monitor") or n in ("inlet0", "far7"):
        axs[0].plot(T, sp[:, j], lw=.7, label=f"{n} {tuple(round(x) for x in p)}")
        axs[1].plot(T, dirn[:, j], lw=.7)
axs[0].set_ylabel("|U| m/s"); axs[1].set_ylabel("dir (deg, CFD)"); axs[0].legend(fontsize=7); axs[1].set_xlabel("iteration")
for a in axs: a.grid(alpha=.3)
fig.savefig(OUT / "probes.png", dpi=120); plt.close(fig)

# 1.5 m snapshots
snap = {}
for t in (500, 1000, 1500, 2000):
    a = np.loadtxt(C / f"postProcessing/sample_eval/{t}/evalPlane.xy")
    snap[t] = a
xy = snap[2000][:, :2]
assert all(np.allclose(snap[t][:, :2], xy) for t in snap)
V = {t: np.linalg.norm(snap[t][:, 3:6], axis=1) for t in snap}
st = np.std(np.stack([V[1000], V[1500], V[2000]]), axis=0)
d15 = np.abs(V[2000] - V[1500]); d10 = np.abs(V[1500] - V[1000])
ev = (np.abs(xy[:, 0]) <= 300) & (np.abs(xy[:, 1]) <= 300)
out["plane"] = dict(n=int(xy.shape[0]), n_eval=int(ev.sum()))
for lab, arr in (("std_1000_1500_2000", st), ("abs_d_2000_1500", d15), ("abs_d_1500_1000", d10)):
    e = arr[ev]
    out["plane"][lab] = dict(mean=float(e.mean()), p95=float(np.percentile(e, 95)), p99=float(np.percentile(e, 99)),
                             max=float(e.max()), frac_gt_0p5=float((e > .5).mean()), frac_gt_0p1=float((e > .1).mean()),
                             max_all_domain=float(arr.max()))
# hot spots (eval area), cluster by 20 m grid
idx = np.where(ev & (st > .5))[0]
cl = {}
for i in idx:
    key = (int(xy[i, 0] // 20) * 20, int(xy[i, 1] // 20) * 20)
    cl.setdefault(key, []).append(st[i])
out["plane"]["hotspot_cells_20m_top"] = sorted(([k[0], k[1], len(v), round(max(v), 2)] for k, v in cl.items()),
                                              key=lambda r: -r[3])[:25]
np.save(OUT / "plane_std.npy", np.column_stack([xy, V[1000], V[1500], V[2000], st]))
fig, axs = plt.subplots(1, 3, figsize=(17, 5.6))
for a, (lab, arr, vmax) in zip(axs, (("|V2000-V1500| m/s", d15, 2), ("|V1500-V1000| m/s", d10, 2), ("V 2000 m/s", V[2000], 14))):
    sc = a.scatter(xy[:, 0], xy[:, 1], c=arr, s=.3, cmap="magma" if "-" in lab else "viridis", vmin=0, vmax=vmax)
    a.set_aspect("equal"); a.set_title(lab); fig.colorbar(sc, ax=a, shrink=.8)
    a.plot([-300, 300, 300, -300, -300], [-300, -300, 300, 300, -300], "c-", lw=.8)
fig.tight_layout(); fig.savefig(OUT / "plane_diff.png", dpi=110); plt.close(fig)
(OUT / "a1.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
