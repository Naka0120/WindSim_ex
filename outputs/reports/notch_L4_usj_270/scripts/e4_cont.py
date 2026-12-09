"""Notch-refined mesh, continuous run 2000 -> 3000: stability diagnostics, compared with the old mesh
(gaps only) continuous run 2000 -> 2400 that diverged at 2310 in the notch at (530, 352).
Iterations are SIMPLE pseudo-time, not physical time."""
import json, re, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

NEW = Path(sys.argv[1]); OLD = Path(sys.argv[2]); OUT = Path(sys.argv[3]); P = json.load(open(sys.argv[4]))


def parse_log(path):
    it = 0; R = {}; cont = {}; vmax = {}; loc = {}
    for ln in path.read_text(errors="ignore").splitlines():
        m = re.match(r"^Time = (\d+)s?\s*$", ln)
        if m: it = int(m.group(1)); continue
        m = re.search(r"Solving for (\w+), Initial residual = ([^,]+),", ln)
        if m: R.setdefault(m.group(1), {}).setdefault(it, float(m.group(2)))
        m = re.search(r"sum local = ([^,]+), global = ([^,\s]+)", ln)
        if m: cont[it] = (float(m.group(1)), float(m.group(2)))
        m = re.search(r"maxMag\(all\) of U = (\S+) at location \(([^)]*)\)", ln)
        if m: vmax[it] = float(m.group(1)); loc[it] = m.group(2)
    return R, cont, vmax, loc


def dat(path):
    a = np.loadtxt(path, comments="#"); return a


def series(case, fo):
    fs = sorted((case / "postProcessing" / fo).glob("*/*.dat"), key=lambda p: int(p.parent.name))
    a = np.vstack([np.atleast_2d(dat(f)) for f in fs]); _, i = np.unique(a[:, 0], return_index=True); return a[i]


def inpoly(x, y, poly):
    poly = np.asarray(poly); ins = np.zeros(np.size(x), bool)
    for i in range(len(poly) - 1):
        x1, y1 = poly[i]; x2, y2 = poly[i + 1]
        ins ^= ((y1 > y) != (y2 > y)) & (x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-300) + x1)
    return ins


def probes(case, field):
    f = sorted((case / "postProcessing/probesC").glob(f"*/{field}"), key=lambda p: int(p.parent.name))[0]
    pts = []; rows = []
    for ln in f.read_text().splitlines():
        m = re.match(r"# Probe \d+ \(([^)]*)\)", ln)
        if m: pts.append(tuple(map(float, m.group(1).split()))); continue
        if ln.startswith("#"): continue
        t, rest = ln.split(None, 1)
        if "(" in rest: v = [tuple(map(float, g.split())) for g in re.findall(r"\(([^)]*)\)", rest)]
        else: v = list(map(float, rest.split()))
        rows.append((int(float(t)), v))
    return np.array(pts), np.array([r[0] for r in rows]), np.array([r[1] for r in rows])


out = {}
L = {"new": parse_log(NEW / "log.solver.cont"), "old": parse_log(OLD / "log.solver.cont")}
Rn, cn, vn, ln_ = L["new"]
its = np.array(sorted(Rn["p"]))
out["iterations"] = [int(its.min()), int(its.max())]
# residuals by window
win = [(2001, 2300), (2300, 2400), (2400, 2700), (2700, 2901), (2901, 3001)]
out["residual_windows"] = {}
for f in ("p", "Ux", "Uy", "Uz", "k", "epsilon"):
    out["residual_windows"][f] = {f"{a}-{b - 1}": [float(min(Rn[f][i] for i in range(a, b) if i in Rn[f])),
                                                    float(np.mean([Rn[f][i] for i in range(a, b) if i in Rn[f]])),
                                                    float(max(Rn[f][i] for i in range(a, b) if i in Rn[f]))] for a, b in win}
out["residual_at_3000"] = {f: Rn[f][3000] for f in ("p", "Ux", "Uy", "Uz", "k", "epsilon")}
out["residual_criteria_met_at_3000"] = {"p": Rn["p"][3000] <= 1e-4, "U": max(Rn[c][3000] for c in ("Ux", "Uy", "Uz")) <= 1e-5,
                                        "k": Rn["k"][3000] <= 1e-5, "epsilon": Rn["epsilon"][3000] <= 1e-5}
sl = np.array([cn[i][0] for i in its]); gl = np.array([cn[i][1] for i in its])
out["continuity_sum_local"] = dict(min=float(sl.min()), max=float(sl.max()), at_3000=float(cn[3000][0]))
out["continuity_global_abs_max"] = float(np.abs(gl).max())
V = np.array([vn[i] for i in its if i in vn])
out["max_speed"] = dict(min=float(V.min()), max=float(V.max()), at_max=ln_[max(vn, key=vn.get)],
                        n_distinct_locations=len(set(ln_[i] for i in its if i in ln_)))
# field extrema and max |div phi| per iteration, new vs old
for name, case in (("new", NEW), ("old", OLD)):
    mf = series(case, "maxFields"); md = series(case, "maxDiv"); mn = series(case, "minFields")
    out[f"extrema_{name}"] = {c: [float(mf[:, j].min()), float(mf[:, j].max())] for j, c in
                              enumerate(["maxU", "maxP", "maxK", "maxEps", "maxNut"], 1)}
    out[f"extrema_{name}"]["maxDiv"] = [float(md[:, 1].min()), float(md[:, 1].max())]
    out[f"extrema_{name}"]["minK"] = [float(mn[:, 1].min()), float(mn[:, 1].max())]
    out[f"extrema_{name}"]["iterations"] = [int(mf[0, 0]), int(mf[-1, 0])]
    # global mass balance: sum of the outward flux over all patches, ratio to inflow
    fl = {p: series(case, f"flow_{p}") for p in ("inlet", "outlet", "top", "sides", "ground", "buildings")}
    t = fl["inlet"][:, 0]; net = sum(np.interp(t, fl[p][:, 0], fl[p][:, 1]) for p in fl); qin = -fl["inlet"][:, 1]
    out[f"mass_balance_{name}"] = dict(inflow_m3s=float(qin.mean()), net_abs_max_m3s=float(np.abs(net).max()),
                                       net_over_inflow_abs_max=float(np.abs(net / qin).max()),
                                       net_over_inflow_last100_mean=float(np.mean(np.abs(net[-100:] / qin[-100:]))))
    if name == "new": NET = (t, net / qin); MF = (mf, md)
    else: MFo = (mf, md)
# notch probes (probesC are the same physical points in both runs)
pts, tn, Un = probes(NEW, "U"); _, _, pn = probes(NEW, "p"); pts_o, to, Uo = probes(OLD, "U"); _, _, po = probes(OLD, "p")
assert np.allclose(pts, pts_o)
inN = inpoly(pts[:, 0], pts[:, 1], P["notch"]) & (pts[:, 2] < P["bh"])
out["notch_probes"] = dict(n=int(inN.sum()), heights=sorted(set(float(z) for z in pts[inN, 2])))
sn = np.linalg.norm(Un[:, inN], axis=2); so = np.linalg.norm(Uo[:, inN], axis=2)
out["notch_probes_new"] = {}
for a, b in ((2001, 2300), (2300, 2320), (2320, 2700), (2700, 3001)):
    m = (tn >= a) & (tn < b)
    out["notch_probes_new"][f"{a}-{b - 1}"] = dict(speed_max=float(sn[m].max()), speed_mean=float(sn[m].mean()),
                                                   speed_iter_std_max=float(sn[m].std(axis=0).max()),
                                                   p_iter_std_max=float(pn[m][:, inN].std(axis=0).max()),
                                                   p_range=[float(pn[m][:, inN].min()), float(pn[m][:, inN].max())])
m = (to >= 2001) & (to < 2300)
out["notch_probes_old_2001_2299"] = dict(speed_max=float(so[m].max()), speed_iter_std_max=float(so[m].std(axis=0).max()),
                                         p_iter_std_max=float(po[m][:, inN].std(axis=0).max()))
m = to >= 2300
out["notch_probes_old_2300_end"] = dict(speed_max=float(so[m].max()), p_range=[float(po[m][:, inN].min()), float(po[m][:, inN].max())])
# drift of notch probes: first vs last 100 iterations of the new run
a = sn[(tn >= 2001) & (tn <= 2100)].mean(0); b = sn[tn >= 2901].mean(0)
out["notch_probes_new_drift_2001_2100_vs_2901_3000"] = dict(max_abs_mps=float(np.abs(b - a).max()), mean_abs_mps=float(np.abs(b - a).mean()))
# 1.5 m plane snapshots every 50 iterations (same mesh -> same points)
S = {int(d.name): np.loadtxt(d / "evalPlane.xy") for d in (NEW / "postProcessing/sample_eval").iterdir()}
T = sorted(S); xy = S[T[0]][:, :2]; Vp = np.array([np.linalg.norm(S[t][:, 3:6], axis=1) for t in T])
ea = (np.abs(xy[:, 0]) <= 300) & (np.abs(xy[:, 1]) <= 300)
d1 = np.abs(Vp[-1] - Vp[0]); d2 = np.abs(Vp[-1] - Vp[-2]); sd = Vp[T.index(2500):].std(0)
out["plane_1p5m"] = dict(snapshots=T, n_points_eval=int(ea.sum()),
                         change_2000_to_3000=dict(mean_abs=float(d1[ea].mean()), p95=float(np.percentile(d1[ea], 95)), max=float(d1[ea].max()),
                                                  max_xy=[float(v) for v in xy[ea][d1[ea].argmax()]], frac_gt_0p1=float((d1[ea] > 0.1).mean())),
                         change_2950_to_3000=dict(mean_abs=float(d2[ea].mean()), max=float(d2[ea].max())),
                         std_snapshots_2500_3000=dict(mean=float(sd[ea].mean()), p99=float(np.percentile(sd[ea], 99)), max=float(sd[ea].max()),
                                                      max_xy=[float(v) for v in xy[ea][sd[ea].argmax()]], n_gt_0p5=int((sd[ea] > 0.5).sum())),
                         mean_speed=[float(Vp[0][ea].mean()), float(Vp[-1][ea].mean())])
json.dump(out, open(OUT / "cont3000.json", "w"), indent=1); print(json.dumps(out, indent=1))

# figures
fig, ax = plt.subplots(2, 2, figsize=(14, 8))
Ro = L["old"][0]
for f, c in (("p", "C0"), ("Ux", "C1"), ("k", "C2"), ("epsilon", "C3")):
    i = sorted(Rn[f]); ax[0, 0].semilogy(i, [Rn[f][j] for j in i], c=c, lw=.7, label=f"{f} new")
    i = sorted(Ro[f]); ax[0, 0].semilogy(i, [Ro[f][j] for j in i], c=c, lw=.7, ls=":", label=f"{f} old")
ax[0, 0].set_title("initial residuals (solid: notch L4, dotted: old mesh)"); ax[0, 0].legend(fontsize=7, ncol=2)
mf, md = MF; mfo, mdo = MFo
ax[0, 1].semilogy(mf[:, 0], mf[:, 1], label="max|U| new"); ax[0, 1].semilogy(mfo[:, 0], mfo[:, 1], ls=":", label="max|U| old")
ax[0, 1].semilogy(mf[:, 0], mf[:, 2], label="max|p| new"); ax[0, 1].semilogy(mfo[:, 0], mfo[:, 2], ls=":", label="max|p| old")
ax[0, 1].axhline(110.8, c="k", lw=.6); ax[0, 1].set_title("domain extrema"); ax[0, 1].legend(fontsize=7)
ax[1, 0].semilogy(md[:, 0], md[:, 1], label="new"); ax[1, 0].semilogy(mdo[:, 0], mdo[:, 1], ls=":", label="old")
ax[1, 0].set_title("max |div(phi)| [1/s]"); ax[1, 0].legend(fontsize=7)
ax[1, 1].plot(tn, sn, lw=.5, c="C0"); ax[1, 1].plot(to, so, lw=.5, c="C3", ls=":")
ax[1, 1].set_ylim(0, 20); ax[1, 1].set_title(f"|U| at {inN.sum()} probes in the notch (blue: new, red dotted: old)")
for a in ax.flat: a.set_xlabel("iteration (pseudo-time)"); a.grid(alpha=.3)
fig.tight_layout(); fig.savefig(OUT / "cont3000.png", dpi=110)
fig, ax = plt.subplots(figsize=(9, 3.5)); ax.plot(NET[0], NET[1]); ax.set_title("net outflow / inflow (all patches)")
ax.set_xlabel("iteration"); ax.grid(alpha=.3); fig.tight_layout(); fig.savefig(OUT / "cont3000_mass.png", dpi=110)
