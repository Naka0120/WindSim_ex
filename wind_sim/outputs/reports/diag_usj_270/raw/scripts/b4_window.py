"""Analyse the continuation run (pseudo-time = SIMPLE iterations, NOT physical time).
usage: b3_ext.py <ext case dir (host copy)> <orig case dir> <out dir> <t_end>"""
import json, re, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

E, O, OUT = map(Path, sys.argv[1:4]); T_END = int(sys.argv[4]); OUT.mkdir(parents=True, exist_ok=True)
T0 = 2000; HALF = T0 + (T_END - T0) // 2
VTOT = 1.0912744e10  # checkMesh total volume [m3]
out = {"note": "periods/amplitudes are per SIMPLE iteration (pseudo-time), not physical time", "t_range": [T0 + 1, T_END]}

# ---------------- residuals & continuity ----------------
R = {}
logs = [E / "log.solver.ext"]                      # 2001-2250 only (2251 killed by OOM)
for n_log, lf in enumerate(logs):
    it, seen = 0, set()
    for ln in lf.read_text().splitlines():
        m = re.match(r"^Time = (\d+)s", ln)
        if m: it = int(m.group(1)); continue
        m = re.search(r"Solving for (\w+), Initial residual = ([\d.eE+-]+)", ln)
        if m and (m.group(1), it) not in seen:      # first solve of each component per iteration; later logs override
            seen.add((m.group(1), it)); R.setdefault(m.group(1), {})[it] = float(m.group(2))
        m = re.search(r"sum local = ([\d.eE+-]+), global = ([\d.eE+-]+)", ln)
        if m: R.setdefault("cl", {})[it] = float(m.group(1)); R.setdefault("cg", {})[it] = float(m.group(2))
its = np.array(sorted(i for i in R["p"] if T0 < i <= T_END and i in R["cl"]))
assert len(its) == T_END - T0, (len(its), T_END - T0)
ser = {k: np.array([v[i] for i in its]) for k, v in R.items()}
out["residuals"] = {k: dict(mean=float(ser[k].mean()), min=float(ser[k].min()), max=float(ser[k].max()),
                            first_half_mean=float(ser[k][its <= HALF].mean()), second_half_mean=float(ser[k][its > HALF].mean()))
                    for k in ("Ux", "Uy", "Uz", "p", "k", "epsilon")}


def flow(patch):
    d = {}
    for f in sorted((E / f"postProcessing/flow_{patch}").glob("*/surfaceFieldValue.dat"), key=lambda p: int(p.parent.name)):
        a = np.atleast_2d(np.loadtxt(f, comments="#"))
        d.update(zip(a[:, 0].astype(int), a[:, 1]))   # later restart overrides
    return d


fl = {p: flow(p) for p in ("inlet", "outlet", "top", "sides", "ground", "buildings")}
q_in = np.array([-fl["inlet"][i] for i in its])
net = np.array([sum(fl[p][i] for p in fl) for i in its])
abs_local = ser["cl"] * VTOT          # sum|div(phi)|V  [m3/s]  (deltaT = 1)
out["mass_balance"] = dict(
    inlet_flow_m3s=float(q_in.mean()),
    sum_local_contErr=dict(mean=float(ser["cl"].mean()), max=float(ser["cl"].max())),
    abs_local_imbalance_m3s=dict(mean=float(abs_local.mean()), max=float(abs_local.max())),
    abs_local_imbalance_ratio_to_inflow=dict(mean=float((abs_local / q_in).mean()), max=float((abs_local / q_in).max())),
    net_boundary_flux_m3s=dict(mean=float(net.mean()), absmax=float(np.abs(net).max())),
    net_boundary_flux_ratio_to_inflow=float(np.abs(net).max() / q_in.mean()),
    global_contErr_x_V_m3s=float(np.abs(ser["cg"]).max() * VTOT),
    criterion_max_continuity_error_sum_local=1e-3)
fig, axs = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
for k in ("Ux", "Uy", "Uz", "p", "k", "epsilon"):
    axs[0].semilogy(its, ser[k], lw=.7, label=k)
axs[0].axhline(1e-4, c="k", ls=":"); axs[0].legend(fontsize=7, ncol=3); axs[0].set_ylabel("initial residual")
axs[1].plot(its, abs_local / q_in, lw=.7); axs[1].set_ylabel("sum|div(phi)|V / Q_inlet"); axs[1].set_xlabel("SIMPLE iteration (pseudo-time)")
for a in axs: a.grid(alpha=.3)
fig.tight_layout(); fig.savefig(OUT / "win_residuals_mass.png", dpi=110); plt.close(fig)

# ---------------- probes (every iteration) ----------------
pr = json.load(open(OUT / "ext_probes_final.json"))
rowd = {}
for f in sorted((E / "postProcessing/probes").glob("*/U"), key=lambda p: int(p.parent.name)):
    for l in f.read_text().splitlines():
        if l.startswith("#") or not l.strip(): continue
        rowd[int(float(l.split()[0]))] = [tuple(map(float, g.split())) for g in re.findall(r"\(([^)]*)\)", l)]
T = np.array([t for t in sorted(rowd) if T0 < t <= T_END]); U = np.array([rowd[t] for t in T])
assert len(T) == T_END - T0, len(T)
n_old = U.shape[1] - len(pr)
U = U[:, n_old:]
sp = np.linalg.norm(U[..., :2], axis=2)                         # horizontal speed
dirn = np.degrees(np.arctan2(U[..., 1], U[..., 0]))              # CFD direction (0 = +x = toward east)
first, second = T <= HALF, T > HALF
out["probes"] = []
for j, p in enumerate(pr):
    s = sp[:, j]; d = np.unwrap(np.radians(dirn[:, j])); d = np.degrees(d)
    sf = s - s.mean()
    P = np.abs(np.fft.rfft(sf)) ** 2; f = np.fft.rfftfreq(s.size, 1.0)
    k = np.argmax(P[1:]) + 1
    m1, m2 = s[first].mean(), s[second].mean()
    out["probes"].append(dict(kind=p[0], xyz=[round(p[1], 1), round(p[2], 1), p[3]],
                              mean=float(s.mean()), std=float(s.std()), min=float(s.min()), max=float(s.max()),
                              dir_mean=float(d.mean()), dir_std=float(d.std()),
                              half_means=[float(m1), float(m2)], half_rel_diff=float(abs(m2 - m1) / max(s.mean(), 1e-6)),
                              half_abs_diff=float(abs(m2 - m1)),
                              dominant_period_iter=float(1 / f[k]) if f[k] > 0 else None,
                              lin_trend_per_100it=float(np.polyfit(T, s, 1)[0] * 100)))
kinds = ["fluct", "strong", "stable", "col"]
fig, axs = plt.subplots(len(kinds), 2, figsize=(14, 11), sharex=True)
for r, kd in enumerate(kinds):
    for j, p in enumerate(pr):
        if not p[0].startswith(kd): continue
        lab = f"{p[0]} ({p[1]:.0f},{p[2]:.0f},{p[3]:g})"
        axs[r, 0].plot(T, sp[:, j], lw=.6, label=lab); axs[r, 1].plot(T, dirn[:, j], lw=.6)
    axs[r, 0].set_ylabel(f"{kd}: |U_h| m/s"); axs[r, 1].set_ylabel("direction deg (CFD, 0=+x)")
    axs[r, 0].legend(fontsize=6, ncol=2)
for a in axs.flat: a.grid(alpha=.3); a.axvline(HALF, c="k", lw=.5, ls=":")
axs[-1, 0].set_xlabel("SIMPLE iteration (pseudo-time)"); axs[-1, 1].set_xlabel("SIMPLE iteration (pseudo-time)")
fig.tight_layout(); fig.savefig(OUT / "win_probes.png", dpi=105); plt.close(fig)

# ---------------- 1.5 m planes every 50 iterations ----------------
times = [T0] + list(range(T0 + 50, T_END + 1, 50))
snaps = []
for t in times:
    base = E if t > T0 else O
    a = np.loadtxt(base / f"postProcessing/sample_eval/{t}/evalPlane.xy")
    snaps.append(a)
xy = snaps[0][:, :2]
assert all(np.allclose(s[:, :2], xy) for s in snaps)
Vs = np.stack([np.linalg.norm(s[:, 3:6], axis=1) for s in snaps])     # (nt, npts)
ev = (np.abs(xy[:, 0]) <= 300) & (np.abs(xy[:, 1]) <= 300)
std_snap = Vs[1:].std(0)
out["plane_snapshots"] = dict(times=times, n_eval=int(ev.sum()),
                              std_eval=dict(mean=float(std_snap[ev].mean()), p95=float(np.percentile(std_snap[ev], 95)),
                                            p99=float(np.percentile(std_snap[ev], 99)), max=float(std_snap[ev].max()),
                                            frac_gt_0p1=float((std_snap[ev] > .1).mean()), frac_gt_0p5=float((std_snap[ev] > .5).mean())),
                              range_eval_max=float(np.ptp(Vs[1:], 0)[ev].max()))

# ---------------- iteration-average over 2001-2250 (fieldAverage, every iteration) ----------------
a = np.loadtxt(E / f"postProcessing/sample_avg/{T_END}/evalPlane.xy")
assert np.allclose(a[:, :2], xy)
Mf, Rf = a[:, 3:6], a[:, 6:12]          # UMean, UPrime2Mean (xx xy xz yy yz zz)
mh = np.linalg.norm(Mf[:, :2], axis=1); uh = Mf[:, :2] / np.maximum(mh, 1e-9)[:, None]
sig = np.sqrt(np.maximum(uh[:, 0] ** 2 * Rf[:, 0] + 2 * uh[:, 0] * uh[:, 1] * Rf[:, 1] + uh[:, 1] ** 2 * Rf[:, 3], 0))
Vm = np.linalg.norm(Mf, axis=1)
V0 = Vs[0]                                # instantaneous it 2000 (the published NOT CONVERGED map)
d0 = np.abs(Vm - V0); r0 = d0 / np.maximum(Vm, 1e-6)
# half comparison from 1.5 m snapshots (coarse: 50-it spacing) : {2050,2100} vs {2200,2250}
idx = {t: k for k, t in enumerate(times)}
h1 = Vs[[idx[2050], idx[2100]]].mean(0); h2 = Vs[[idx[2200], idx[2250]]].mean(0)
dh = np.abs(h2 - h1); rh = dh / np.maximum(0.5 * (h1 + h2), 1e-6)


def st(x, m):
    x = x[m]
    return dict(mean=float(x.mean()), p50=float(np.median(x)), p95=float(np.percentile(x, 95)),
                p99=float(np.percentile(x, 99)), max=float(x.max()))


strong = ev & (Vm >= 2.0)
out["iteration_average"] = dict(
    window=[T0 + 1, T_END], n_iter=T_END - T0,
    sigmaV_eval=st(sig, ev) | dict(frac_gt_0p5=float((sig[ev] > .5).mean()), n_gt_0p5=int((sig[ev] > .5).sum()),
                                   frac_gt_0p1=float((sig[ev] > .1).mean())),
    mean_vs_it2000=dict(abs=st(d0, ev), rel_Vgt2=st(r0, strong),
                        frac_rel_gt_2pct_Vgt2=float((r0[strong] > .02).mean()), frac_abs_gt_0p1=float((d0[ev] > .1).mean())),
    snapshot_halves_2050_2100_vs_2200_2250=dict(abs=st(dh, ev), rel_Vgt2=st(rh, ev & (h1 > 2)),
                                                frac_rel_gt_2pct_Vgt2=float((rh[ev & (h1 > 2)] > .02).mean())),
    max_Vmean_eval=float(Vm[ev].max()), max_V2000_eval=float(V0[ev].max()), mean_Vmean_eval=float(Vm[ev].mean()))
for lo, hi in ((0, 2), (2, 5), (5, 8), (8, 10), (10, 99)):
    m = ev & (Vm >= lo) & (Vm < hi)
    out["iteration_average"][f"by_speed_{lo}_{hi}"] = dict(n=int(m.sum()), sigma_mean=float(sig[m].mean()), sigma_max=float(sig[m].max()),
                                                           sigma_frac_gt_0p5=float((sig[m] > .5).mean()),
                                                           absdiff_vs2000_mean=float(d0[m].mean()), absdiff_vs2000_max=float(d0[m].max()))
np.save(OUT / "win_plane.npy", np.column_stack([xy, V0, Vm, sig, std_snap, h1, h2]))
fig, axs = plt.subplots(1, 3, figsize=(18, 6))
for ax, (fld, lab, cm, vmax) in zip(axs, ((Vm, f"iteration-mean V {T0+1}-{T_END} [m/s]", "viridis", 14),
                                          (sig, "iteration std sigma_V [m/s] (NOT physical turbulence)", "magma_r", 1.0),
                                          (d0, "|iteration-mean - it 2000| [m/s]", "magma_r", 0.5))):
    sc = ax.scatter(xy[ev, 0], xy[ev, 1], c=fld[ev], s=1.2, cmap=cm, vmin=0, vmax=vmax, marker="s", lw=0)
    ax.set_aspect("equal"); ax.set_title(lab, fontsize=9); fig.colorbar(sc, ax=ax, shrink=.8)
fig.suptitle("USJ 270 deg, statistics over SIMPLE iterations 2001-2250 (pseudo-time; provisional, 250 iterations only)")
fig.tight_layout(); fig.savefig(OUT / "win_maps.png", dpi=105); plt.close(fig)
(OUT / "win.json").write_text(json.dumps(out, indent=1))
print(json.dumps({k: v for k, v in out.items() if k != "probes"}, indent=1))
for p in out["probes"]:
    print(p["kind"], p["xyz"], "mean %.2f std %.3f range %.2f-%.2f dir_std %.2f half %.2f/%.2f (%.1f%%) period %s trend/100 %.3f" % (
        p["mean"], p["std"], p["min"], p["max"], p["dir_std"], *p["half_means"], 100 * p["half_rel_diff"], p["dominant_period_iter"], p["lin_trend_per_100it"]))
