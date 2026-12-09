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
logs = sorted(E.glob("log.solver.ext*"))          # ext (2001-2250, killed at 2251), ext2 (restart from 2250) ...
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
fig.tight_layout(); fig.savefig(OUT / "ext_residuals_mass.png", dpi=110); plt.close(fig)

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
fig.tight_layout(); fig.savefig(OUT / "ext_probes.png", dpi=105); plt.close(fig)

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

# ---------------- iteration-average (fieldAverage, every iteration) ----------------
def avg_plane(t):
    a = np.loadtxt(E / f"postProcessing/sample_avg/{t}/evalPlane.xy")
    assert np.allclose(a[:, :2], xy)
    return a[:, 3:6], a[:, 6:12]   # UMean, UPrime2Mean (xx xy xz yy yz zz)


Mh, Rh = avg_plane(HALF); Mf, Rf = avg_plane(T_END)
n1, nf = HALF - T0, T_END - T0
# second moments <uu> = R + MM; second-half by exact window algebra
def second_moment(M, Rr):
    xx, xy_, xz, yy, yz, zz = Rr.T
    return np.stack([xx + M[:, 0] ** 2, xy_ + M[:, 0] * M[:, 1], yy + M[:, 1] ** 2], 1)
M2 = (nf * Mf - n1 * Mh) / (nf - n1)
S_h, S_f = second_moment(Mh, Rh), second_moment(Mf, Rf)
S_2 = (nf * S_f - n1 * S_h) / (nf - n1)
def sigma(M, S):
    """std of velocity projected on mean horizontal direction (sigma_V)."""
    mh = np.linalg.norm(M[:, :2], axis=1); u = M[:, :2] / np.maximum(mh, 1e-9)[:, None]
    Rxx = S[:, 0] - M[:, 0] ** 2; Rxy = S[:, 1] - M[:, 0] * M[:, 1]; Ryy = S[:, 2] - M[:, 1] ** 2
    v = u[:, 0] ** 2 * Rxx + 2 * u[:, 0] * u[:, 1] * Rxy + u[:, 1] ** 2 * Ryy
    return np.sqrt(np.maximum(v, 0))
V1 = np.linalg.norm(Mh[:, :2], axis=1); V2 = np.linalg.norm(M2[:, :2], axis=1); Vf = np.linalg.norm(Mf, axis=1)
sig_f = sigma(Mf, S_f)
dV = np.abs(V2 - V1)
out["iteration_average"] = dict(
    windows=[[T0 + 1, HALF], [HALF + 1, T_END]],
    sigmaV_eval=dict(mean=float(sig_f[ev].mean()), p99=float(np.percentile(sig_f[ev], 99)), max=float(sig_f[ev].max()),
                     frac_gt_0p5=float((sig_f[ev] > .5).mean()), frac_gt_0p1=float((sig_f[ev] > .1).mean())),
    half_mean_absdiff_eval=dict(mean=float(dV[ev].mean()), p95=float(np.percentile(dV[ev], 95)), p99=float(np.percentile(dV[ev], 99)),
                                max=float(dV[ev].max()), frac_gt_0p1=float((dV[ev] > .1).mean()), frac_gt_0p5=float((dV[ev] > .5).mean())),
    half_mean_reldiff_eval_Vgt2=dict(frac_gt_2pct=float(((dV / np.maximum(V1, 1e-6)) > .02)[ev & (V1 > 2)].mean())),
    mean_vs_it2000_absdiff_eval=dict(mean=float(np.abs(Vf - Vs[0])[ev].mean()), p99=float(np.percentile(np.abs(Vf - Vs[0])[ev], 99)),
                                     max=float(np.abs(Vf - Vs[0])[ev].max())),
    max_Vmean_eval=float(Vf[ev].max()), max_Vinst2000_eval=float(Vs[0][ev].max()))
for lo, hi in ((0, 2), (2, 5), (5, 8), (8, 10), (10, 99)):
    m = ev & (Vf >= lo) & (Vf < hi)
    out["iteration_average"][f"sigmaV_by_speed_{lo}_{hi}"] = dict(n=int(m.sum()), mean=float(sig_f[m].mean()), max=float(sig_f[m].max()),
                                                                  frac_gt_0p5=float((sig_f[m] > .5).mean()))
np.save(OUT / "ext_plane.npy", np.column_stack([xy, Vs[0], Vf, V1, V2, sig_f, std_snap]))

# ---------------- hazard classification sensitivity ----------------
# No hazard classes are defined in the project yet -> scan any threshold T (class boundary)
Ts = np.arange(1.0, 15.01, 0.5)
flip_snap = [float(((Vs[1:, ev] >= t).any(0) & (Vs[1:, ev] < t).any(0)).mean()) for t in Ts]
flip_half = [float(((V1[ev] >= t) != (V2[ev] >= t)).mean()) for t in Ts]
flip_inst = [float(((Vs[0][ev] >= t) != (Vf[ev] >= t)).mean()) for t in Ts]
frac_above = [float((Vf[ev] >= t).mean()) for t in Ts]
out["class_flip_vs_threshold"] = [dict(T=float(t), frac_above=a, flip_among_snapshots=b, flip_half_means=c, flip_inst2000_vs_mean=d)
                                  for t, a, b, c, d in zip(Ts, frac_above, flip_snap, flip_half, flip_inst)]
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.plot(Ts, np.array(flip_snap) * 100, label="class differs among 1.5 m snapshots (every 50 it)")
ax.plot(Ts, np.array(flip_half) * 100, label="first-half vs second-half mean")
ax.plot(Ts, np.array(flip_inst) * 100, label="it-2000 map vs 500-it mean")
ax.set_xlabel("class boundary T [m/s] (V >= T)"); ax.set_ylabel("% of evaluation-area points that change class")
ax.grid(alpha=.3); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT / "ext_class_flip.png", dpi=110); plt.close(fig)

# maps
fig, axs = plt.subplots(1, 3, figsize=(18, 6))
for a, (fld, lab, cm, vmax) in zip(axs, ((Vf, "iteration-mean V (2001-%d) m/s" % T_END, "viridis", 14),
                                         (sig_f, "sigma_V over iterations m/s", "magma_r", 1.0),
                                         (dV, "|mean(2nd half) - mean(1st half)| m/s", "magma_r", 0.5))):
    s = ev
    sc = a.scatter(xy[s, 0], xy[s, 1], c=fld[s], s=1.2, cmap=cm, vmin=0, vmax=vmax, marker="s", lw=0)
    a.set_aspect("equal"); a.set_title(lab, fontsize=9); fig.colorbar(sc, ax=a, shrink=.8)
fig.suptitle("USJ 270 deg continuation; statistics over SIMPLE iterations (pseudo-time, not physical time)")
fig.tight_layout(); fig.savefig(OUT / "ext_maps.png", dpi=105); plt.close(fig)
(OUT / "ext.json").write_text(json.dumps(out, indent=1))
print(json.dumps({k: v for k, v in out.items() if k not in ("probes", "class_flip_vs_threshold")}, indent=1))
for p in out["probes"]:
    print(p["kind"], p["xyz"], "mean %.2f std %.3f range %.2f-%.2f dir_std %.2f half %.2f/%.2f (%.1f%%) period %s trend/100 %.3f" % (
        p["mean"], p["std"], p["min"], p["max"], p["dir_std"], *p["half_means"], 100 * p["half_rel_diff"], p["dominant_period_iter"], p["lin_trend_per_100it"]))
for r in out["class_flip_vs_threshold"][::2]:
    print(r)
