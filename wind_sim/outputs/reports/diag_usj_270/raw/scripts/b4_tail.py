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
