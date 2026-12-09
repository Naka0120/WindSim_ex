"""3D diagnosis from final (2000) field: local mass imbalance, mesh quality, vortices, hotspots."""
import re, sys, json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

T = Path(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)


def read_internal(path):
    b = path.read_bytes()
    m = re.search(rb"internalField\s+(nonuniform|uniform)\s+", b)
    if m.group(1) == b"uniform":
        raise ValueError(f"{path} uniform")
    m2 = re.compile(rb"List<(scalar|vector)>\s*(\d+)\s*\(").search(b, m.end())
    kind, n = m2.group(1), int(m2.group(2))
    nc = 3 if kind == b"vector" else 1
    is_bin = b"format      binary" in b[:600] or re.search(rb"format\s+binary", b[:800]) is not None
    if is_bin:
        a = np.frombuffer(b, dtype="<f8", count=n * nc, offset=m2.end())
    else:
        end = b.index(b"\n)", m2.end())
        a = np.array(b[m2.end():end].replace(b"(", b" ").replace(b")", b" ").split(), dtype=float)
    return a.reshape(n, nc) if nc == 3 else a


F = {n: read_internal(T / n) for n in ["C", "V", "U", "k", "nut", "div(phi)", "Q", "skewness", "nonOrthoAngle",
                                         "cellVolumeRatio", "cellAspectRatio"] if (T / n).exists()}
print({k: v.shape for k, v in F.items()})
C, V = F["C"], F["V"]; n = len(V)
x, y, z = C.T
sp = np.linalg.norm(F["U"], axis=1)
dv = np.abs(F["div(phi)"])          # div(phi) from fvc::div = sum(phi)/V  [1/s]
imb = dv * V                         # cell flux imbalance m3/s
out = {"n_cells": int(n)}
o = np.argsort(-imb)
tot = imb.sum()
out["imbalance_share_top_0p01pct"] = float(imb[o[: n // 10000]].sum() / tot)
out["imbalance_share_top_0p1pct"] = float(imb[o[: n // 1000]].sum() / tot)
out["imbalance_share_top_1pct"] = float(imb[o[: n // 100]].sum() / tot)
top = o[: n // 1000]
ev = (np.abs(x) <= 300) & (np.abs(y) <= 300)
out["top0p1_in_eval_area"] = float(ev[top].mean()); out["cells_in_eval_area_frac"] = float(ev.mean())
out["top0p1_z"] = {q: float(np.percentile(z[top], q)) for q in (10, 50, 90)}
for name in ("skewness", "nonOrthoAngle", "cellVolumeRatio", "cellAspectRatio"):
    if name not in F: continue
    a = F[name]
    out[name] = dict(all_p50=float(np.median(a)), all_p99=float(np.percentile(a, 99)), all_max=float(a.max()),
                     top_imb_p50=float(np.median(a[top])), top_imb_p99=float(np.percentile(a[top], 99)))
    thr = {"skewness": 2.0, "nonOrthoAngle": 60.0, "cellVolumeRatio": 4.0, "cellAspectRatio": 10.0}[name]
    bad = a > thr
    out[name].update(threshold=thr, frac_all_above=float(bad.mean()), frac_top_imb_above=float(bad[top].mean()),
                     imbalance_share_of_bad=float(imb[bad].sum() / tot))
# clusters of top imbalance cells (20 m bins)
cl = {}
for i in o[:2000]:
    key = (int(x[i] // 20) * 20, int(y[i] // 20) * 20)
    c = cl.setdefault(key, [0, 0.0, 99, -1, []]); c[0] += 1; c[1] += imb[i]; c[2] = min(c[2], z[i]); c[3] = max(c[3], z[i])
out["top2000_imbalance_clusters"] = sorted(([k[0], k[1], v[0], round(v[1] / tot, 4), round(v[2], 1), round(v[3], 1)]
                                            for k, v in cl.items()), key=lambda r: -r[3])[:20]
# worst-quality cells & their location
for name, thr in (("skewness", 3.0), ("nonOrthoAngle", 65.0)):
    if name in F:
        idx = np.where(F[name] > thr)[0]
        out[f"{name}_gt{thr}"] = dict(n=int(idx.size), sample=[[round(float(x[i])), round(float(y[i])), round(float(z[i]), 1),
                                                              round(float(F[name][i]), 2), float(f"{imb[i]/tot:.2e}")] for i in idx[np.argsort(-imb[idx])][:10]])
# speed / k / nut sanity
out["max_speed"] = dict(val=float(sp.max()), xyz=[float(v) for v in C[sp.argmax()]])
out["nut_max"] = dict(val=float(F["nut"].max()), xyz=[float(v) for v in C[F["nut"].argmax()]])
out["k_max"] = dict(val=float(F["k"].max()), xyz=[float(v) for v in C[F["k"].argmax()]])
# reverse flow at outlet region / near top
xo = x > x.max() - 40
out["outlet_backflow_cells"] = int((F["U"][xo, 0] < 0).sum())
zt = z > z.max() - 40
out["top_layer_Uz_absmax"] = float(np.abs(F["U"][zt, 2]).max())
from scipy.spatial import cKDTree


def vtk_centroids(p):
    b = p.read_bytes()
    m = re.search(rb"POINTS (\d+) float\s*\n", b); npnt = int(m.group(1))
    pts = np.frombuffer(b, ">f4", npnt * 3, m.end()).reshape(-1, 3).astype(float)
    m2 = re.compile(rb"POLYGONS (\d+) (\d+)\s*\n").search(b, m.end() + npnt * 12)
    arr = np.frombuffer(b, ">i4", int(m2.group(2)), m2.end())
    cs, i = [], 0
    while i < arr.size:
        k = arr[i]; cs.append(pts[arr[i + 1:i + 1 + k]].mean(0)); i += k + 1
    return np.array(cs)


bad = {nm: vtk_centroids(T / f"checkMesh/constant/{nm}.vtk") for nm in ("nonOrthoFaces", "skewFaces")}
ctop = C[top]
for nm, bc in bad.items():
    tr = cKDTree(bc)
    dtop, _ = tr.query(ctop)
    rnd = np.random.default_rng(0).choice(n, 20000, replace=False)
    drnd, _ = tr.query(C[rnd])
    # weight random sample by nothing: compare distance distribution
    out[nm] = dict(n_faces=int(len(bc)), frac_in_eval=float(((np.abs(bc[:, 0]) <= 300) & (np.abs(bc[:, 1]) <= 300)).mean()),
                   z_p50=float(np.median(bc[:, 2])),
                   top_imb_dist_p50=float(np.median(dtop)), top_imb_frac_within_4m=float((dtop < 4).mean()),
                   random_cell_dist_p50=float(np.median(drnd)), random_frac_within_4m=float((drnd < 4).mean()))
    # imbalance share of cells within 4 m of a bad face
    near = tr.query(C, distance_upper_bound=4.0)[0] < np.inf
    out[nm]["imbalance_share_cells_within_4m"] = float(imb[near].sum() / tot); out[nm]["cell_frac_within_4m"] = float(near.mean())
    # 1.5 m hotspots vs bad faces (horizontal distance, faces below 10 m)
    pl = np.load(OUT / "plane_std.npy"); hs = pl[pl[:, 5] > 0.5]
    tr2 = cKDTree(bc[bc[:, 2] < 10][:, :2]); dh, _ = tr2.query(hs[:, :2])
    rp = pl[np.random.default_rng(1).choice(len(pl), 5000, replace=False)]; dr, _ = tr2.query(rp[:, :2])
    out[nm]["plane_hotspots_dist_p50"] = float(np.median(dh)); out[nm]["plane_random_dist_p50"] = float(np.median(dr))
yp = None
np.save(OUT / "imb_top.npy", np.column_stack([C[o[:20000]], imb[o[:20000]]]))
# plots: plan view of top-imbalance cells and bad cells
fig, axs = plt.subplots(1, 2, figsize=(15, 6.5))
a = axs[0]
m = o[:5000]
sc = a.scatter(x[m], y[m], c=z[m], s=3, cmap="plasma", vmin=0, vmax=150)
fig.colorbar(sc, ax=a, label="z [m]"); a.set_title("cells with largest |div(phi)|*V (top 5000), colour=z")
a = axs[1]
pl = np.load(OUT / "plane_std.npy")
s = pl[:, 5] > 0.1
a.scatter(pl[s, 0], pl[s, 1], c=pl[s, 5], s=2, cmap="magma_r", vmin=0, vmax=1.5)
bn = bad["nonOrthoFaces"]; bn = bn[bn[:, 2] < 10]
a.scatter(bn[:, 0], bn[:, 1], s=.3, c="tab:blue", label="nonOrtho>60 (z<10)")
bs = bad["skewFaces"]; bs = bs[bs[:, 2] < 10]
a.scatter(bs[:, 0], bs[:, 1], s=.3, c="tab:green", label="skew>2.5 (z<10)")
a.legend(markerscale=6); a.set_title("1.5 m std(V) over it 1000/1500/2000 (>0.1 m/s) + bad cells")
for a in axs:
    a.set_aspect("equal"); a.set_xlim(-700, 900); a.set_ylim(-700, 800)
    a.plot([-300, 300, 300, -300, -300], [-300, -300, 300, 300, -300], "c-", lw=.8)
fig.tight_layout(); fig.savefig(OUT / "imbalance_and_quality.png", dpi=110); plt.close(fig)
(OUT / "a2.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
