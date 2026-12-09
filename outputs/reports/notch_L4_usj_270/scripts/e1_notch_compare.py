"""Run in VM (numpy only): old (gaps only) vs new (notch level 4) mesh at iteration 2000 in the origin notch."""
import re, json, sys
from pathlib import Path
import numpy as np
P = json.load(open(sys.argv[1]))
def rd(path):
    b = path.read_bytes(); m = re.search(rb"internalField\s+nonuniform\s+", b)
    m2 = re.compile(rb"List<(scalar|vector)>\s*(\d+)\s*\(").search(b, m.end())
    nc = 3 if m2.group(1) == b"vector" else 1
    a = np.frombuffer(b, "<f8", int(m2.group(2)) * nc, m2.end())
    return a.reshape(-1, 3) if nc == 3 else a.copy()
def inpoly(x, y, poly):
    poly = np.asarray(poly); ins = np.zeros(x.size, bool); n = len(poly)
    for i in range(n - 1):
        x1, y1 = poly[i]; x2, y2 = poly[i + 1]
        c = ((y1 > y) != (y2 > y)) & (x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-300) + x1)
        ins ^= c
    return ins
out = {}
for name, d in (("old_gaps_only", sys.argv[2]), ("new_notch_L4", sys.argv[3])):
    T = Path(d) / "2000"
    C = rd(T / "C"); V = rd(T / "Vc"); U = rd(T / "U"); h = np.cbrt(V)
    F = {n: rd(T / n) for n in ("p", "k", "epsilon", "nut")}; F["Umag"] = np.linalg.norm(U, axis=1)
    imb = np.abs(rd(T / "div(phi)")) * V
    r = {"n_cells_total": int(C.shape[0]), "sum_abs_imbalance_all_m3s": float(imb.sum()),
         "max_Umag_all": float(F["Umag"].max()), "max_Umag_xyz": [round(float(v), 1) for v in C[F["Umag"].argmax()]]}
    for zone, poly, zt in (("notch", P["notch"], P["bh"]), ("region", P["region"], P["ztop"])):
        bx = np.array(poly); pre = np.where((C[:, 0] > bx[:, 0].min()) & (C[:, 0] < bx[:, 0].max()) &
                                            (C[:, 1] > bx[:, 1].min()) & (C[:, 1] < bx[:, 1].max()) & (C[:, 2] < zt))[0]
        sel = pre[inpoly(C[pre, 0], C[pre, 1], poly)]
        hs = np.round(h[sel], 2); u, c = np.unique(hs, return_counts=True)
        z = {"n_cells": int(sel.size), "cell_size_hist_m": {f"{a:g}": int(b) for a, b in zip(u, c) if b > 0.005 * sel.size},
             "cell_size_min_med_max": [float(h[sel].min()), float(np.median(h[sel])), float(h[sel].max())],
             "imbalance_sum_m3s": float(imb[sel].sum()), "imbalance_max_m3s": float(imb[sel].max()),
             "imbalance_share_of_total": float(imb[sel].sum() / imb.sum())}
        for n in ("Umag", "p", "k", "epsilon", "nut"):
            v = F[n][sel]; z[n] = dict(min=float(v.min()), mean=float(np.average(v, weights=V[sel])), max=float(v.max()))
        # notch: cells near pedestrian height and a horizontal cut at z~50 m
        for zc in (1.5, 50.0):
            lay = sel[np.abs(C[sel, 2] - zc) < h[sel] / 2]
            z[f"layer_z{zc:g}"] = dict(n=int(lay.size), size_med=float(np.median(h[lay])) if lay.size else None,
                                       Umag_mean=float(F["Umag"][lay].mean()) if lay.size else None)
        r[zone] = z
    out[name] = r
json.dump(out, open(sys.argv[4], "w"), indent=1); print(json.dumps(out, indent=1))
