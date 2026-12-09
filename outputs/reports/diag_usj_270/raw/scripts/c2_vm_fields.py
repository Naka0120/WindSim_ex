"""Run inside the VM (numpy only): growth of anomalies between saved iterations 2300..2370."""
import re, json, sys
from pathlib import Path
import numpy as np

R = Path(sys.argv[1]); TIMES = list(range(2300, 2371, 10))


def rd(path):
    b = path.read_bytes()
    m = re.search(rb"internalField\s+nonuniform\s+", b)
    m2 = re.compile(rb"List<(scalar|vector)>\s*(\d+)\s*\(").search(b, m.end())
    nc = 3 if m2.group(1) == b"vector" else 1
    a = np.frombuffer(b, "<f8", int(m2.group(2)) * nc, m2.end())
    return a.reshape(-1, 3) if nc == 3 else a.copy()


C = rd(R / "2300/C"); V = rd(R / "2300/Vc"); h = np.cbrt(V)
F = {t: {n: rd(R / f"{t}/{n}") for n in ("U", "p", "k", "epsilon", "nut", "div(phi)")} for t in TIMES}
for t in TIMES:
    F[t]["Umag"] = np.linalg.norm(F[t]["U"], axis=1); F[t]["imb"] = np.abs(F[t]["div(phi)"]) * V
base = F[2300]
scale = {"Umag": 1.0, "p": 10.0, "k": 0.5, "epsilon": 0.5, "nut": 0.5, "imb": 1e-3}
out = {"times": TIMES, "per_time": []}
for t in TIMES:
    rec = {"t": t, "max_Umag": float(F[t]["Umag"].max()), "max_Umag_xyz": [round(float(v), 1) for v in C[F[t]["Umag"].argmax()]],
           "sum_imb_m3s": float(F[t]["imb"].sum()), "max_imb_xyz": [round(float(v), 1) for v in C[F[t]["imb"].argmax()]],
           "max_imb": float(F[t]["imb"].max())}
    for n in ("Umag", "p", "k", "epsilon", "nut", "imb"):
        d = np.abs(F[t][n] - base[n]); rel = d / (np.abs(base[n]) + scale[n])
        i = int(d.argmax()); j = int(rel.argmax())
        rec[n] = dict(maxabs=float(d.max()), maxabs_xyz=[round(float(v), 1) for v in C[i]],
                      maxrel=float(rel.max()), maxrel_xyz=[round(float(v), 1) for v in C[j]],
                      n_rel_gt_0p1=int((rel > 0.1).sum()), n_rel_gt_1=int((rel > 1).sum()))
    out["per_time"].append(rec)
# origin: cell of max |U| at the last saved time; follow its neighbourhood
o = int(F[TIMES[-1]]["Umag"].argmax()); xo = C[o]
near = np.where(np.linalg.norm(C - xo, axis=1) < 15.0)[0]
out["origin_cell"] = dict(xyz=[float(v) for v in xo], size_m=float(h[o]), volume=float(V[o]), n_near15m=int(near.size))
out["origin_history"] = [{n: float(F[t][n][o]) for n in ("Umag", "p", "k", "epsilon", "nut", "imb")} | {"t": t} for t in TIMES]
# which variable first shows a large relative change in the 15 m neighbourhood
first = {}
for n in ("Umag", "p", "k", "epsilon", "nut", "imb"):
    for t in TIMES[1:]:
        rel = np.abs(F[t][n][near] - base[n][near]) / (np.abs(base[n][near]) + scale[n])
        if rel.max() > 0.1:
            first[n] = dict(t=t, maxrel=float(rel.max()), xyz=[round(float(v), 1) for v in C[near[rel.argmax()]]]); break
out["first_rel_change_gt_10pct_near_origin"] = first
# local cells: sizes and aspect around origin
out["near_origin_cell_size_m"] = dict(min=float(h[near].min()), median=float(np.median(h[near])), max=float(h[near].max()))
np.save(R / "diag_near.npy", np.column_stack([C[near], h[near]] + [np.stack([F[t]["Umag"][near] for t in TIMES], 1)]))
# global anomaly cells: |U| > 45 m/s (baseline max 38.8) per time
out["cells_U_gt45"] = {t: [[round(float(v), 1) for v in C[i]] + [round(float(F[t]["Umag"][i]), 1)] for i in np.where(F[t]["Umag"] > 45)[0][:15]]
                       for t in TIMES}
json.dump(out, open(R / "diag_fields.json", "w"), indent=1)
print(json.dumps(out, indent=1)[:9000])
