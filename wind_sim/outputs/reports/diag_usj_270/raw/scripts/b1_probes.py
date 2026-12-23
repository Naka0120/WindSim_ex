"""Select probe points for the 2000->2500 continuation (fluctuating / strong-wind / stable)."""
import json
from pathlib import Path
import numpy as np
from shapely.geometry import Point
from shapely import STRtree
from windhazard.config import load_config
from windhazard.region.crs import LocalFrame
from windhazard.geometry.loader import load_site

OUT = Path("outputs/reports/diag_usj_270")
cfg = load_config(Path("config/usj.yaml")); fr = LocalFrame.from_config(cfg)
s = load_site(cfg, fr); s = s[0] if isinstance(s, tuple) else s
fp = [b.footprint for b in s.buildings]; tree = STRtree(fp)


def clear(x, y, z, margin=3.0):
    """True if point is >= margin from every building that reaches height z (+margin)."""
    p = Point(x, y)
    for j in tree.query(p.buffer(margin)):
        if s.buildings[j].height + margin > z and fp[j].distance(p) < margin:
            return False
    return True


pl = np.load(OUT / "plane_std.npy")  # x y V1000 V1500 V2000 std
x, y, v, st = pl[:, 0], pl[:, 1], pl[:, 4], pl[:, 5]
ev = (np.abs(x) <= 300) & (np.abs(y) <= 300)


def pick(order, n, sep, cond=lambda i: True):
    got = []
    for i in order:
        if not cond(i) or not clear(x[i], y[i], 1.5):
            continue
        if all(np.hypot(x[i] - x[j], y[i] - y[j]) >= sep for j in got):
            got.append(i)
        if len(got) == n:
            break
    return got


probes = []
# fluctuating: largest std, whole data extent (A,B,D + others), separated 30 m
for i in pick(np.argsort(-st), 10, 30.0, lambda i: abs(x[i]) <= 600 and abs(y[i]) <= 600):
    probes.append(("fluct", float(x[i]), float(y[i]), 1.5, float(v[i]), float(st[i])))
# strong wind inside evaluation area: largest V, separated 60 m
for i in pick(np.argsort(-np.where(ev, v, -1)), 8, 60.0, lambda i: ev[i]):
    probes.append(("strong", float(x[i]), float(y[i]), 1.5, float(v[i]), float(st[i])))
# stable: eval area, std < 0.005, 3-8 m/s, spread (random order, separated 120 m)
rng = np.random.default_rng(0)
cand = np.where(ev & (st < 0.005) & (v > 3) & (v < 8))[0]
for i in pick(rng.permutation(cand), 6, 120.0):
    probes.append(("stable", float(x[i]), float(y[i]), 1.5, float(v[i]), float(st[i])))
# vertical columns above the three main fluctuation spots (A, B, D) and east towers (C)
for lab, (cx, cy) in {"A": (-245, 170), "B": (34.5, -468), "D": (-230, -75), "C": (500, 350)}.items():
    for z in (5.0, 20.0, 50.0):
        if clear(cx, cy, z):
            probes.append((f"col{lab}", float(cx), float(cy), z, None, None))
json.dump(probes, open(OUT / "ext_probes.json", "w"), indent=0)
for p in probes:
    print(p)
print(len(probes))
