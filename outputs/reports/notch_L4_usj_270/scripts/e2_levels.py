import re, json, sys
from pathlib import Path
import numpy as np
P = json.load(open(sys.argv[1]))
def rd(path):
    b = path.read_bytes(); m = re.search(rb"internalField\s+nonuniform\s+", b)
    m2 = re.compile(rb"List<(scalar|vector)>\s*(\d+)\s*\(").search(b, m.end())
    nc = 3 if m2.group(1) == b"vector" else 1
    a = np.frombuffer(b, "<f8", int(m2.group(2)) * nc, m2.end()); return a.reshape(-1, 3) if nc == 3 else a
def inpoly(x, y, poly):
    poly = np.asarray(poly); ins = np.zeros(x.size, bool)
    for i in range(len(poly) - 1):
        x1, y1 = poly[i]; x2, y2 = poly[i + 1]
        ins ^= ((y1 > y) != (y2 > y)) & (x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-300) + x1)
    return ins
out = {}
for d in sys.argv[2:]:
    b = Path(d, "constant/polyMesh/cellLevel").read_bytes()
    m = re.compile(rb"\n(\d+)\s*\(").search(b, b.index(b"cellLevel;")); lev = np.frombuffer(b, "<i4", int(m.group(1)), m.end())
    C = rd(Path(d, "2000/C")); r = {"all": {int(a): int(c) for a, c in zip(*np.unique(lev, return_counts=True))}}
    for zone, poly, zt in (("notch", P["notch"], P["bh"]), ("region", P["region"], P["ztop"])):
        sel = np.where(inpoly(C[:, 0], C[:, 1], poly) & (C[:, 2] < zt))[0]
        r[zone] = {f"L{a} ({32/2**a:g} m)": int(c) for a, c in zip(*np.unique(lev[sel], return_counts=True))}
    out[d] = r
print(json.dumps(out, indent=1)); json.dump(out, open('/home/ubuntu/e2_levels.json', 'w'), indent=1)
