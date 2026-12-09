"""Desk study for refining narrow re-entrant notches (no mesh change)."""
import re, json, sys
from pathlib import Path
import numpy as np
from shapely.geometry import Point, box
from shapely.ops import unary_union
from windhazard.config import load_config
from windhazard.region.crs import LocalFrame
from windhazard.region.area import evaluation_area
from windhazard.geometry.loader import load_site

F = Path(sys.argv[1]); OUT = Path("outputs/reports/diag_usj_270")
b = (F / "cellLevel").read_bytes()
m = re.compile(rb"\n(\d+)\s*\(").search(b, b.index(b"cellLevel;"))
n = int(m.group(1)); lev = np.frombuffer(b, "<i4", n, m.end())
C = None
bb = (F / "C").read_bytes(); mm = re.search(rb"internalField\s+nonuniform\s+", bb)
m2 = re.compile(rb"List<vector>\s*(\d+)\s*\(").search(bb, mm.end()); C = np.frombuffer(bb, "<f8", int(m2.group(1)) * 3, m2.end()).reshape(-1, 3)
bv = (F / "V").read_bytes(); mv = re.search(rb"internalField\s+nonuniform\s+", bv)
m3 = re.compile(rb"List<scalar>\s*(\d+)\s*\(").search(bv, mv.end()); V = np.frombuffer(bv, "<f8", int(m3.group(1)), m3.end())
assert len(lev) == len(C) == len(V)
cfg = load_config(Path("config/usj.yaml")); fr = LocalFrame.from_config(cfg)
s = load_site(cfg, fr); s = s[0] if isinstance(s, tuple) else s
ea = evaluation_area(cfg, fr)
base = cfg.mesh.base_cell_size
W, HM, MARGIN = 8.0, cfg.mesh.gap_refinement.height_margin_m, cfg.mesh.gap_refinement.margin_m
out = {"level_counts_all": {int(k): int(v) for k, v in zip(*np.unique(lev, return_counts=True))}}

pockets = []
for bd in s.buildings:
    f = bd.footprint
    d = f.buffer(W / 2, join_style=2).buffer(-W / 2, join_style=2).difference(f)
    for g in getattr(d, "geoms", [d]):
        if g.is_empty or g.area < 4: continue
        pockets.append(dict(bld=bd.name[5:13], h=bd.height, poly=g))
# origin notch
org = [p for p in pockets if p["poly"].distance(Point(530, 352)) < 3][0]
reg = org["poly"].buffer(MARGIN, join_style=2)
zt = org["h"] + HM
inside = np.array([reg.contains(Point(x, y)) for x, y in C[:, :2]]) if False else None
# fast prefilter
bx = reg.bounds
pre = np.where((C[:, 0] > bx[0]) & (C[:, 0] < bx[2]) & (C[:, 1] > bx[1]) & (C[:, 1] < bx[3]) & (C[:, 2] < zt))[0]
sel = pre[[reg.contains(Point(C[i, 0], C[i, 1])) for i in pre]]
lv, cnt = np.unique(lev[sel], return_counts=True)
w_min = 2 * max(r for r in np.arange(0.1, 10, 0.05) if not org["poly"].buffer(-r).is_empty)  # widest inscribed width
out["origin_notch"] = dict(building=org["bld"], building_h=org["h"], notch_area_m2=round(org["poly"].area, 1),
                           max_inscribed_width_m=round(w_min, 2), region_area_m2=round(reg.area, 1), region_ztop=zt,
                           region_volume_m3=round(reg.area * zt), cells_now=int(sel.size),
                           levels_now={int(a): int(c) for a, c in zip(lv, cnt)},
                           horiz_size_now_m={int(a): base / 2 ** int(a) for a in lv})
H = {L: base / 2 ** L for L in (3, 4, 5)}
def est(vol, ncur, L, area_perimeter=None):
    core = vol / H[L] ** 3
    return int(core - ncur)
out["origin_notch"]["estimate_added_cells"] = {f"level{L} ({H[L]:g} m)": est(reg.area * zt, sel.size, L) for L in (4, 5)}
# transition buffer (n_cells_between_levels=3 at level L-1 around region): shell volume
ncb = cfg.mesh.n_cells_between_levels
for L in (4, 5):
    shell = reg.buffer(ncb * H[L - 1], join_style=2).difference(reg).area * (zt + ncb * H[L - 1])
    out["origin_notch"][f"transition_shell_cells_level{L}"] = int(shell / H[L - 1] ** 3 * (1 - 1 / 8))
# all pockets (data extent) — same rule
allreg = []
tot = {4: 0, 5: 0}; vol_tot = 0
for p in pockets:
    r = p["poly"].buffer(MARGIN, join_style=2); z = p["h"] + HM
    vol = r.area * z; vol_tot += vol
    allreg.append(dict(bld=p["bld"], h=round(p["h"], 1), area=round(p["poly"].area, 1), cx=round(p["poly"].centroid.x), cy=round(p["poly"].centroid.y),
                       in_eval=bool(ea.contains(p["poly"].centroid)), vol=round(vol)))
out["all_notches"] = dict(n=len(pockets), total_region_volume_m3=round(vol_tot),
                          upper_bound_cells_level4=int(vol_tot / H[4] ** 3), upper_bound_cells_level5=int(vol_tot / H[5] ** 3),
                          n_h_ge_30=sum(p["h"] >= 30 for p in pockets), n_in_eval=sum(a["in_eval"] for a in allreg),
                          volume_h_ge_30_m3=round(sum(a["vol"] for a in allreg if a["h"] >= 30)))
# resource scaling from current run
cells0 = len(lev)
out["resource_basis"] = dict(cells=cells0, s_per_iter=4.5, mem_used_GB=4.5, write_MB=380, snappy_min=24,
                             mem_per_Mcell_GB=round((4.5 - 0.35) / (cells0 / 1e6), 2))
json.dump(out | {"notch_list": allreg}, open(OUT / "notch_plan.json", "w"), indent=1, ensure_ascii=False)
print(json.dumps(out, indent=1, ensure_ascii=False))
